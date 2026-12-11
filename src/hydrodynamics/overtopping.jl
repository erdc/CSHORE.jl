# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    overtopping_rate!(state, config, itime, l, iteqo) -> (converged::Bool)

One iteration for the overtopping flux `QO(L)` (FORTRAN QORATE): `wetdry!`, the
combined rate, the convergence test and the blend of old and new values.
"""
function overtopping_rate!(state::CshoreState, config::CshoreConfig,
                            itime::Int, l::Int, iteqo::Int)
    wetdry!(state, config, itime, l, iteqo)

    qonew = state.qotf
    if has_porous(config.user) && !has_infiltration(config.user)
        qonew += state.sprate
    end

    converged = true
    if qonew < 1e-5
        state.qo[l] = qonew
    else
        dum = abs(qonew - state.qo[l]) / qonew
        aer = 1e-4 / qonew
        if aer < 1e-2; aer = 1e-2; end
        if dum < aer
            state.qo[l] = qonew
        else
            converged = false
            fractn = 0.5 + 0.1 * iteqo
            if fractn > 0.9; fractn = 0.9; end
            if iteqo == 10; fractn = 0.5; end
            if iteqo == 20; fractn = 0.0; end
            state.qo[l] = fractn * state.qo[l] + (1.0 - fractn) * qonew
            if config.user.hydro.transmission
                dumq = GRAV * state.sigma[1]^2 * state.ctheta[1] / state.cp[1]
                state.qo[l] > dumq && (state.qo[l] = dumq)
            end
        end
    end
    if _ponding(config)
        state.nopond == 1 && (state.qm = state.qo[l])
        state.jcrest[l] == state.jxw && (state.qm = state.qo[l])
        state.zw >= state.zb[state.jmax[l], l] && (state.qm = state.qo[l])
    end
    return converged
end

_landward_mode(config::CshoreConfig) =
    config.user.structures === nothing ? 0 : config.user.structures.landward_swl_mode

"""
    _watran_window!(state, config, itime, l, swl)

FORTRAN main 346-395, once per sub-step after SWLDEP/JSWL: overflow flag IOFLOW and
the landward wet zone from node JSL (JSL1 = JSL − 1). ISWLSL = 1 lowers the landward
SWL to 1 cm below the crest; landward still-water depths overwrite SWLDEP. With the
crest at JMAX, JSL and JSL1 keep their previous values as in cshore.f, or JMAX before
they are first set (cshore.f then runs WTRANS from node 0, out of bounds).
"""
function _watran_window!(state::CshoreState, config::CshoreConfig, itime::Int, l::Int, swl::Float64)
    jm = state.jmax[l]
    mode = _landward_mode(config)
    state.ioflow = 0
    rc = state.rcrest[l]
    if mode == 0 && swl > rc
        state.jsl = jm; state.jsl1 = jm
        return nothing
    end
    if mode == 1
        state.swland[itime] >= rc && (state.swland[itime] = rc - 1e-2)
        swl > rc && (state.ioflow = 1)
    end
    if mode == 2
        state.jsl = jm; state.jsl1 = jm
        swl > rc && (state.ioflow = 1)
        return nothing
    end
    if state.jcrest[l] < jm
        found = false
        @inbounds for j in (state.jcrest[l] + 1):jm
            dum = state.swland[itime] - state.zb[j, l]
            if dum > 0.0
                state.swldep[j, l] = dum
                if !found
                    state.jsl = j; state.jsl1 = j - 1; found = true
                end
            end
        end
        found || (state.jsl = jm; state.jsl1 = jm)
    end
    state.jsl1 < 1 && (state.jsl = jm; state.jsl1 = jm)
    return nothing
end

"""
    _watran_post!(state, config, itime, l)

FORTRAN main 1082-1128, after TRANWD and smoothing: nodes between the swash zone
and the landward water are dry (or still water), then `_wtrans!` fills the
landward wet zone.
"""
function _watran_post!(state::CshoreState, config::CshoreConfig, itime::Int, l::Int)
    jm = state.jmax[l]
    state.jr < jm || return nothing
    iperm = has_porous(config.user) && !has_infiltration(config.user)
    angle = _angle_on(state, config)
    mode = _landward_mode(config)
    icheck = (state.jswl[l] == jm && state.ioflow == 0) ? 1 : 0
    jend = icheck == 1 ? jm : state.jsl1
    if state.jdry < jend
        @inbounds for j in (state.jdry + 1):jend
            state.pwet[j] = 0.0
            state.h[j] = 0.0
            if mode <= 1 && (state.ioflow == 0 || state.jsl < jm) && state.swldep[j, l] > 0.0
                state.pwet[j] = 1.0
                state.h[j] = state.swldep[j, l]
            end
            state.sigma[j] = 0.0; state.hrms[j] = 0.0
            state.wsetup[j] = 0.0
            state.sigsta[j] = 0.0
            state.umean[j] = 0.0
            state.ustd[j] = 0.0
            if iperm
                state.qp[j] = icheck == 1 ? 0.0 : state.qo[l]
                hpj = _hp_por(state, j, l)
                state.upmean[j] = hpj > 1e-3 ? state.qp[j] / hpj : 0.0
            end
            if angle
                state.vmean[j] = 0.0; state.vstd[j] = 0.0; state.stheta[j] = 0.0
            end
        end
    end
    icheck == 0 && state.jsl < jm && _wtrans!(state, config, itime, l)
    return nothing
end

"""
    _wtrans!(state, config, itime, l)

FORTRAN Subr.21 WTRANS: waves transmitted into the landward water from JSL to
JMAX. The volume flux is QO less the porous-layer flux; setup and σ are held at
their JSL1 values and blended linearly to the first node deeper than 10·H(JSL1).
"""
function _wtrans!(state::CshoreState, config::CshoreConfig, itime::Int, l::Int)
    jm = state.jmax[l]; jsl = state.jsl; jsl1 = state.jsl1
    iperm = has_porous(config.user) && !has_infiltration(config.user)
    angle = _angle_on(state, config)
    qphp = iperm ? state.qp[jsl1] / _hp_por(state, jsl1, l) : 0.0
    dum = 10.0 * state.h[jsl1]
    dum < 0.01 && (dum = 0.01)
    jlin = jm; found = false
    @inbounds for j in jsl:jm
        state.pwet[j] = 1.0
        if !found && state.swldep[j, l] > dum
            jlin = j; found = true
        end
        if iperm
            hpj = _hp_por(state, j, l)
            state.upmean[j] = hpj <= 0.0 ? 0.0 : qphp
            state.qp[j] = state.upmean[j] * hpj
        end
        if angle
            state.stheta[j] = 0.0; state.vmean[j] = 0.0; state.vstd[j] = 0.0
        end
    end
    state.wsetup[jsl1] = state.h[jsl1] + state.zb[jsl1, l] - state.swland[itime]
    csigma = state.sigma[jsl1]
    csigma > state.sigma[state.jswl[l]] && (csigma = state.sigma[state.jswl[l]])
    csigma > state.sigma[1] && (csigma = state.sigma[1])
    @inbounds for j in jlin:jm
        state.h[j] = state.swldep[j, l] + state.wsetup[jsl1]
        state.wsetup[j] = state.wsetup[jsl1]
        state.sigma[j] = csigma
        state.h[j] < 1e-3 && (state.h[j] = 1e-3)
        state.cp[j] = sqrt(GRAV * state.h[j])
        qwx = state.qo[l]
        iperm && (qwx -= state.qp[j])
        if state.sigma[j] <= 0.0
            if qwx <= 0.0
                state.sigma[j] = 0.0
            else
                state.sigma[j] = sqrt(qwx * state.h[j] / state.cp[j])
                state.sigma[j] > state.sigma[state.jswl[l]] && (state.sigma[j] = state.sigma[state.jswl[l]])
                state.sigma[j] > state.sigma[1] && (state.sigma[j] = state.sigma[1])
            end
        end
        state.sigsta[j] = state.sigma[j] / state.h[j]
        state.umean[j] = qwx / state.h[j] - state.cp[j] * state.sigsta[j]^2
        state.ustd[j] = state.cp[j] * state.sigsta[j]
        state.hrms[j] = SQR8 * state.sigma[j]
    end
    _fortran_qwx(config) && (state.qwx = iperm ? state.qo[l] - state.qp[jm] : state.qo[l])
    span = Float64(jlin - jsl1)
    if span > 1.0
        @inbounds for j in jsl:(jlin - 1)
            dj = Float64(j - jsl1) / span; dj1 = 1.0 - dj
            state.wsetup[j] = dj1 * state.wsetup[jsl1] + dj * state.wsetup[jlin]
            state.h[j] = state.wsetup[j] + state.swldep[j, l]
            state.sigma[j] = dj1 * state.sigma[jsl1] + dj * state.sigma[jlin]
            state.umean[j] = dj1 * state.umean[jsl1] + dj * state.umean[jlin]
            state.ustd[j] = dj1 * state.ustd[jsl1] + dj * state.ustd[jlin]
            state.hrms[j] = SQR8 * state.sigma[j]
        end
    end
    return nothing
end

"""
    _ponded!(state, config, l)

FORTRAN Subr.20 PONDED, once per sub-step before the QO iteration: advance the
ponded level ZW, then find the ridge crest JCREST and the ponded span JXW..JX2.
NOPOND = 1 when the ridge is submerged or the runnel holds no water.
"""
function _ponded!(state::CshoreState, config::CshoreConfig, l::Int)
    jm = state.jmax[l]; jsw = state.jswl[l]
    zb(j) = state.zb[j, l]
    if state.time > first(config.user.forcing.time)
        if state.jx2 > state.jxw
            state.zw += state.delt * (state.qo[l] - state.qm) / (state.xb[state.jx2] - state.xb[state.jxw])
        end
        state.zw > zb(jm) && (state.zw = zb(jm))
    end
    jrun = jm; jpeak = jm
    for j in (jsw + 1):(jm - 1)
        if zb(j - 1) >= zb(j) && zb(j) < zb(j + 1)
            (zb(j) < zb(jrun) && state.zw > zb(j)) && (jrun = j)
        end
        zb(j) >= zb(jpeak) && (jpeak = j)
    end
    nopond!() = begin
        state.nopond = 1
        state.jcrest[l] = jpeak; state.rcrest[l] = zb(jpeak)
        state.jxw = jsw; state.jx2 = jm
        state.zw = zb(jsw)
        nothing
    end
    jrun == jm && return nopond!()
    state.nopond = 0
    jc = jsw
    for j in (jsw + 1):(jrun - 1)
        if zb(j - 1) <= zb(j) && zb(j) > zb(j + 1)
            zb(j) > zb(jc) && (jc = j)
        end
    end
    jc == jsw && return nopond!()
    state.jcrest[l] = jc
    state.rcrest[l] = zb(jc)
    state.zw > zb(jc) && (state.zw = zb(jc))
    j = jc
    while true
        if zb(j) <= state.zw
            state.jxw = j; break
        end
        j += 1
        if j == jrun
            state.jxw = jrun - 1; break
        end
    end
    j = jrun
    while true
        if zb(j) > state.zw
            state.jx2 = j - 1; break
        end
        j += 1
        if j == jm
            state.jx2 = jm; break
        end
    end
    return nothing
end

"""
    _crest_update!(state, config, l)

FORTRAN main 1287-1296: after each bed update the crest is the highest node
(the most landward of equal maxima). Not with ponding, where PONDED sets it.
"""
function _crest_update!(state::CshoreState, config::CshoreConfig, l::Int)
    _ponding(config) && return nothing
    state.rcrest[l] = state.zb[1, l]
    @inbounds for j in 2:state.jmax[l]
        if state.zb[j, l] >= state.rcrest[l]
            state.rcrest[l] = state.zb[j, l]; state.jcrest[l] = j
        end
    end
    return nothing
end

"""
    runup_statistics!(state, config, itime, l)

Runup statistics (FORTRAN QORATE `ICALL=1`): sets `state.r13`, `state.r2p`,
`state.r1p`, `state.rkappa` and `state.potf` (crest overtopping probability factor).
"""
function runup_statistics!(state::CshoreState, config::CshoreConfig,
                            itime::Int, l::Int)
    r = _runup_stats(state, config, itime, l)
    r === nothing && return nothing
    state.r13 = r.r13; state.r2p = r.r2p; state.r1p = r.r1p
    state.rkappa = r.rkappa; state.potf = r.potf
    state.runup_swl = r.swl
    return nothing
end

"""
    _runup_stats(state, config, itime, l) -> NamedTuple or nothing

The computation behind `runup_statistics!`, without touching `state`. `jdry`:
landward end of the wet zone the statistics are taken over.
"""
function _runup_stats(state::CshoreState, config::CshoreConfig, itime::Int, l::Int;
                      jcrest::Int = state.jcrest[l],
                      rcrest::Float64 = config.user.solver.fortran_numerics ? state.rcrest[l] :
                                                                             state.zb[jcrest, l],
                      jdry::Int = state.jdry)
    jmax_l = state.jmax[l]
    (jmax_l >= 3 && jcrest >= 1) || return nothing

    rwh = runup_wire_height(config.user)
    swl = config.boundary.swlbc[clamp(itime, 1, length(config.boundary.swlbc))]

    wset(j)  = j <= jdry ? state.h[j] * state.pwet[j] + state.zb[j, l] :
                           state.zb[j, l]
    sigpt(j) = state.sigma[j] * state.pwet[j]
    zrw(j)   = state.zb[j, l] + rwh

    etarun = z1run = z2run = 0.0
    x1run = x2run = 0.0
    dxu = state.dxf[max(jcrest - 1, 1)]

    for k in 1:3
        j = jdry > jcrest ? jcrest : jdry
        j = clamp(j, 2, config.user.solver.fortran_numerics ? jmax_l : jmax_l - 1)
        dum1 = zrw(j) - wset(j)
        k == 2 && (dum1 += sigpt(j))
        k == 3 && (dum1 -= sigpt(j))
        if dum1 < 0.0
            if k == 1
                etarun = wset(j)
            elseif k == 2
                z1run = wset(j) - sigpt(j); x1run = state.xb[j]
            else
                z2run = wset(j) + sigpt(j); x2run = state.xb[j]
                x2run <= x1run && (x2run = x1run + dxu)
            end
            continue
        end
        while j > 2
            j -= 1
            dum2 = zrw(j) - wset(j)
            k == 2 && (dum2 += sigpt(j))
            k == 3 && (dum2 -= sigpt(j))
            if dum2 > 0.0
                dum1 = dum2
                continue
            end
            dum3 = dum1 - dum2
            abs(dum3) < 1e-300 && break
            dumj1 = -dum2 / dum3
            dumj  =  dum1 / dum3
            dumeta = dumj * wset(j) + dumj1 * wset(j + 1)
            if k == 1
                etarun = dumeta
            elseif k == 2
                z1run = dumeta - dumj * sigpt(j) - dumj1 * sigpt(j + 1)
                x1run = dumj * state.xb[j] + dumj1 * state.xb[j + 1]
            else
                z2run = dumeta + dumj * sigpt(j) + dumj1 * sigpt(j + 1)
                x2run = dumj * state.xb[j] + dumj1 * state.xb[j + 1]
                if (wset(j + 1) - wset(j)) / sigpt(j) > 10.0 * dxu
                    z2run = wset(j) + sigpt(j)
                    x2run = state.xb[j]
                    if x2run - x1run <= 1.0 * dxu
                        z2run = z1run + 0.01 * dxu * state.bslope[j, l]
                        x2run = x1run + 0.01 * dxu
                    end
                end
            end
            break
        end
    end

    sigrun = (z2run - z1run) / 2.0
    ermean = (z1run + etarun + z2run) / 3.0
    slprun = (x2run - x1run) != 0.0 ? (z2run - z1run) / (x2run - x1run) : 0.0
    sigrun = max(0.0, sigrun)
    ermean = max(z1run, ermean)
    slprun = max(0.0, slprun)
    if state.jr < round(Int, state.jswl[l] / 2, RoundNearestTiesAway)
        sigrun = 0.0; ermean = swl; slprun = 0.0
    end

    if has_porous(config.user)
        r13 = ermean + (2.0 + slprun) * sigrun
        rsc = (rcrest - ermean) / max(r13 - ermean, 1e-12)
        rkappa = 2.0 + 0.5 / max(rsc, 1e-6)^3
    else
        dum = min(4.0 * slprun, 1.0)
        r13 = (ermean - swl + 2.0 * sigrun) * (1.0 + dum) + swl
        rkappa = 2.0
    end

    if rcrest > ermean
        r2p = ermean + (r13 - ermean) * 1.4^(2.0 / rkappa)
        r1p = ermean + (r13 - ermean) * 1.52^(2.0 / rkappa)
    else
        rkappa = 1000.0
        r2p = r13
        r1p = r13
    end

    potf = jdry >= jcrest ? tanh(5.0 * state.pwet[jcrest])^0.8 : 0.0

    return (; slprun, ermean, sigrun, r13, r2p, r1p, rkappa, potf, swl)
end
