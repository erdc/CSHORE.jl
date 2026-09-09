# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
overtopping.jl — Wave overtopping / runup / landward transmission.
==============================================================================#

"""
    overtopping_rate!(state, config, itime, l, iteqo) -> (converged::Bool)

Iterative convergence loop for the overtopping flux `QO(L)`:

1. Calls `wetdry!` to compute swash zone and overtopping flux `QOTF`.
2. Computes new combined rate `QONEW = QOTF`.
3. Checks convergence of `QO(L)`.
4. Blends old and new values with a damping factor.

Returns `true` if converged (no more iterations needed), `false` if not.
"""
function overtopping_rate!(state::CshoreState, config::CshoreConfig,
                            itime::Int, l::Int, iteqo::Int)
    wetdry!(state, config, itime, l, iteqo)

    qonew = state.qotf

    if qonew < 1e-5
        state.qo[l] = qonew
        return true
    end

    dum = abs(qonew - state.qo[l]) / qonew
    aer = 1e-4 / qonew
    if aer < 1e-2; aer = 1e-2; end
    if dum < aer
        state.qo[l] = qonew
        return true
    end

    # Blend with increasing weight on the new value as iterations progress
    fractn = 0.5 + 0.1 * iteqo
    if fractn > 0.9; fractn = 0.9; end
    if iteqo == 10; fractn = 0.5; end
    if iteqo == 20; fractn = 0.0; end
    state.qo[l] = fractn * state.qo[l] + (1.0 - fractn) * qonew

    return false
end

"""
    transmission!(state, config, l)

Wave transmission through the crest into a landward water body (IWTRAN=1).
"""
function transmission!(state::CshoreState, config::CshoreConfig, l::Int)
    error("transmission! not yet implemented — requires IWTRAN=1 setup")
end

"""
    runup_statistics!(state, config, itime, l)

Runup statistics — port of the FORTRAN QORATE `ICALL=1` block
(CSHORE_USACE.f 4013-4145). Populates `state.r13`, `state.r2p`,
`state.r1p`, `state.rkappa` and `state.potf`.

Definitions (all elevations above datum z = 0):

    WSET(j)  = H(j)·PWET(j) + ZB(j)   in the swash zone, else ZB(j)
    SIGPT(j) = SIGMA(j)·PWET(j)       wet+dry standard deviation
    ZRW(j)   = ZB(j) + RWH            runup-wire elevation

The wire elevation is intersected with WSET, WSET−SIGPT and WSET+SIGPT
(K = 1, 2, 3) marching seaward from the crest, giving ETARUN, (Z1RUN,
X1RUN) and (Z2RUN, X2RUN). From those:

    SIGRUN = (Z2RUN − Z1RUN)/2,  ERMEAN = (Z1RUN + ETARUN + Z2RUN)/3
    SLPRUN = (Z2RUN − Z1RUN)/(X2RUN − X1RUN)

then R13 (significant), and R2%/R1% via the Kappa distribution.
`potf` is the crest overtopping probability factor.

Called once per BC window after the swash solution has converged.
"""
function runup_statistics!(state::CshoreState, config::CshoreConfig,
                            itime::Int, l::Int)
    jmax_l = state.jmax[l]
    jcrest = state.jcrest[l]
    jdry   = state.jdry
    (jmax_l >= 3 && jcrest >= 1) || return nothing

    rwh = config.swash.rwh
    swl = config.boundary.swlbc[clamp(itime, 1, length(config.boundary.swlbc))]

    # FORTRAN: IF (J <= JDRY) WSET = H*PWET + ZB  ELSE  WSET = ZB
    # (in the wet zone PWET=1, so WSET is the mean water surface there —
    #  NOT the bed).
    wset(j)  = j <= jdry ? state.h[j] * state.pwet[j] + state.zb[j, l] :
                           state.zb[j, l]
    sigpt(j) = state.sigma[j] * state.pwet[j]
    zrw(j)   = state.zb[j, l] + rwh

    etarun = z1run = z2run = 0.0
    x1run = x2run = 0.0
    dxu = state.dxf[max(jcrest - 1, 1)]

    for k in 1:3
        j = jdry > jcrest ? jcrest : jdry
        j = clamp(j, 2, jmax_l - 1)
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
        # March seaward until the wire crosses the target curve.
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
                # bdj 2014-10-02: guard a near-vertical WSET jump
                if sigpt(j) > 0.0 &&
                   (wset(j + 1) - wset(j)) / sigpt(j) > 10.0 * dxu
                    z2run = wset(j) + sigpt(j)
                    x2run = state.xb[j]
                    if x2run - x1run <= 0.01 * dxu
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
    # bdj 2015-03-11: catch negative slopes
    sigrun = max(0.0, sigrun)
    ermean = max(z1run, ermean)
    slprun = max(0.0, slprun)
    # bdj 2015-07-06: catch very small waves
    if state.jr < round(Int, state.jswl[l] / 2)
        sigrun = 0.0; ermean = swl; slprun = 0.0
    end

    rcrest = state.zb[jcrest, l]
    if config.options.iperm == 1
        r13 = ermean + (2.0 + slprun) * sigrun
        rsc = (rcrest - ermean) / max(r13 - ermean, 1e-12)
        rkappa = 2.0 + 0.5 / max(rsc, 1e-6)^3
    else
        dum = min(4.0 * slprun, 1.0)      # bdj 2014-10-02: cap at 1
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

    state.r13 = r13; state.r2p = r2p; state.r1p = r1p
    state.rkappa = rkappa; state.potf = potf
    state.runup_swl = swl
    return nothing
end
