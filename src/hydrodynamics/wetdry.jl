# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    probwd(pw, a, us, uc) -> Float64

Swash-zone probability of sediment motion from the wet probability `pw`,
`a` = PWET/(AGWD·g·H), swash velocity `us` and critical velocity `uc`.
"""
@inline function probwd(pw::Float64, a::Float64, us::Float64, uc::Float64)
    if abs(us) <= uc
        return pw * exp(-a * (uc - us)^2)
    elseif us > uc
        return pw
    else
        return pw * (1.0 - exp(-a * (uc + us)^2) + exp(-a * (uc - us)^2))
    end
end

function _swash_hwdmin_fortran(config)
    iprofl = profile_mode(config.user)
    if iprofl == 1 && !has_porous(config.user)
        dx_min = is_telescoping(config.grid) ? config.grid.dx_fine : config.grid.dx
        return dx_min >= 0.05 ? 1e-3 : sediment(config.user).d50
    end
    return iprofl >= 1 ? 1e-4 : 1e-6
end
function swash_hwdmin_floor(config)
    v = config.user.solver.swash_hwdmin
    v === nothing && return 1e-3
    v isa Float64 && return v
    v === :fortran && return _swash_hwdmin_fortran(config)
    throw(ArgumentError("swash_hwdmin: expected nothing, a number or :fortran, got $v"))
end
function swash_hwdmin_term(config)
    v = config.user.solver.swash_hwdmin
    v === nothing && return 1e-6
    return swash_hwdmin_floor(config)
end

"""
    gbwd(r) -> Float64

Bottom shear stress function for wet-dry zone.
"""
function gbwd(r::Float64)
    if r ≥ 0.0
        return 1.0 + 1.77245 * r + r * r
    else
        r2 = r * r
        return 2.0 * exp(-r2) - r2 - 1.0 + 1.77245 * r * (3.0 - 2.0 * erfcc(r))
    end
end

"""
    gdwd(r, x) -> Float64

Vegetation drag function for wet-dry zone.
"""
function gdwd(r::Float64, x::Float64)
    ex = exp(-x)
    sx = sqrt(max(x, 0.0))
    fx = 1.0 - erfcc(sx)
    r2 = r * r
    if r ≥ 0.0
        return 2.0 - (x + 2.0) * ex + r * (1.77245 * x - 3.0 * sx * ex +
               1.77245 * (1.5 - x) * fx) + r2 * (1.0 - ex)
    else
        er2 = exp(-r2)
        fr = 1.0 - erfcc(r)
        c = (x + 2.0 + r2 + 3.0 * r * sx) * ex
        if x ≤ r2
            return 2.0 * x * er2 - 2.0 - r2 + 1.77245 * r * ((x - 1.5) * fx +
                   2.0 * x * fr + x) + c
        else
            return 4.0 * er2 - 2.0 - r2 + 5.317362 * r * fr + 1.77245 * r * (x +
                   (1.5 - x) * fx) - c
        end
    end
end

"""
    tranwd!(f1, jr, f2, js, je)

Connect wave-field `f1[1:jr]` with swash-field `f2[js:je]`: overwrites
`f1[jr+1:je]`, blending the overlap if `jr ≥ js`.
"""
function tranwd!(f1::AbstractVector, jr::Int, f2::AbstractVector, js::Int, je::Int)
    if jr ≥ js
        @inbounds for j in js:jr
            f1[j] = 0.5 * (f1[j] + f2[j])
        end
        @inbounds for j in (jr + 1):je
            f1[j] = f2[j]
        end
    else
        dsr = Float64(js - jr)
        @inbounds for j in (jr + 1):js
            dum = Float64(js - j) / dsr
            f1[j] = f1[jr] * dum + f2[js] * (1.0 - dum)
        end
        @inbounds for j in (js + 1):je
            f1[j] = f2[j]
        end
    end
    return nothing
end

"""
    wetdry!(state, config, itime, l, iteqo)

Swash-zone hydrodynamics from `JWD` to `JDRY`: `state.pwet`, `hwd`, `uswd`,
`umeawd`, `ustdwd`, `sigwd`, `qotf`, `jwd`, `jdry`, `swash_still`. In the default
mode with IWCINT = 1, `state.qwx` keeps the last swash water flux, as cshore.f's
global QWX (read by LWAVE at node 1 of the next march).
"""
function wetdry!(state::CshoreState, config::CshoreConfig, itime::Int, l::Int, iteqo::Int)
    q = _wetdry!(state, config, itime, l, iteqo)
    _fortran_qwx(config) && !isnan(q) && (state.qwx = q)
    return nothing
end

_fortran_qwx(config::CshoreConfig) = config.user.solver.fortran_numerics && config.user.hydro.wave_current

function _wetdry!(state::CshoreState, config::CshoreConfig, itime::Int, l::Int, iteqo::Int)
    dxf    = state.dxf
    uniform = !is_telescoping(config.grid)
    gamma  = config.user.hydro.breaking.gamma
    iveg = veg_mode(config.user)
    jmax_l = state.jmax[l]

    oc = config.swash
    awd  = oc.awd  > 0 ? oc.awd  :
           (((is_morphodynamic(config.user) && !is_dike_mode(config.user)) && !has_porous(config.user)) ? 1.6 : 2.0)
    ewd  = oc.ewd  > 0 ? oc.ewd  : (has_porous(config.user) ? 0.01 : 0.015)
    cwd  = 0.75 * sqrt(pif())
    aqwd = cwd * awd
    bwd  = (2.0 - 9.0 * pif() / 16.0) * awd^2 + 1.0
    agwd = awd^2
    auwd = 0.5 * sqrt(pif()) * awd
    iperm = has_porous(config.user) && !has_infiltration(config.user)
    (; wpm, alsta, alsta2, besta1, be2, be4, sdp) = _seepage_coefficients(config)

    state.wpm_derived = wpm

    jcrest = state.jcrest[l]
    hwdmin   = swash_hwdmin_floor(config)
    hwd_term = swash_hwdmin_term(config)

    trans = config.user.hydro.transmission
    pond = _ponding(config)
    state.swash_still = false
    if iteqo ≤ 2
        state.jwd = state.jswl[l]
        trans && state.ioflow == 1 && (state.jwd = jcrest)
        if !config.user.solver.fortran_numerics && state.march_abort == 1 && state.jr < state.jswl[l] && !pond && !trans
            jr0 = state.jr; eta = state.wsetup[jr0]; jlast = state.jswl[l]
            @inbounds for j in (jr0 + 1):state.jmax[l]
                hj = max(state.swldep[j, l] + eta, 0.0)
                hj > 0.0 && (jlast = max(jlast, j))
                state.wsetup[j] = eta
                state.hwd[j] = hj; state.sigwd[j] = 0.0
                state.umeawd[j] = 0.0; state.ustdwd[j] = 0.0
                state.vmeawd[j] = 0.0; state.vstdwd[j] = 0.0
                state.pwet[j] = hj > 0.0 ? 1.0 : 0.0
                iperm && (state.upmwd[j] = 0.0)
            end
            state.jwd = min(jr0 + 1, state.jmax[l]); state.jdry = min(jlast, state.jmax[l])
            state.swash_still = true
            state.h1 = state.hwd[state.jwd]
            _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
            return NaN
        end
        if (is_morphodynamic(config.user) && !is_dike_mode(config.user)) && state.jwd > state.jr && !pond &&
           (config.user.solver.fortran_numerics || state.jwd - state.jr > config.user.solver.swash_start_gap)
            state.jwd = state.jr
            state.jdry = state.jr
            state.h1 = state.h[state.jr]
            _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
            return NaN
        end
        if state.jwd > state.jr
            state.jwd = state.jr
        end
        if config.user.hydro.submerged_transmission && state.jr > state.jwd + 1
            state.jwd = state.jr - 1
        end
        state.h1 = state.h[state.jwd]
    end

    jwd = state.jwd
    h1  = state.h1
    h1 = max(h1, 1e-6)
    state.hwd[jwd] = h1
    bgh3 = bwd * GRAV * h1^3

    ssp_50 = 1.0
    a_corr = 1.0
    correct = gamma / SQR8
    correct = 0.5 * (1.0 + correct) + 0.5 * (1.0 - correct) * tanh(a_corr * (state.ssp - ssp_50))

    state.sigwd[jwd] = correct * h1
    pmg1 = awd / sqrt(GRAV)
    pmgh1 = pmg1 / h1
    pmgh = 0.0; pmg = 0.0
    swl_bc = config.boundary.swlbc[itime]
    eta_wd  = iperm ? zeros(jmax_l) : Float64[]
    etap_wd = iperm ? zeros(jmax_l) : Float64[]

    vg_wd = (iveg == 0) ? nothing : veg_drag(config.user)
    @inline function _dg_wd(jj::Int, r::Float64, coef::Float64, dxj::Float64)
        fb2_j = state.fb2[jj, l]
        dum_v = state.hwd[jj] / max(state.pwet[jj], 1e-12)
        xv = dum_v > 0.0 ? state.vegh[jj, l] / dum_v : 0.0
        veginp_j = size(vg_wd.vegfb, 1) >= jj ?
                   (config.user.solver.fortran_numerics ? fb2_j * vg_wd.vegfb[jj, l] :
                    0.5 * vg_wd.vegcd * vg_wd.vegn[jj, l] * vg_wd.vegb[jj, l]) : 0.0
        return coef * dxj * (fb2_j * gbwd(r) + veginp_j * dum_v * gdwd(r, xv))
    end
    fortran_dry_test = config.user.solver.fortran_numerics
    @inline function _perm_swash!(j::Int, jp1::Int, qwave::Float64, pm::Float64,
                                  dxj::Float64, rescale::Bool)
        zp1 = _zp_por(state, jp1, l)
        if _hp_por(state, jp1, l) <= 0.0 || !isfinite(zp1)
            state.upmwd[jp1] = 0.0
            state.qp[jp1] = 0.0
            return 0.0
        end
        eta_wd[jp1] = state.hwd[jp1] + state.zb[jp1, l]
        dum = zp1
        if dum < swl_bc && zp1 >= _zp_por(state, j, l)
            dum = swl_bc
        end
        etap_wd[jp1] = state.zb[jp1, l] * state.pwet[jp1] + dum * (1.0 - state.pwet[jp1])
        if etap_wd[jp1] < zp1; etap_wd[jp1] = zp1; end
        cg = (eta_wd[jp1] - eta_wd[j]) / dxj
        upm = (sqrt(alsta2 + be4 * abs(cg)) - alsta) / be2
        if cg > 0.0; upm = -upm; end
        state.upmwd[jp1] = upm
        state.qp[jp1] = upm * (min(etap_wd[jp1], _ztop_por(state, jp1, l)) - zp1) * state.pwet[jp1]
        if rescale
            dq = state.qo[l] - qwave
            if state.qp[jp1] < dq && abs(state.qp[jp1]) > 1e-5
                state.upmwd[jp1] = state.upmwd[jp1] * dq / state.qp[jp1]
                state.qp[jp1] = dq
            end
        end
        return pm * wpm * dxj * 0.5 * (state.pwet[jp1] + state.pwet[j]) /
               sqrt(0.5 * (state.hwd[jp1] + state.hwd[j]))
    end

    state.pwet[jwd] = 1.0
    if !iperm
        qwx = state.qo[l]
        if has_infiltration(config.user)
            state.qp[jwd] = 0.0
        end
    else
        qwx = state.qo[l] - state.qp[jwd]
        state.upmwd[jwd] = state.upmean[jwd]
        eta_wd[jwd]  = h1 + state.zb[jwd, l]
        etap_wd[jwd] = state.zb[jwd, l]
    end

    qs = qwx - aqwd * h1 * sqrt(GRAV * h1)
    if qs > 0.0; qs = 0.0; end
    state.uswd[jwd] = qs / h1
    state.umeawd[jwd] = auwd * sqrt(GRAV * h1) + state.uswd[jwd]
    dum = agwd * GRAV * h1 - (state.umeawd[jwd] - state.uswd[jwd])^2
    if dum < 0.0
        state.jdry = jwd
        _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
        return qwx
    end
    state.ustdwd[jwd] = sqrt(dum)

    a_val = qwx^2 / bgh3
    a1 = a_val

    wdn = 1.01 + 0.98 * tanh(state.qo[l]^2 / bgh3)^0.3
    w1  = wdn - 1.0
    bnwd = bwd * (1.0 + a1) * (2.0 - wdn) / max(w1, 1e-12)

    jend = jmax_l - 1
    trans && state.jsl < jmax_l && (jend = state.jsl1 - 1)
    lstart = 1
    g_arr  = zeros(jmax_l)
    dg_arr = zeros(jmax_l)
    h2 = h1
    d_val = 0.0
    ah = agwd / max(h1, 1e-12)
    bn12 = 0.0

    jc_peak = jcrest
    hc_peak = h1
    pc_peak = 1.0
    qwc = qwx

    pci = 1.0
    qwc2 = qwc^2
    bg = bwd * GRAV
    cpc = 0.0
    ab_ds = 0.0

    ds_init = false
    f_undef_hc = config.user.solver.fortran_numerics
    wds = state.wd_save
    if jwd > jend
        state.jdry = state.jr
        _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
        return qwx
    end

    for j in jwd:jend
        jp1 = j + 1

        iupslp = false
        jdum_crest = pond ? jmax_l : jcrest
        if j < jdum_crest && state.zb[jp1, l] ≥ state.zb[j, l]
            iupslp = true
        end
        if j == jwd
            iupslp = true
        end
        if pond && state.nopond == 0 && state.jxw <= jp1 <= state.jx2
            iupslp = false
        end

        if iupslp
            if lstart == 1
                h2 = state.hwd[j]
                bn12 = bnwd * (h1 / max(h2, 1e-12))^w1
                d_val = bn12 - state.zb[j, l] / h1
                ah = agwd / h1
                g_arr[j] = 0.0

                dum_qwx = qwx - qs
                r = abs(dum_qwx) < 1e-3 ? 0.0 : cwd * qs / dum_qwx
                dg_arr[j] = vg_wd === nothing ? 0.0 : _dg_wd(j, r, ah, dxf[j])
                lstart = 0
            end

            cx = d_val + state.zb[jp1, l] / h1
            wpgh = 0.0
            if iperm && _hp_por(state, jp1, l) > 0.0
                pmgh = pmgh1 * (0.5 * (_hp_por(state, j, l) + _hp_por(state, jp1, l)) / sdp)^0.3
                wpgh = pmgh * wpm * state.pwet[j] * dxf[j] / sqrt(state.hwd[j])
            end
            dgjp1 = dg_arr[j] + wpgh

            converged_wd = false
            for _iteh in 1:20
                g_arr[jp1] = g_arr[j] + dgjp1
                c = cx + g_arr[jp1]
                if c ≤ 0.0
                    state.jdry = j
                    _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
                    return qwx
                end
                y = (c / bn12)^(1.0 / w1)
                state.hwd[jp1] = h2 / y
                if state.hwd[jp1] > state.hwd[j]
                    state.hwd[jp1] = state.hwd[j]
                end
                y = h1 / state.hwd[jp1]
                dum_pw = (1.0 + a1) * y^wdn - a_val * y^3
                if dum_pw < 1.0
                    state.pwet[jp1] = state.pwet[j]
                else
                    state.pwet[jp1] = 1.0 / dum_pw
                    if state.pwet[jp1] > state.pwet[j]
                        state.pwet[jp1] = state.pwet[j]
                    end
                end
                qwave = aqwd * state.hwd[jp1] * sqrt(GRAV * state.hwd[jp1] / max(state.pwet[jp1], 1e-12))
                if iperm
                    wpgh = _perm_swash!(j, jp1, qwave, pmgh, dxf[j], true)
                    qwx = state.qo[l] - state.qp[jp1]
                    a_val = qwx^2 / bgh3
                end
                if has_infiltration(config.user); state.qp[jp1] = 0.0; end

                qs_new = qwx - qwave
                if qs_new > 0.0; qs_new = 0.0; end
                qs = qs_new
                state.uswd[jp1] = qs_new / max(state.hwd[jp1], 1e-12)
                dum_qwx2 = qwx - qs_new
                r = abs(dum_qwx2) < 1e-3 ? 0.0 : cwd * qs_new / dum_qwx2
                dg_arr[jp1] = vg_wd === nothing ? 0.0 : _dg_wd(jp1, r, ah, dxf[j])

                dum_iter = 0.5 * (dg_arr[j] + dg_arr[jp1]) + wpgh
                if abs(dum_iter - dgjp1) ≤ 1e-5
                    g_arr[jp1] = g_arr[j] + dum_iter
                    if jp1 < jmax_l && state.zb[jp1 + 1, l] < state.zb[jp1, l]
                        jc_peak = jp1
                        hc_peak = state.hwd[jp1]
                        pc_peak = state.pwet[jp1]
                        qwc = qwx
                        lstart = 2
                        f_undef_hc && (wds[1] = jc_peak; wds[2] = hc_peak; wds[3] = pc_peak; wds[4] = qwc)
                    else
                        if j == jwd; lstart = 1; end
                    end
                    converged_wd = true
                    break
                end
                dgjp1 = dum_iter
            end
        else
            if f_undef_hc && lstart != 2 && !ds_init
                if pond || isnan(wds[5]) || isnan(wds[1])
                    state.jdry = j
                    _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
                    return qwx
                end
                jc_peak = Int(wds[1]); hc_peak = wds[2]; pc_peak = wds[3]; qwc = wds[4]
                pci = wds[5]; qwc2 = wds[6]; cpc = wds[7]; ab_ds = wds[8]
                ds_init = true
            end
            if lstart == 2
                ds_init = true
                pci = 1.0 / max(pc_peak, 1e-12)
                qwc2 = qwc^2
                bg = bwd * GRAV
                cpc = 0.5 * pc_peak / bwd / max(hc_peak, 1e-12)
                ab_ds = 0.25 * pc_peak * qwc2 / (bg * max(hc_peak, 1e-12)^3)
                f_undef_hc && (wds[5] = pci; wds[6] = qwc2; wds[7] = cpc; wds[8] = ab_ds)
                g_arr[j] = 0.0

                qs_ds = state.uswd[j] * state.hwd[j]
                dum_qwc = qwc - qs_ds
                r = abs(dum_qwc) < 1e-3 ? 0.0 : cwd * qs_ds / dum_qwc
                dg_arr[j] = vg_wd === nothing ? agwd * dxf[j] * state.fb2[j, l] * gbwd(r) :
                            _dg_wd(j, r, agwd, dxf[j])
                lstart = 0
            end

            dzb = state.zb[jc_peak, l] - state.zb[jp1, l]
            if pond && state.nopond == 0 && state.jxw <= jp1 <= state.jx2
                state.jx2 < jmax_l && (dzb = state.zb[jc_peak, l] - state.zw)
                qwx = state.qo[l] - (state.qo[l] - state.qm) * (state.xb[jp1] - state.xb[state.jxw]) /
                                    (state.xb[state.jx2] - state.xb[state.jxw])
                a_val = qwx^2 / bgh3
            end

            infilt_active = (has_infiltration(config.user)) &&
                            (!has_porous(config.user)) && (wpm > 0.0)
            wpgh_infilt = 0.0
            if infilt_active
                wpgh_infilt = pmg1 * wpm * state.pwet[j] * dxf[j] /
                              sqrt(max(state.hwd[j], hwdmin))
            end
            if iperm
                wpgh_infilt = 0.0
                if _hp_por(state, jp1, l) > 0.0
                    pmg = pmg1 * (0.5 * (_hp_por(state, j, l) + _hp_por(state, jp1, l)) / sdp)^0.3
                    wpgh_infilt = pmg * wpm * state.pwet[j] * dxf[j] / sqrt(state.hwd[j])
                end
            end
            dgjp1 = dg_arr[j] + wpgh_infilt

            converged_ds = false
            for _iteh in 1:20
                g_arr[jp1] = g_arr[j] + dgjp1
                c_ds = cpc * (dzb - g_arr[jp1])
                if c_ds < 0.0; c_ds = 0.0; end
                if hc_peak < 1e-6
                    state.jdry = j
                    _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
                    return qwx
                end
                y = state.hwd[j] / hc_peak

                for _newton in 1:200
                    dum_inv = 1.0 / (y * y)
                    f_val = y - 1.0 + ab_ds * (dum_inv - 1.0) - c_ds
                    df_val = 1.0 - 2.0 * ab_ds * dum_inv / y
                    if abs(df_val) < 1e-6
                        state.jdry = j
                        _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
                        return qwx
                    end
                    ynew = y - f_val / df_val
                    if abs(ynew - y) ≤ 1e-6
                        y = ynew
                        break
                    end
                    y = ynew
                end

                state.hwd[jp1] = y * hc_peak
                if state.hwd[jp1] < 1e-6
                    state.jdry = j
                    _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
                    return qwx
                end
                if state.hwd[jp1] > state.hwd[j]
                    state.hwd[jp1] = state.hwd[j]
                end

                if iperm || has_infiltration(config.user)
                    dum_pw = pci + (qwc2 - qwx^2) / bg / state.hwd[jp1]^3
                    if dum_pw < pci; dum_pw = pci; end
                    state.pwet[jp1] = 1.0 / dum_pw
                else
                    state.pwet[jp1] = pc_peak
                end
                if state.pwet[jp1] > state.pwet[j]
                    state.pwet[jp1] = state.pwet[j]
                end

                qwave = aqwd * state.hwd[jp1] * sqrt(GRAV * state.hwd[jp1] / max(state.pwet[jp1], 1e-12))
                if iperm
                    wpgh_infilt = _perm_swash!(j, jp1, qwave, pmg, dxf[j], false)
                    qwx = state.qo[l] - state.qp[jp1]
                    a_val = qwx^2 / bgh3
                end
                if infilt_active
                    if jp1 > jcrest
                        state.qp[jp1] = state.qp[j] +
                                        0.5 * dxf[j] * wpm * (state.pwet[j] + state.pwet[jp1])
                        h_face = 0.5 * (state.hwd[j] + state.hwd[jp1])
                        config.user.solver.fortran_numerics || (h_face = max(h_face, hwdmin))
                        dum_infilt = wpm * dxf[j] * 0.5 * (state.pwet[j] + state.pwet[jp1])
                        wpgh_infilt = pmg1 * dum_infilt / sqrt(h_face)
                        qwx = state.qo[l] - state.qp[jp1]
                        a_val = qwx^2 / bgh3
                    else
                        state.qp[jp1] = 0.0
                        wpgh_infilt = 0.0
                    end
                end

                qs_ds = qwx - qwave
                if !pond && j ≥ jcrest && qs_ds < 0.0; qs_ds = 0.0; end
                if state.hwd[jp1] < 1e-3 && qs_ds > 1e-3; qs_ds = 1e-3; end
                qs = qs_ds
                state.uswd[jp1] = qs_ds / max(state.hwd[jp1], 1e-12)

                dum_qds = qwx - qs_ds
                r = abs(dum_qds) < 1e-3 ? 0.0 : cwd * qs_ds / dum_qds
                dg_arr[jp1] = vg_wd === nothing ? agwd * dxf[j] * state.fb2[jp1, l] * gbwd(r) :
                              _dg_wd(jp1, r, agwd, dxf[j])

                dum_iter = 0.5 * (dg_arr[j] + dg_arr[jp1]) + wpgh_infilt
                if abs(dum_iter - dgjp1) ≤ 1e-5
                    g_arr[jp1] = g_arr[j] + dum_iter
                    if !pond || state.nopond == 1
                        if jp1 < jcrest && jp1 < jmax_l && state.zb[jp1 + 1, l] ≥ state.zb[jp1, l]
                            lstart = 1
                        end
                    elseif jp1 == state.jx2
                        lstart = 1
                        qwx = state.qm
                        a_val = qwx^2 / bgh3
                    end
                    converged_ds = true
                    break
                end
                dgjp1 = dum_iter
            end
        end

        state.umeawd[jp1] = auwd * sqrt(GRAV * state.pwet[jp1] * state.hwd[jp1]) +
                             state.pwet[jp1] * state.uswd[jp1]
        state.sigwd[jp1] = correct * state.hwd[jp1] * sqrt(max(2.0 / max(state.pwet[jp1], 1e-12) -
                            2.0 + state.pwet[jp1], 0.0))
        dum_u = state.umeawd[jp1] - state.uswd[jp1]
        dum1 = state.pwet[jp1] * dum_u^2 - 2.0 * dum_u *
               (state.umeawd[jp1] - state.pwet[jp1] * state.uswd[jp1])
        dum_ustd = agwd * GRAV * state.hwd[jp1] + dum1
        if dum_ustd > 0.0
            state.ustdwd[jp1] = sqrt(dum_ustd)
        else
            state.jdry = j
            _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
            return qwx
        end

        if _angle_on(state, config)
            state.stheta[jp1] = state.stheta[jwd]
            state.vmeawd[jp1] = auwd * sqrt(GRAV * state.pwet[jp1] * state.hwd[jp1]) * state.stheta[jp1]
            dum_vs = 1.0 - 0.25 * pif() * state.pwet[jp1] * (2.0 - state.pwet[jp1])
            state.vstdwd[jp1] = awd * sqrt(GRAV * state.hwd[jp1] * max(dum_vs, 0.0)) * abs(state.stheta[jp1])
        end

        if state.hwd[jp1] < hwd_term
            state.jdry = jp1
            _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
            return qwx
        end

        if (jp1 - jwd > 6) && jp1 > 5
            span5 = uniform ? 5.0 * dxf[jp1 - 1] :
                    (state.xb[jp1] - state.xb[jp1 - 5])
            dh_dx = (state.hwd[jp1] - state.hwd[jp1 - 5]) / span5
            if dh_dx > -1e-6 && state.hwd[jp1] < 1e4 * (fortran_dry_test ? hwdmin : max(hwdmin, 1e-3)) &&
               state.zb[jp1, l] ≤ state.zb[jp1 - 5, l]
                state.jdry = jp1
                _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
                return qwx
            end
        end

        if j == jend
            state.jdry = jp1
        end
    end

    _finalize_qotf!(state, config, l, aqwd, jcrest; itime=itime, besta1=besta1)
    return qwx
end

"""
    _finalize_qotf!(state, config, l, aqwd, jcrest; itime, besta1)

Overtopping flux `state.qotf` at the crest node and, for IPERM=1, the seepage rate
`state.sprate` (FORTRAN WETDRY label 110); without overtopping, the modified
Kobayashi & de los Santos (2007) formula `0.2·ΔETA^1.5/√(BESTA1·ΔX)`.
"""
function _finalize_qotf!(state::CshoreState, config::CshoreConfig, l::Int,
                          aqwd::Float64, jcrest::Int; itime::Int=1, besta1::Float64=0.0)
    state.qotf  = 0.0
    state.sprate = 0.0
    iperm = has_porous(config.user) && !has_infiltration(config.user)
    jdam = is_dike_mode(config.user) ? jcrest : state.jswl[l]
    jmax_l = state.jmax[l]
    if state.jdry ≥ jcrest && jdam < jmax_l
        j = jcrest
        if state.jwd == jmax_l
            j = jmax_l
        end
        if j ≤ length(state.hwd) && state.hwd[j] > 0.0 && state.pwet[j] > 0.0
            state.qotf = aqwd * state.hwd[j] * sqrt(GRAV * state.hwd[j] / state.pwet[j])
        end
        if iperm && (state.jdry == jmax_l || config.user.hydro.transmission)
            state.sprate = max(state.qp[jcrest], 0.0)
        end
    end
    if _ponding(config) && state.nopond == 0
        state.qd = state.qotf
        if state.jdry == jmax_l
            if state.zw < state.zb[jmax_l, l]
                hm = state.hwd[jmax_l]; pm = state.pwet[jmax_l]
                state.qm = (hm > 0.0 && pm > 0.0) ? aqwd * hm * sqrt(GRAV * hm / pm) : 0.0
                state.qm > state.qotf && (state.qm = state.qotf)
            else
                state.qm = state.qotf
            end
        else
            state.qm = 0.0
        end
        jcrest == state.jxw && (state.qotf = state.qm)
    end
    if iperm && state.qotf == 0.0 && besta1 > 0.0
        jsep = state.jr
        if state.zb[jsep, l] > config.boundary.swlbc[itime] && isfinite(_zp_por(state, jsep, l))
            if config.user.hydro.transmission
                jdum = state.jsl1
                deta = state.zb[jsep, l] - state.zb[jdum, l]
            else
                jdum = jsep
                dum = _zp_por(state, jsep, l)
                for jj in (jsep + 1):jmax_l
                    if _zp_por(state, jj, l) >= dum
                        dum = _zp_por(state, jj, l)
                        jdum = jj
                    end
                end
                deta = state.zb[jsep, l] - _zp_por(state, jdum, l)
            end
            dxs = state.xb[jdum] - state.xb[jsep]
            if deta > 0.0 && dxs > 0.0
                state.sprate = 0.2 * deta^1.5 / sqrt(besta1 * dxs)
            end
        end
    end
    return nothing
end

"""
    _seepage_coefficients(config) -> (; wpm, alsta, alsta2, besta1, be2, be4, sdp)

FORTRAN PARAM's Forchheimer coefficients and maximum seepage velocity WPM: sand
bed for INFILT = 1, stone layer for IPERM = 1, else `SwashConfig.wpm`.
"""
function _seepage_coefficients(config::CshoreConfig)
    oc = config.swash
    iperm = has_porous(config.user) && !has_infiltration(config.user)
    alsta = 0.0; alsta2 = 0.0; besta1 = 0.0; be2 = 0.0; be4 = 0.0; sdp = 1.0
    wpm = if has_infiltration(config.user)
        d50_sand = sediment(config.user).d50
        poro = 1.0 - sediment(config.user).sporo1
        C_s  = 1.0 - poro
        wnu  = 1.0e-6
        α  = 1000.0 * wnu * C_s^2 / (poro * d50_sand)^2
        β1 = 5.0 * C_s / poro^3 / d50_sand
        alsta  = α  / GRAV
        besta1 = β1 / GRAV
        alsta2 = alsta * alsta
        be2    = 2.0 * besta1
        be4    = 2.0 * be2
        (sqrt(alsta2 + be4) - alsta) / be2
    elseif iperm
        p_in = porous(config.user)
        snp  = p_in === nothing ? 0.4  : p_in.snp
        sdp  = p_in === nothing ? 0.05 : p_in.sdp
        wnu  = p_in === nothing ? 1.0e-6 : p_in.wnu
        C_p  = 1.0 - snp
        α  = 1000.0 * wnu * C_p^2 / (snp * sdp)^2
        β1 = 5.0 * C_p / snp^3 / sdp
        alsta  = α  / GRAV
        besta1 = β1 / GRAV
        alsta2 = alsta * alsta
        be2    = 2.0 * besta1
        be4    = 2.0 * be2
        (sqrt(alsta2 + be4) - alsta) / be2
    else
        oc.wpm > 0 ? oc.wpm : 0.0
    end

    return (; wpm, alsta, alsta2, besta1, be2, be4, sdp)
end
