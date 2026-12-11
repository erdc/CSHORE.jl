# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    WaveParams

Offshore-boundary wave parameters at the current model time.
"""
Base.@kwdef struct WaveParams
    tp::Float64
    hrms0::Float64
    angle::Float64
    swl::Float64
    wkpo::Float64
    wset::Float64 = NaN
end

"""
    lwave_dispersion(wd, wkpo, tp; qdisp=0.0, x0=nothing, tol=1e-7) -> (wkp, x, wn, cp, wt)

Newton solution of ω² = g·k·tanh(k·h) in `x = k·h`: `wkp` = k (1/m), `wn` = Cg/Cp,
`cp` (m/s), `wt` local period (s). `qdisp`: current flux (zero for IWCINT=0).
"""
function lwave_dispersion(wd::Float64, wkpo::Float64, tp::Float64;
                          qdisp::Float64=0.0, x0::Union{Nothing,Float64}=nothing,
                          tol::Float64=1e-7, max_iter::Int=200,
                          wn_prev_iterate::Bool=false)
    wd > 0 || throw(ArgumentError("water depth must be > 0, got $wd"))
    D = wd * wkpo
    x = x0 === nothing ? D / sqrt(tanh(D)) : x0
    xprev = x

    if qdisp == 0.0
        for _ in 1:max_iter
            coth = 1.0 / tanh(x)
            xnew = x - (x - D * coth) / (1.0 + D * (coth^2 - 1.0))
            if abs(xnew - x) ≤ tol
                xprev = x
                x = xnew
                break
            end
            x = xnew
        end
        af = 2 * pif() / tp
    else
        B = tp * qdisp / (2 * pif()) / wd / wd
        for _ in 1:max_iter
            coth = 1.0 / tanh(x)
            C = 1.0 - B * x
            F  = x - D * C * C * coth
            FD = 1.0 + D * C * (2.0 * B * coth + C * (coth*coth - 1.0))
            xnew = x - F / FD
            if abs(xnew - x) ≤ tol
                xprev = x
                x = xnew
                break
            end
            x = xnew
        end
        af = sqrt(GRAV * x * tanh(x) / wd)
    end

    wkp = x / wd
    x2  = 2 * (wn_prev_iterate ? xprev : x)
    wn  = 0.5 * (1.0 + x2 / sinh(x2))
    wt  = 2 * pif() / af
    cp  = af / wkp
    return (wkp=wkp, x=x, wn=wn, cp=cp, wt=wt, af=af)
end

"""
    lwave!(state, config, j, l, wd, wave, qdisp=0.0)

Dispersion, wave angle (Snell; `state.wkpsin` set at j=1) and the radiation-stress,
energy-flux and roller coefficients at node `j` for mean depth `wd` (m).
`qdisp`: water flux affecting the wave period (0 unless IWCINT=1). With `nl_dispersion` the
amplitude correction solves g·k·tanh(kh)·(1 + (ka)²·f(kh)) = (ω − k·qdisp/wd)², and `cp`, `wt`
follow the intrinsic frequency ω − k·qdisp/wd (a non-positive one keeps the linear solution).
"""
function lwave!(state::CshoreState, config::CshoreConfig,
                j::Int, l::Int, wd::Float64, wave::WaveParams;
                qdisp::Float64=0.0, hrms_j::Float64=0.0)
    x0 = j == 1 ? nothing : state.wkp * wd
    disp = lwave_dispersion(wd, wave.wkpo, wave.tp; qdisp=qdisp, x0=x0,
                            wn_prev_iterate=config.user.solver.fortran_numerics)

    wkp_final = disp.wkp
    cp_final  = disp.cp
    wn_final  = disp.wn
    wt_final  = disp.wt

    if config.user.hydro.nl_dispersion && hrms_j > 1e-6
        ω   = 2 * pif() / wave.tp
        ω2  = ω * ω
        U   = qdisp / wd
        a   = hrms_j / sqrt(2.0)
        k   = disp.wkp
        for _ in 1:15
            kh_loc = k * wd
            sh_kh  = sinh(kh_loc)
            sh_kh < 1e-10 && break
            fkh = (8.0 + cosh(4.0 * kh_loc) - 2.0 * tanh(kh_loc)^2) /
                  (8.0 * sh_kh^4)
            !isfinite(fkh) && (fkh = 0.0)
            ka2 = (k * a)^2
            F   = GRAV * k * tanh(kh_loc) * (1.0 + ka2 * fkh) - (U == 0.0 ? ω2 : (ω - k * U)^2)
            dk   = k * 1e-5
            kh2  = (k + dk) * wd
            sh2  = sinh(kh2)
            fkh2 = (sh2 < 1e-10 || !isfinite(sh2)) ? fkh :
                   (8.0 + cosh(4.0*kh2) - 2.0*tanh(kh2)^2) / (8.0*sh2^4)
            !isfinite(fkh2) && (fkh2 = fkh)
            ka2b = ((k + dk) * a)^2
            Fdk  = GRAV * (k + dk) * tanh(kh2) * (1.0 + ka2b * fkh2) - (U == 0.0 ? ω2 : (ω - (k + dk) * U)^2)
            dFdk = (Fdk - F) / dk
            abs(dFdk) < 1e-20 && break
            k_new = k - F / dFdk
            k_new = clamp(k_new, disp.wkp * 0.3, disp.wkp)
            abs(k_new - k) < disp.wkp * 1e-7 && (k = k_new; break)
            k = k_new
        end
        σ = ω - k * U
        if σ > 0.0
            kh_c     = k * wd
            x2_c     = 2.0 * kh_c
            wn_final  = 0.5 * (1.0 + x2_c / sinh(x2_c))
            cp_final  = U == 0.0 ? ω / k : σ / k
            wt_final  = U == 0.0 ? disp.wt : 2 * pif() / σ
            wkp_final = k
        end
    end

    state.wkp      = wkp_final
    state.wkp_arr[j] = wkp_final
    state.cp[j]    = cp_final
    state.wn[j]    = wn_final
    state.wt[j]    = wt_final

    fsx = 2.0 * wn_final - 0.5
    fsy = 0.0
    fe  = wn_final * cp_final * wt_final

    if !_angle_on(state, config)
        state.stheta[j] = 0.0
        state.ctheta[j] = 1.0
    else
        if j == 1
            line_angle = length(config.bathymetry.agline) ≥ l ? config.bathymetry.agline[l] : 0.0
            dum = wave.angle - line_angle
            dum = dum > 180.0 ? dum - 360.0 : dum
            dum = dum < -180.0 ? dum + 360.0 : dum
            dum = clamp(dum, -80.0, 80.0)
            θ = _FORTRAN_NUM[] ? dum * pif() / 180.0 : deg2rad(dum)
            state.stheta[1] = sin(θ)
            state.ctheta[1] = cos(θ)
            state.wkpsin = state.wkp * state.stheta[1]
        else
            state.stheta[j] = clamp(state.wkpsin / state.wkp, -1.0, 1.0)
            θ = asin(state.stheta[j])
            state.ctheta[j] = cos(θ)
        end
        fsx -= wn_final * state.stheta[j]^2
        fsy  = wn_final * state.stheta[j] * state.ctheta[j]
        fe  *= state.ctheta[j]
    end

    if config.user.hydro.wave_current
        fe += wt_final * state.qwx / wd
    end

    state.fsx = fsx
    state.fsy = fsy
    state.fe  = fe

    if config.user.hydro.roller
        if !_angle_on(state, config)
            state.rx[j] = cp_final / GRAV
            state.re[j] = state.rx[j] * cp_final
        else
            dum = cp_final * state.ctheta[j] / GRAV
            state.rx[j] = dum * state.ctheta[j]
            state.ry[j] = dum * state.stheta[j]
            state.re[j] = dum * cp_final
        end
        state.rbeta[j] = state.rbzero
        if state.bslope[j, l] > 0.0
            state.rbeta[j] += state.bslope[j, l] * state.ctheta[j]
        end
    end

    return state
end

"""
    dbreak!(state, config, j, l, whrms, wd, wt_j)

Breaking at node `j` from local Hrms `whrms`, depth `wd` and period `wt_j`:
`state.abreak` (steep-slope factor), `state.qbreak` (fraction of breaking waves),
`state.dbsta` (normalized dissipation).
"""
function dbreak!(state::CshoreState, config::CshoreConfig,
                 j::Int, l::Int, whrms::Float64, wd::Float64, wt_j::Float64)
    ab = (2 * pif() / (state.wkp * wd)) * state.bslope[j, l] * state.ctheta[j] / 3.0
    ab = max(ab, 1.0)
    state.abreak[j] = ab

    kh = state.wkp * wd
    γ = if config.user.hydro.breaking.method === :ruessink2003
        clamp(config.user.hydro.breaking.a * kh + config.user.hydro.breaking.b, config.user.hydro.breaking.min, config.user.hydro.breaking.max)
    elseif config.user.hydro.breaking.method === :steepness_sr
        L_local = state.wkp > 0 ? (2π / state.wkp) : 0.0
        Hs_over_L = (L_local > 0 && whrms > 0) ?
                     (sqrt(2.0) * whrms / L_local) : 0.0
        clamp(config.user.hydro.breaking.sr_slope * sqrt(max(Hs_over_L, 0.0)),
              config.user.hydro.breaking.min, config.user.hydro.breaking.max)
    else
        config.user.hydro.breaking.gamma
    end
    if config.user.hydro.breaker_delay_lam > 0.0 && j > 1
        Ld = config.user.hydro.breaker_delay_lam * PI2 / max(state.wkp, 1e-6)
        xj = state.xb[j]; sw = 0.0; sh = 0.0
        @inbounds for k in j:-1:1
            dxk = xj - state.xb[k]
            dxk > Ld && break
            w = 1.0 - dxk / Ld
            sw += w; sh += w * max(state.h[k], 0.0)
        end
        if sw > 0.0
            wd_eff = sh / sw
            if config.user.hydro.breaker_delay_mode === :onset
                qb_up = clamp(state.qbreak[j-1], 0.0, 1.0)
                wd_eff = wd + (1.0 - qb_up) * (wd_eff - wd)
            end
            kh = state.wkp * wd_eff
        end
    end
    hm = 0.88 / state.wkp * tanh(γ * kh / 0.88)

    if whrms > 1e-10 && config.user.hydro.breaking_fraction === :baldock
        state.qbreak[j] = exp(-(hm / whrms)^2)
    elseif whrms > 1e-10
        B = (whrms / hm)^2
        if B < 0.99999 && !config.user.solver.fortran_numerics
            y = -1.0 / B
            for _ in 1:100
                ey = exp(y)
                dy = (1.0 - ey + B * y) / (B - ey)
                y -= dy
                abs(dy) ≤ 1e-12 * max(1.0, abs(y)) && break
            end
            state.qbreak[j] = exp(y)
        elseif B < 0.99999
            qbold = B / 2.0
            qb = qbold
            for _ in 1:200
                qb = qbold - (1.0 - qbold + B * log(qbold)) / (B / qbold - 1.0)
                if qb ≤ 0.0
                    qb = qbold / 2.0
                end
                if abs(qb - qbold) ≤ 1e-6
                    break
                end
                qbold = qb
            end
            state.qbreak[j] = qb
        else
            state.qbreak[j] = 1.0
            hm = whrms
        end
    else
        state.qbreak[j] = 0.0
        hm = whrms
    end

    qbreak_delayed = state.qbreak[j]
    if config.user.hydro.breaking.delay > 0.0 && whrms > 1e-10
        B = (whrms / hm)^2
        smooth_factor = 1.0 - exp(-B / (config.user.hydro.breaking.delay + 0.1))
        hm_delayed = hm / (1.0 + config.user.hydro.breaking.delay * (1.0 - smooth_factor))
        B_delayed = (whrms / hm_delayed)^2
        if B_delayed < 0.99999
            qbold = B_delayed / 2.0
            qb = qbold
            for _ in 1:50
                qb = qbold - (1.0 - qbold + B_delayed * log(qbold)) / (B_delayed / qbold - 1.0)
                if qb ≤ 0.0
                    qb = qbold / 2.0
                end
                if abs(qb - qbold) ≤ 1e-6
                    break
                end
                qbold = qb
            end
            qbreak_delayed = qb
        else
            qbreak_delayed = 1.0
        end
    end

    state.dbsta[j] = if config.user.hydro.breaking_fraction === :baldock
        0.25 * ab * qbreak_delayed * (hm * hm + whrms * whrms) / wt_j
    else
        0.25 * ab * qbreak_delayed * hm * hm / wt_j
    end

    return state
end

"""
    friction_coefficients(ctheta, usigt, stheta, vsigt, iangle) -> (gbx, gf)

Bottom friction coefficients `gbx` and `gf`: closed form for `iangle = 0`
(normal incidence), approximate for `iangle = 1` (oblique).
"""
function friction_coefficients(ctheta::Float64, usigt::Float64,
                               stheta::Float64, vsigt::Float64, iangle::Int)
    if iangle == 1
        rm  = -usigt * ctheta - vsigt * stheta
        afm = abs(vsigt * ctheta - usigt * stheta)
        dum = usigt * usigt + vsigt * vsigt
        gbx = sqrg1() * (usigt - rm * ctheta) + usigt * afm
        gf  = sqrg2() + (1.0 + dum) * afm + sqrg1() * (dum + 2.0 * rm * rm)
        return (gbx, gf)
    else
        c1 = 1.0 - erfcc(usigt / SQR2)
        c2 = sqrg1() * exp(-usigt * usigt / 2.0)
        c3 = 1.0 + usigt * usigt
        gbx = c3 * c1 + c2 * usigt
        gf  = usigt * (c3 + 2.0) * c1 + (c3 + 1.0) * c2
        return (gbx, gf)
    end
end

const SQRG1_PI = sqrt(2.0 / π)
const SQRG2_PI = 2.0 * SQRG1_PI
@inline sqrg1() = _FORTRAN_NUM[] ? sqrt(2.0 / pif()) : SQRG1_PI
@inline sqrg2() = _FORTRAN_NUM[] ? 2.0 * sqrt(2.0 / pif()) : SQRG2_PI

"""
    longshore_vstgby(ctheta, usigt, stheta, gby) -> vsigt

`vsigt = VMEAN/SIGT` from the longshore shear stress factor `gby`.
"""
function longshore_vstgby(ctheta::Float64, usigt::Float64, stheta::Float64, gby::Float64)
    gby == 0.0 && return 0.0
    B = sqrg1() * (1.0 + stheta * stheta)
    C = gby
    if gby > 0.0
        D = B * B + 4.0 * ctheta * C
        vsigt = D ≥ 0.0 ? 0.5 * (sqrt(D) - B) / ctheta : 0.0
        return vsigt < 0.0 ? 0.0 : vsigt
    else
        D = B * B - 4.0 * ctheta * C
        vsigt = D ≥ 0.0 ? 0.5 * (B - sqrt(D)) / ctheta : 0.0
        return vsigt > 0.0 ? 0.0 : vsigt
    end
end

"""
    gby_from_vsigt(ctheta, stheta, vsigt) -> gby

Inverse of `longshore_vstgby`: gby = vsigt·(c_θ·|vsigt| + B), B = √(2/π)·(1+sin²θ).
"""
function gby_from_vsigt(ctheta::Float64, stheta::Float64, vsigt::Float64)
    vsigt == 0.0 && return 0.0
    B = sqrg1() * (1.0 + stheta * stheta)
    return vsigt * (ctheta * abs(vsigt) + B)
end

"""
    ursell_number(hrms, k, h) -> Float64

Ur = (3/8)·Hs·k/(k·h)³ with Hs = √2·Hrms; `k` local wavenumber (1/m).
"""
@inline function ursell_number(hrms::Float64, k::Float64, h::Float64)
    (h <= 0.0 || k <= 0.0) && return 0.0
    kh = k * h
    hs = sqrt(2.0) * hrms
    return 0.375 * hs * k / kh^3
end

"""
    ruessink_skewness_asymmetry(ursell) -> (Sk, As)

Velocity skewness `Sk` (positive) and asymmetry `As` (negative, front-leaning)
from the Ursell number (Ruessink et al. 2012, Table 2).
"""
@inline function ruessink_skewness_asymmetry(ursell::Float64)
    ursell <= 0.0 && return (0.0, 0.0)
    p1, p2, p3, p4, p5, p6 = 0.0, 0.857, -0.471, 0.297, 0.815, 0.672
    log_ur = log10(ursell)
    B = p1 + (p2 - p1) / (1.0 + exp((p3 - log_ur) / p4))
    psi = -π / 2.0 * (1.0 - tanh(p5 / ursell^p6))
    Sk = B * cos(psi)
    As = B * sin(psi)
    return (Sk, As)
end

"""
    wave_shape(nl, hrms, k, h) -> (Sk, As)

(Sk, As) at one node, Ruessink et al. (2012), when `nl.enabled`; otherwise (0, 0).
"""
@inline function wave_shape(nl, hrms::Float64, k::Float64, h::Float64)
    nl.enabled || return (0.0, 0.0)
    return ruessink_skewness_asymmetry(ursell_number(hrms, k, h))
end

"""
    _update_fb2_swart!(state, config, j, l, sigt, T)

`Bed.friction_model = :swart`: friction factor from relative roughness (Swart
1974) at node `j`; orbital excursion A = √2·σ_T·T/(2π), σ_T = `sigt`.
"""
@inline function _update_fb2_swart!(state::CshoreState, config::CshoreConfig,
                                    j::Int, l::Int, sigt::Float64, T::Float64)
    b = config.user.bed
    A = sqrt(2.0) * sigt * T / (2pi)
    ks = b.ks_factor * surface_d50(state, config, j)
    r = A > 0.0 ? ks / A : Inf
    fw = r >= 0.63 ? b.fw_max : min(b.fw_max, exp(5.213 * r^0.194 - 5.977))
    state.fb2[j, l] = 0.5 * fw
    return nothing
end

@inline function _update_fb2_spatial!(state::CshoreState, config::CshoreConfig,
                                      j::Int, l::Int, ustd_j::Float64)
    ustd_j <= 1e-10 && return
    sed      = sediment(config.user)
    f_min    = config.user.bed.f_min
    gsgm1_d  = GRAV * (sed.sg - 1.0) * sed.d50
    theta    = f_min * ustd_j^2 / gsgm1_d
    theta_cr = sed.shield
    state.fb2[j, l] = if theta >= config.user.bed.theta_sheet
        config.user.bed.f_sheet
    elseif theta >= theta_cr
        f_min * (theta / theta_cr)^config.user.bed.f_ripple_exp
    else
        f_min
    end
end
