#==============================================================================
waves.jl — Wave transformation routines.

Ports:
  - LWAVE (line 2659-2785) — dispersion + refraction + roller kinematics
  - DBREAK (line 3085-3162) — wave breaking fraction & dissipation [STUB]
  - GBXAGF (line 2794-2829) — friction coefficients Gbx, Gf [STUB]
  - DISPERSION (line 6699-6725) — standalone dispersion solver [DONE via lwave_dispersion]
  - FINDHV2HTOMEME (line 6545-6698) — Ursell-number → H²/H mapping [STUB]

Signature differs from FORTRAN: pure functions that mutate `state` in-place
instead of using COMMON blocks.
==============================================================================#

"""
    WaveParams

Offshore-boundary wave parameters interpolated from the BC time series at the
current model time. Mirrors the FORTRAN scalars passed around in the main
time loop (`TP`, `WKPO`, `ANGLE`).
"""
Base.@kwdef struct WaveParams
    tp::Float64        # period (s)
    hrms0::Float64     # offshore Hrms (m)
    angle::Float64     # offshore wave angle (rad from shorenormal)
    swl::Float64       # still water level (m)
    wkpo::Float64      # deep-water wavenumber ω²/g
end

"""
    lwave_dispersion(wd, wkpo, tp; qdisp=0.0, x0=nothing, tol=1e-7) -> (wkp, x, wn, cp, wt)

Pure dispersion kernel extracted from LWAVE (lines 2688-2728 of the FORTRAN).

Solves the linear wave dispersion relation ω² = g·k·tanh(k·h) via Newton
iteration in the non-dimensional variable `x = k·h`, returning

    wkp  = k         wavenumber (1/m)
    x    = k·h
    wn   = Cg/Cp     group-velocity ratio
    cp   = ω/k       phase velocity (m/s)
    wt   = 2π/ω      local period (s; equal to `tp` with no current)

`qdisp` is a current-flux correction (passed to LWAVE as QDISP in the FORTRAN;
zero for the common IWCINT=0 case).

`x0` is an optional initial guess — pass the previous node's `k·h` during the
landward march for faster convergence, as the FORTRAN does (lines 2690-2694).
"""
function lwave_dispersion(wd::Float64, wkpo::Float64, tp::Float64;
                          qdisp::Float64=0.0, x0::Union{Nothing,Float64}=nothing,
                          tol::Float64=1e-7, max_iter::Int=200)
    wd > 0 || throw(ArgumentError("water depth must be > 0, got $wd"))
    D = wd * wkpo
    x = x0 === nothing ? D / sqrt(tanh(D)) : x0

    if qdisp == 0.0
        # No current — direct Newton on F(x) = x - D·coth(x)
        # FORTRAN line 2695-2700
        for _ in 1:max_iter
            coth = 1.0 / tanh(x)
            xnew = x - (x - D * coth) / (1.0 + D * (coth^2 - 1.0))
            if abs(xnew - x) ≤ tol
                x = xnew
                break
            end
            x = xnew
        end
        af = PI2 / tp
    else
        # With current — Newton on F(x) = x - D·C²·coth(x), C = 1 - B·x
        # FORTRAN line 2712-2720
        B = tp * qdisp / PI2 / wd / wd
        for _ in 1:max_iter
            coth = 1.0 / tanh(x)
            C = 1.0 - B * x
            F  = x - D * C * C * coth
            FD = 1.0 + D * C * (2.0 * B * coth + C * (coth*coth - 1.0))
            xnew = x - F / FD
            if abs(xnew - x) ≤ tol
                x = xnew
                break
            end
            x = xnew
        end
        af = sqrt(GRAV * x * tanh(x) / wd)
    end

    wkp = x / wd
    x2  = 2x
    wn  = 0.5 * (1.0 + x2 / sinh(x2))
    wt  = PI2 / af
    cp  = af / wkp
    return (wkp=wkp, x=x, wn=wn, cp=cp, wt=wt, af=af)
end

"""
    lwave!(state, config, j, l, wd, wave, qdisp=0.0)

Port of FORTRAN SUBROUTINE LWAVE (line 2659-2785).

Populates `state.cp[j]`, `state.wn[j]`, `state.stheta[j]`, `state.ctheta[j]`,
`state.fsx/fsy/fe` for node `j` along line `l`. Updates `state.wkp` (scalar)
and — on j=1 — also sets `state.wkpsin` (the Snell invariant `k·sin θ`).

Arguments:
- `wd` — mean water depth at the node (m).
- `wave` — current offshore `WaveParams` (holds `tp`, `angle`, `wkpo`).
- `qdisp` — water flux affecting wave period (0 unless IWCINT=1).
"""
function lwave!(state::CshoreState, config::CshoreConfig,
                j::Int, l::Int, wd::Float64, wave::WaveParams;
                qdisp::Float64=0.0)
    x0 = j == 1 ? nothing : state.wkp * wd
    disp = lwave_dispersion(wd, wave.wkpo, wave.tp; qdisp=qdisp, x0=x0)

    state.wkp   = disp.wkp
    state.cp[j] = disp.cp
    state.wn[j] = disp.wn
    state.wt[j] = disp.wt

    # Radiation-stress & energy-flux coefficients (lines 2729-2731)
    fsx = 2.0 * disp.wn - 0.5
    fsy = 0.0
    fe  = disp.wn * disp.cp * disp.wt

    if config.options.iangle == 0
        # Normally incident — skip refraction (lines 2734-2737)
        state.stheta[j] = 0.0
        state.ctheta[j] = 1.0
    else
        # Oblique incidence — Snell's law (lines 2746-2760)
        if j == 1
            line_angle = length(config.bathymetry.agline) ≥ l ? config.bathymetry.agline[l] : 0.0
            dum = wave.angle - line_angle
            dum = dum > 180.0 ? dum - 360.0 : dum
            dum = dum < -180.0 ? dum + 360.0 : dum
            dum = clamp(dum, -80.0, 80.0)
            θ = deg2rad(dum)
            state.stheta[1] = sin(θ)
            state.ctheta[1] = cos(θ)
            state.wkpsin = state.wkp * state.stheta[1]
        else
            state.stheta[j] = state.wkpsin / state.wkp
            θ = asin(state.stheta[j])
            state.ctheta[j] = cos(θ)
        end
        fsx -= disp.wn * state.stheta[j]^2
        fsy  = disp.wn * state.stheta[j] * state.ctheta[j]
        fe  *= state.ctheta[j]
    end

    if config.options.iwcint == 1
        fe += disp.wt * state.qwx / wd  # line 2766
    end

    state.fsx = fsx
    state.fsy = fsy
    state.fe  = fe

    # Roller kinematics (lines 2770-2782)
    if config.options.iroll == 1
        if config.options.iangle == 0
            state.rx[j] = disp.cp / GRAV
            state.re[j] = state.rx[j] * disp.cp
        else
            dum = disp.cp * state.ctheta[j] / GRAV
            state.rx[j] = dum * state.ctheta[j]
            state.ry[j] = dum * state.stheta[j]
            state.re[j] = dum * disp.cp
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

Port of FORTRAN SUBROUTINE DBREAK (line 3085-3156).

Computes at node `j`:
- `state.abreak[j]` — steep-slope dissipation factor (eq. 3102-3103)
- `state.qbreak[j]` — fraction of breaking waves (Newton iteration, 3131-3137)
- `state.dbsta[j]`  — time-averaged normalized breaking dissipation (3144)

Also updates `state.sismax = 1.0` (line 3150).

Arguments:
- `whrms` — local Hrms used for the breaking criterion (`HRMS(J)` or the
  predictor/corrector `HRMITE`)
- `wd`    — local mean water depth (`H(J)`, `HITE`, etc.)
- `wt_j`  — local wave period at node `j` (`WT(J)` from the FORTRAN, equal
  to `tp` in the common IWCINT=0 case)
"""
function dbreak!(state::CshoreState, config::CshoreConfig,
                 j::Int, l::Int, whrms::Float64, wd::Float64, wt_j::Float64)
    # Steep-slope factor (line 3102-3103)
    ab = (PI2 / (state.wkp * wd)) * state.bslope[j, l] * state.ctheta[j] / 3.0
    ab = max(ab, 1.0)
    state.abreak[j] = ab

    # Max breaker height (line 3124).  Ruessink, Walstra & Southgate (2003)
    # replaces the constant γ with γ(kh) = clamp(a·kh + b, γ_min, γ_max).
    kh = state.wkp * wd
    γ = if config.gamma_method === :ruessink2003
        clamp(config.gamma_a * kh + config.gamma_b, config.gamma_min, config.gamma_max)
    else
        config.gamma
    end
    hm = 0.88 / state.wkp * tanh(γ * kh / 0.88)

    # Fraction of breaking waves (line 3128-3142): Newton iteration on
    #   Qb - (1 - Qb + B·ln Qb)/(B/Qb - 1) = 0, with B = (Hrms/Hm)²
    if whrms > 1e-10
        B = (whrms / hm)^2
        if B < 0.99999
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

    # Normalized dissipation rate (line 3144)
    state.dbsta[j] = 0.25 * ab * state.qbreak[j] * hm * hm / wt_j

    # sismax is a scalar on state (line 3150)
    # (The full FORTRAN has a commented-out transmission-over-breakwater branch
    #  that is not used in the standard model.)
    return state
end

"""
    friction_coefficients(ctheta, usigt, stheta, vsigt, iangle) -> (gbx, gf)

Port of FORTRAN SUBROUTINE GBXAGF (line 2794-2823).

Pure function (does not mutate state) — the FORTRAN version writes into the
GBX/GF COMMON arrays, but the Julia port computes and returns the scalars
so the caller can store them wherever appropriate.

For `iangle = 0` (normal incidence) the routine uses the closed-form
expression involving `erfc(usigt/√2)` (line 2814-2820). For `iangle = 1`
(oblique) it uses the approximate formulas (2804-2810).
"""
function friction_coefficients(ctheta::Float64, usigt::Float64,
                               stheta::Float64, vsigt::Float64, iangle::Int)
    if iangle == 1
        # Oblique approximate form (2804-2810)
        rm  = -usigt * ctheta - vsigt * stheta
        afm = abs(vsigt * ctheta - usigt * stheta)
        dum = usigt * usigt + vsigt * vsigt
        gbx = SQRG1_PI * (usigt - rm * ctheta) + usigt * afm
        gf  = SQRG2_PI + (1.0 + dum) * afm + SQRG1_PI * (dum + 2.0 * rm * rm)
        return (gbx, gf)
    else
        # Normal incidence analytical form (2814-2820)
        # Note: SQRG1 in FORTRAN /CONSTA/ is √(2/π) (set in PARAM line 2593),
        # NOT √g as the symbol name might suggest. We use `SQRG1_PI` and
        # `SQRG2_PI` below to avoid clashing with `SQRG1 = √g` in config.jl.
        c1 = 1.0 - erfcc(usigt / SQR2)                     # = erf(usigt/√2)
        c2 = SQRG1_PI * exp(-usigt * usigt / 2.0)
        c3 = 1.0 + usigt * usigt
        gbx = c3 * c1 + c2 * usigt
        gf  = usigt * (c3 + 2.0) * c1 + (c3 + 1.0) * c2
        return (gbx, gf)
    end
end

# Gaussian-friction constants. FORTRAN PARAM sets SQRG1 = √(2/π), SQRG2 = 2√(2/π).
# We use distinct symbols from the physics-constants `SQRG1 = √g` in config.jl.
const SQRG1_PI = sqrt(2.0 / π)
const SQRG2_PI = 2.0 * SQRG1_PI

"""
    longshore_vstgby(ctheta, usigt, stheta, gby) -> vsigt

Port of FORTRAN SUBROUTINE VSTGBY (line 2830-2855).

Pure function. Computes `vsigt = VMEAN/SIGT` from the longshore shear stress
factor `gby`, given the wave angle and cross-shore `usigt`. The FORTRAN
neglects `usigt*stheta`.

For `gby == 0` returns 0 directly (the common case when `iangle == 0` and
hence no longshore current is driven).
"""
function longshore_vstgby(ctheta::Float64, usigt::Float64, stheta::Float64, gby::Float64)
    gby == 0.0 && return 0.0
    B = SQRG1_PI * (1.0 + stheta * stheta)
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

Analytical inverse of `longshore_vstgby`. Given a desired normalized longshore
velocity `vsigt = vmean/sigt` at a node, returns the longshore shear-stress
coefficient `gby` that the forward solver would need to produce that velocity.

Derivation: from `longshore_vstgby`, with B = √(2/π)·(1+sin²θ),

  gby > 0, vsigt > 0:
    vsigt = 0.5·(√(B² + 4·c_θ·gby) − B)/c_θ
    ⇒ gby = c_θ·vsigt² + B·vsigt

  gby < 0, vsigt < 0:
    vsigt = 0.5·(B − √(B² − 4·c_θ·gby))/c_θ
    ⇒ gby = −c_θ·vsigt² + B·vsigt

Combined:  gby = c_θ·vsigt·|vsigt| + B·vsigt  =  vsigt · (c_θ·|vsigt| + B)

This is exact (no iteration). Used by ICURRENT=1 to back-solve the alongshore
water-surface gradient DETADY required to produce a user-prescribed
alongshore current at the offshore boundary.
"""
function gby_from_vsigt(ctheta::Float64, stheta::Float64, vsigt::Float64)
    vsigt == 0.0 && return 0.0
    B = SQRG1_PI * (1.0 + stheta * stheta)
    return vsigt * (ctheta * abs(vsigt) + B)
end

#==============================================================================
Wave nonlinearity — Ruessink et al. (2012) parameterization

Ruessink, B.G., G. Ramaekers, and L.C. van Rijn (2012), "On the parameteri-
zation of the free-stream non-linear wave orbital motion in nearshore
morphodynamic models", Coastal Engineering, 65, 56-63.

The parameterization estimates the velocity skewness (Sk) and asymmetry (As)
of shoaling nonlinear waves from the Ursell number alone. Widely used in
XBeach, Delft3D, and other process-based coastal models.
==============================================================================#

"""
    ursell_number(hrms, wn, h) -> Float64

Ursell number Ur = (3/8) · Hs · k / (k·h)³  with Hs = √2·Hrms (Hm0).
Ur → 0 in deep water (linear waves); Ur → O(100) in the surf zone
(highly nonlinear, skewed/asymmetric waves).
"""
@inline function ursell_number(hrms::Float64, wn::Float64, h::Float64)
    h <= 0.0 && return 0.0
    kh = wn * h
    kh <= 0.0 && return 0.0
    hs = sqrt(2.0) * hrms   # Hm0 ≈ √2 Hrms
    return 0.375 * hs * wn / kh^3
end

"""
    ruessink_skewness_asymmetry(ursell) -> (Sk, As)

Compute velocity skewness `Sk` (crest amplification) and asymmetry `As`
(sawtooth shape) from the Ursell number via the Ruessink 2012 Boltzmann
sigmoid. Returns `(0.0, 0.0)` for `ursell <= 0`.

Parameters (Ruessink et al. 2012, Table 2):
  p1=0.0, p2=0.857, p3=-0.471, p4=0.297, p5=0.815, p6=0.672

Sk is positive for shoaling waves (crest > trough); As is negative (front-
leaning sawtooth) before breaking. Both approach ~0.6 in the surf zone.
"""
@inline function ruessink_skewness_asymmetry(ursell::Float64)
    ursell <= 0.0 && return (0.0, 0.0)
    p1, p2, p3, p4, p5, p6 = 0.0, 0.857, -0.471, 0.297, 0.815, 0.672
    # Amplitude envelope B(Ur) — approaches p2 ≈ 0.86 for large Ur
    log_ur = log(ursell)
    B = p1 + (p2 - p1) / (1.0 + exp((p3 - log_ur) / p4))
    # Phase ψ(Ur) — rotates from π/2 (pure asymmetry) to 0 (pure skewness)
    psi = -π / 2.0 * (1.0 - tanh(p5 / ursell^p6))
    Sk = B * cos(psi)
    As = B * sin(psi)
    return (Sk, As)
end

"""
    stokes2_skewness(wn, h) -> Sk

Zero-calibration 2nd-order Stokes skewness for a regular wave of
wavenumber `wn` in depth `h`.  Derived from the 2nd-order velocity
amplitude ratio u₂/u₁ = 3/(4·sinh³(kh)) (Dean & Dalrymple 1991, Eq. 4.23
for infinite depth; full form below).

For a 2nd-order Stokes wave u(t) = u₁cos(ωt) + u₂cos(2ωt), the normalised
velocity skewness Sk = <u³> / σ_u³ has the closed-form expression

    Sk = 3 · (u₂/u₁) / (1 + (u₂/u₁)²)^(3/2)

which saturates at ≈0.7 as kh → 0 and → 0 as kh → ∞. No fitted coefficients.

2nd-order Stokes produces symmetric crest-trough skewness but no sawtooth
asymmetry (that requires 3rd-order + boundary-layer streaming); so this
function returns `As = 0`.

Validity: kh ≳ 0.3 (otherwise the 2nd-order expansion breaks down and
Ursell becomes large). For highly nonlinear waves in very shallow water,
Ruessink is a better option.

Returns `(Sk, As) = (0, 0)` for unphysical inputs.
"""
@inline function stokes2_skewness(wn::Float64, h::Float64, hrms::Float64=0.0)
    (wn <= 0.0 || h <= 0.0) && return (0.0, 0.0)
    kh = wn * h
    sinh_kh = sinh(kh)
    sinh_kh < 1e-6 && return (0.0, 0.0)

    # Bed velocity amplitude ratio u₂/u₁ for 2nd-order Stokes
    # (Dean & Dalrymple 1991, eq. 4.43; see also Isobe & Horikawa 1982).
    # u₁ = a·ω / sinh(kh)
    # u₂ = (3/4) · a² · ω · k / sinh⁴(kh)
    # Ratio: u₂/u₁ = (3/4) · a · k / sinh³(kh) = (3/8) · H · k / sinh³(kh)
    # Use Hrms if provided (phase-averaged), else assume a=H/2 with H=Hm0≈√2·Hrms
    # which gives the "representative" wave amplitude in a random sea.
    a = hrms > 0.0 ? sqrt(2.0) * hrms / 2.0 : 0.0
    a > 0.0 || return (0.0, 0.0)
    r = 0.75 * a * wn / sinh_kh^3

    # Cap in deep water: as kh → ∞ the ratio → 0 naturally; in very shallow
    # water the expansion breaks down (Stokes invalid for Ur >> 1).
    r = min(r, 0.5)

    # Skewness of u(t) = u₁cos(ωt) + u₂cos(2ωt):
    #   <u²>  = (u₁² + u₂²)/2
    #   <u³>  = (3/4) u₁² u₂
    #   Sk    = <u³> / <u²>^(3/2)
    #         = (3/4) u₂ / ((1 + r²)/2)^(3/2) · (u₁² scales out after norm)
    #         = (3/4) r / ((1 + r²)/2)^(3/2)
    # Let u₁ = 1; then u₂ = r.
    mean_u2 = 0.5 * (1.0 + r * r)
    mean_u3 = 0.75 * r
    Sk = mean_u3 / mean_u2^1.5
    return (Sk, 0.0)
end

# ---------------------------------------------------------------------------
# Spatially-varying friction (IFRICTION_SPATIAL=1)
#
# Updates state.fb2[j, l] based on the local Shields-parameter regime:
#
#   θ = f_min · ustd² / [g · (s−1) · d50]   ← computed from grain-roughness
#                                               friction (f_min) to avoid the
#                                               circular dependency on fb2.
#
# Three regimes:
#   θ < θ_cr           → grain roughness only  (fb2 = f_min)
#   θ_cr ≤ θ < θ_sheet → ripple regime         (fb2 = f_min·(θ/θ_cr)^exp)
#   θ ≥ θ_sheet        → sheet flow            (fb2 = f_sheet, capped)
#
# Called from the driver predictor step (before the corrector loop) so that
# the updated friction is used consistently in both tbxsta and dfsta.
# ---------------------------------------------------------------------------
@inline function _update_fb2_spatial!(state::CshoreState, config::CshoreConfig,
                                      j::Int, l::Int, ustd_j::Float64)
    ustd_j <= 1e-10 && return
    sed      = config.sediment
    f_min    = config.f_min
    gsgm1_d  = GRAV * (sed.sg - 1.0) * sed.d50   # g·(s−1)·d50
    theta    = f_min * ustd_j^2 / gsgm1_d          # grain-roughness Shields
    theta_cr = sed.shield
    state.fb2[j, l] = if theta >= config.theta_sheet
        config.f_sheet
    elseif theta >= theta_cr
        f_min * (theta / theta_cr)^config.f_ripple_exp
    else
        f_min
    end
end
