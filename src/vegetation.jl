# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    veg_dissipation!(state, config, j, l, whrms = state.hrms[j], d = state.h[j])

Vegetation wave dissipation `dvegsta[j]` (cshore.f DVEG, IVEG=3) at wave height `whrms` and depth
`d`. `Hydrodynamics.dissipation` (IDISS): 1 Mendez & Losada (2004); 2 Chen & Zhao (2012), JONSWAP
spectrum; 3 Chen & Zhao (2012), measured spectrum.
"""
function veg_dissipation!(state::CshoreState, config::CshoreConfig, j::Int, l::Int,
                          whrms::Float64 = state.hrms[j], d::Float64 = state.h[j])
    veg = veg_drag(config.user)::VegetationInput
    fnum = config.user.solver.fortran_numerics
    vn, vb, vd = _dveg_props(state, veg, j, l, fnum)
    idiss = config.user.hydro.dissipation
    if !fnum && (vn <= 0.0 || d <= 0.0 || whrms <= 0.0)
        state.dvegsta[j] = 0.0
        return nothing
    end
    effvegh = min(vd, d)
    if !fnum && effvegh <= 0.0
        state.dvegsta[j] = 0.0
        return nothing
    end
    k = state.wkp
    t = state.wt[j]
    PI = pif()
    if idiss == 1 || idiss == 0
        kd = k * d
        kah = k * effvegh
        sinh_kah = sinh(kah)
        cosh_kd  = cosh(kd)
        if !fnum && cosh_kd > 1e100
            state.dvegsta[j] = 0.0
            return nothing
        end
        state.dvegsta[j] = (0.5 / sqrt(PI) / GRAV) * veg.vegcd * vb * vn *
            (0.25 * k * GRAV * t / PI)^3 *
            (sinh_kah^3.0 + 3.0 * sinh_kah) *
            whrms^3 /
            (3.0 * k * cosh_kd^3.0)
    elseif idiss == 2
        state.dvegsta[j] = _dveg_jonswap(state, veg, vn, vb, effvegh, whrms, d, t, fnum)
    else
        state.dvegsta[j] = _dveg_measured(veg, vn, vb, effvegh, d)
    end
    return nothing
end

@inline function _dveg_props(state::CshoreState, veg::VegetationInput, j::Int, l::Int, fnum::Bool)
    if fnum && size(veg.rowidx_vegn, 1) > 0
        n = size(veg.rowidx_vegn, 1)
        return j <= n ? (veg.rowidx_vegn[j, l], veg.rowidx_vegb[j, l], veg.rowidx_vegd[j, l]) : (0.0, 0.0, 0.0)
    end
    vh = (!fnum && size(state.vegh, 1) > 0) ? state.vegh[j, l] : veg.vegd[j, l]
    return veg.vegn[j, l], veg.vegb[j, l], vh
end

@inline function _veg_gate(state::CshoreState, config::CshoreConfig, j::Int, l::Int)
    veg = veg_drag(config.user)::VegetationInput
    return _dveg_props(state, veg, j, l, config.user.solver.fortran_numerics)[1] > 0.0
end

const _NNZ_VEG = 50

function _dveg_jonswap(state::CshoreState, veg::VegetationInput, vn, vb, effvegh, whrms, d, wt_j, fnum::Bool)
    PI = pif(); TWOPI = 2.0 * PI
    sp(x) = fnum ? Float64(Float32(x)) : x
    gam = sp(3.3); sa = sp(0.07); sb = sp(0.09); tol = sp(1.0e-7)
    it = clamp(state.itime, 1, length(state.veg_fmin))
    fmin = state.veg_fmin[it]; fmax = state.veg_fmax[it]
    nfreq = _nint(state.veg_fnum[it])
    nfreq >= 1 || return 0.0
    freqpeak = TWOPI / wt_j
    dfreq = (fmax - fmin) / nfreq
    freq = Vector{Float64}(undef, nfreq); wnum = similar(freq); ejon = similar(freq)
    @inbounds for ic in 1:nfreq
        f = fmin + 0.5 * dfreq + (ic - 1) * dfreq
        freq[ic] = f
        perwave = 2.0 * PI / f
        celerity = sqrt(GRAV * d)
        wavenum = TWOPI / (celerity * perwave)
        fk = GRAV * wavenum * tanh(wavenum * d) - f^2.0
        while abs(fk) > tol
            fkdif = GRAV * wavenum * d * (1.0 - tanh(wavenum * d)^2.0) + GRAV * tanh(wavenum * d)
            wavenum -= fk / fkdif
            fk = GRAV * wavenum * tanh(wavenum * d) - f^2.0
        end
        wnum[ic] = wavenum
        s = f < freqpeak ? sa : sb
        ejon[ic] = GRAV^2.0 / f^5.0 * exp(-1.25 * (freqpeak / f)^4.0) *
                   gam^exp(-0.5 * (f / freqpeak - 1.0)^2.0 / s^2.0)
    end
    hm0 = sqrt(2.0) * whrms
    sumint = 0.0
    @inbounds for ic in 1:nfreq; sumint += ejon[ic] * dfreq; end
    ajon = hm0^2.0 / 16.0 / sumint
    @inbounds for ic in 1:nfreq; ejon[ic] *= ajon; end
    return _chen_zhao(vn, vb, veg.vegcd, effvegh, d, freq, ejon, wnum, dfreq, false)
end

function _dveg_measured(veg::VegetationInput, vn, vb, effvegh, d)
    n = length(veg.spec_omega)
    n >= 2 || return 0.0
    dfreq = veg.spec_omega[2] - veg.spec_omega[1]
    return _chen_zhao(vn, vb, veg.vegcd, effvegh, d, veg.spec_omega, veg.spec_se, veg.spec_k, dfreq, true)
end

function _chen_zhao(vn, vb, vegcd, effvegh, d, freq, spec, wnum, dfreq, trapezoid::Bool)
    nf = length(freq)
    dzcz = effvegh / (_NNZ_VEG * 1.0)
    zcz = Vector{Float64}(undef, _NNZ_VEG); urms = similar(zcz)
    @inbounds for iz in 1:_NNZ_VEG
        zcz[iz] = -d + 0.5 * dzcz + (iz - 1) * dzcz
        sumint = 0.0
        for ic in 1:nf
            e = freq[ic]^2.0 * cosh(wnum[ic] * (d + zcz[iz]))^2.0 * spec[ic] / sinh(wnum[ic] * d)^2.0
            sumint += (trapezoid && (ic == 1 || ic == nf)) ? e * dfreq * 0.5 : e * dfreq
        end
        urms[iz] = sqrt(2.0 * sumint)
    end
    total = 0.0
    @inbounds for ic in 1:nf
        sumint = 0.0
        for iz in 1:_NNZ_VEG
            sumint += urms[iz] * cosh(wnum[ic] * (d + zcz[iz]))^2.0 * dzcz
        end
        total += (0.5 * vegcd * vb * vn / GRAV) * (freq[ic] / sinh(wnum[ic] * d))^2.0 * sumint * spec[ic] * dfreq
    end
    return total
end

"""
    phase_averaged_drag(state, config, j, l, whrms, d) -> Float64

cshore.f PHASEAVEFV: phase-averaged, depth-integrated vegetation drag of the IVEG=3 momentum
balance. `Hydrodynamics.fv` (IFV): 0 none, 1 dissipation-based, 2 parametric (Zhu & Chen 2018),
3 hybrid (emergent stands add the Dean & Bender (2006) term, with cshore.f's WKP in FORTRAN mode).
"""
function phase_averaged_drag(state::CshoreState, config::CshoreConfig, j::Int, l::Int,
                             whrms::Float64, d::Float64)
    veg = veg_drag(config.user)::VegetationInput
    fnum = config.user.solver.fortran_numerics
    ifv = veg_fv(config.user)
    ifv == 1 && return state.fsx * (state.dfsta[j] + state.dvegsta[j]) / (state.wn[j] * state.cp[j])
    ifv in (2, 3) || return 0.0
    vn, vb, vd = _dveg_props(state, veg, j, l, fnum)
    vn > 0.0 || return 0.0
    PI = pif()
    emergent = ifv == 3 && !(vd < d)
    tmean = state.wt[j]
    wkmean = _veg_dispersion(d, tmean, fnum)
    omegamean = 2.0 * PI / tmean
    wvlenmean = 2.0 * PI / wkmean
    ursell = whrms * sqrt(2.0) * wvlenmean^2.0 / d^3.0
    hs2h = whrms * sqrt(2.0) / d
    hv2h = emergent ? 0.55 : vd / d
    hv2htom = _findhv2htomeme(min(ursell, 1000.0), hs2h, hv2h, fnum)
    f = 0.5 * veg.vegcd * vb * vn * omegamean^2.0 * whrms^3.0 *
        cosh(wkmean * d * min(hv2h, 1.0))^2.0 / sinh(wkmean * d)^2.0 *
        hv2htom / sqrt(PI) / 8.0 / GRAV
    if emergent
        wkp = fnum ? state.wkp : state.wkp_arr[j]
        f += veg.vegcd * vb * vn * (3.0 * sqrt(PI) / 4.0) * whrms^3.0 *
             wkp / 12.0 / PI / tanh(wkp * d)
    end
    return f
end

"""
    veg_stream_stress(state, config, j, jp1, l, hrmite, hite) -> Float64

Default mode: streaming stress of the IVEG=3 momentum balance between nodes j and j+1 (`hrmite`,
`hite`: the iterates at j+1): bed-friction streaming plus the vegetation part selected by `fv`.
"""
function veg_stream_stress(state::CshoreState, config::CshoreConfig, j::Int, jp1::Int, l::Int,
                           hrmite::Float64, hite::Float64)
    den = state.wn[jp1] * state.cp[jp1] + state.wn[j] * state.cp[j]
    s = state.fsx * (state.dfsta[jp1] + state.dfsta[j]) / den
    ifv = veg_fv(config.user)
    if ifv == 1
        s += state.fsx * (state.dvegsta[jp1] + state.dvegsta[j]) / den
    elseif ifv in (2, 3)
        s += 0.5 * (phase_averaged_drag(state, config, j, l, state.hrms[j], state.h[j]) +
                    phase_averaged_drag(state, config, jp1, l, hrmite, hite))
    end
    return s
end

"""
    veg_stream_stress_node(state, config, j, l) -> Float64

Default mode: vegetation part of the streaming stress at node j, for the predictor.
"""
function veg_stream_stress_node(state::CshoreState, config::CshoreConfig, j::Int, l::Int)
    ifv = veg_fv(config.user)
    ifv == 1 && return state.fsx * state.dvegsta[j] / (state.wn[j] * state.cp[j])
    ifv in (2, 3) && return phase_averaged_drag(state, config, j, l, state.hrms[j], state.h[j])
    return 0.0
end

function _veg_dispersion(depth::Float64, period::Float64, fnum::Bool)
    PI = fnum ? 3.1415926 : Float64(π)
    tol = fnum ? Float64(1.0f-7) : 1.0e-7
    segma = 2.0 * PI / period
    k = 0.1
    fk = GRAV * k * tanh(k * depth) - segma^2.0
    while abs(fk) > tol
        fkdif = GRAV * k * depth * (1.0 - tanh(k * depth)^2.0) + GRAV * tanh(k * depth)
        k -= fk / fkdif
        fk = GRAV * k * tanh(k * depth) - segma^2.0
    end
    return k
end

const _ZC_BANDS = (
    (1.0,    (-1.2604e-3, 7.0547e-3, 1.9004e-3, 0.0, 0.0, 0.0), 0.0, 1.0),
    (11.0,   (2.7124e-3, 6.1698e-4, 4.2423e-3, 7.6494e-4, 6.3251e-5, -1.9486e-6), 0.0, 1.0),
    (50.0,   (3.1646e-1, 7.30e-2, -1.9153e-2, 3.7518e-3, 7.7545e-4, -5.8145e-4), 30.75, 11.33),
    (90.0,   (4.4339e-1, 1.4262e-2, -4.1255e-3, 1.5321e-3, 2.791e-5, -2.1287e-4), 70.25, 11.619),
    (112.0,  (4.6412e-1, 6.4872e-4, -2.469e-4, 3.6116e-4, -5.6746e-5, -4.683e-5), 101.25, 6.4226),
    (140.0,  (4.6412e-1, -1.2267e-3, -2.2371e-4, 1.5531e-4, -1.0501e-5, -2.6202e-5), 126.25, 8.1548),
    (200.0,  (4.5158e-1, -6.6412e-3, -1.1636e-4, 3.9872e-4, -6.0734e-5, -1.0259e-4), 170.25, 17.393),
    (400.0,  (3.9904e-1, -2.1609e-2, 1.5767e-3, -3.8946e-4, -1.4773e-4, 1.3648e-4), 300.25, 57.807),
    (600.0,  (3.3751e-1, -1.4282e-2, 9.9248e-4, -2.4393e-4, -5.5042e-5, 5.732e-5), 500.25, 57.807),
    (843.0,  (2.9175e-1, -1.2498e-2, 6.4769e-4, 3.8943e-4, 2.0522e-5, -8.9579e-5), 721.75, 70.22),
    (1000.0, (2.6299e-1, -6.1774e-3, 3.8208e-4, 3.6931e-4, -1.5269e-5, -6.543e-5), 921.75, 45.394),
)

"""
    _findhv2htomeme(ursell, h2h, hv2h, fnum) -> Float64

cshore.f FINDHV2HTOMEME (Zhu & Chen 2018): ratio of the phase-averaged drag to its linear-theory
value. FORTRAN mode reproduces cshore.f's implicit typing (single-precision fit, INTEGER MU).
"""
function _findhv2htomeme(ursell::Float64, h2h::Float64, hv2h::Float64, fnum::Bool)
    T = fnum ? Float32 : Float64
    hvm = T(min(hv2h, 0.90))
    hv = Float64(hvm)
    f1 = T(3.58963 - 2.5823 / (1.0 + (ursell / 25.63303)^73.8627)^(8.7748 * 0.0001))
    f2 = if hv <= 0.8
        T(0.19242 * hv^3.0 + 0.07618 * hv^2.0 + 1.0054 * hv + 0.64848)
    else
        p02 = fnum ? Float64(0.2f0) : 0.2
        T((29.8 * hv^3.0 - 77.289 * hv^2.0 + 68.249 * hv - 18.793) *
          min(1.0, 1.0 + (1.0 / (2.0 - cosh(hv - 0.7)^2.8) - 1.0) *
                   ((exp(h2h - p02) - 1.0) / (exp(0.4) - 1.0))))
    end
    A = (T(0), T(0), T(0), T(0), T(0), T(0)); mu = 0.0; gam = 1.0
    for (ub, coef, m, g) in _ZC_BANDS
        if ursell <= ub
            A = map(T, coef)
            mu = fnum ? Float64(trunc(Int, m)) : m
            gam = Float64(T(g))
            break
        end
    end
    u = T((ursell - mu) / gam)
    ud = Float64(u)
    f3 = if fnum
        T(((((Float64(A[1] + A[2] * u) + Float64(A[3]) * ud^2.0) + Float64(A[4]) * ud^3.0) +
            Float64(A[5]) * ud^4.0) + Float64(A[6]) * ud^5.0))
    else
        A[1] + A[2] * u + A[3] * u^2 + A[4] * u^3 + A[5] * u^4 + A[6] * u^5
    end
    return (Float64(f1) / sinh(h2h) - 1.0) * Float64(f3) / (Float64(f2 / sinh(hvm)) - 1.0)
end

@inline _veg_ad(veg::VegetationInput, j::Int, l::Int) = veg.vegcd * veg.vegn[j, l] * veg.vegb[j, l]

@inline function _veg_hstar(state::CshoreState, veg::VegetationInput, j::Int, l::Int, hdep::Float64)
    vh = size(state.vegh, 1) > 0 ? state.vegh[j, l] : veg.vegh[j, l]
    return min(vh, hdep)
end

"""
    stems_act(state, config, j, l, hdep) -> Bool

Whether stems at node j add drag in default mode (also where FB2 = 0); always `false` in FORTRAN mode.
"""
@inline function stems_act(state::CshoreState, config::CshoreConfig, j::Int, l::Int, hdep::Float64)
    config.user.solver.fortran_numerics && return false
    veg_mode(config.user) >= 1 || return false
    veg = veg_drag(config.user)::VegetationInput
    (size(veg.vegn, 1) >= j && veg.vegn[j, l] > 0.0) || return false
    return _veg_ad(veg, j, l) > 0.0 && _veg_hstar(state, veg, j, l, hdep) > 0.0
end

"""
    apply_veg_friction!(state, config, j, l, hdep = state.h[j], sigt = NaN)

Stem drag for IVEG=1,2 at node j; call after `tbxsta[j]`/`dfsta[j]` hold the bed-friction values.
FORTRAN mode multiplies both by cshore.f's `VEGCV = 1 + min(h_v, h)·VEGFB`; default mode adds
½·a_d·h*·GBX·σ_T²/g and ½·a_d·h*·GF·σ_T³/g (`sigt` = σ_T, default mode only).
"""
function apply_veg_friction!(state::CshoreState, config::CshoreConfig, j::Int, l::Int,
                             hdep::Float64 = state.h[j], sigt::Float64 = NaN)
    veg = veg_drag(config.user)::VegetationInput
    if veg.vegn[j, l] <= 0.0
        return nothing
    end
    dumh = _veg_hstar(state, veg, j, l, hdep)
    if dumh <= 0.0
        return nothing
    end
    if config.user.solver.fortran_numerics
        vegcv = 1.0 + dumh * veg.vegfb[j, l]
        state.tbxsta[j] *= vegcv
        state.dfsta[j]  *= vegcv
    else
        s = 0.5 * _veg_ad(veg, j, l) * dumh
        state.tbxsta[j] += s * state.gbx[j] * sigt^2 / GRAV
        state.dfsta[j]  += s * state.gf[j]  * sigt^3 / GRAV
    end
    return nothing
end

"""
    veg_momentum_multiplier(state, config, j, l, hdep = state.h[j]) -> Float64

cshore.f's IVEG=3 factor on TBXSTA, `1 + VEGCDM/VEGCD·min(VEGH, h)·VEGFB` (FORTRAN mode only).
"""
function veg_momentum_multiplier(state::CshoreState, config::CshoreConfig, j::Int, l::Int,
                                 hdep::Float64 = state.h[j])
    veg = veg_drag(config.user)::VegetationInput
    if veg.vegn[j, l] <= 0.0
        return 1.0
    end
    vh = size(state.vegh, 1) > 0 ? state.vegh[j, l] : veg.vegh[j, l]
    dumh = min(vh, hdep)
    return 1.0 + (veg.vegcdm / veg.vegcd) * dumh * veg.vegfb[j, l]
end

"""
    veg_bed_stress(state, config, j, l, hdep, sigt) -> Float64

IVEG=3 bed-stress term at node j: `veg_momentum_multiplier(…)·TBXSTA` in FORTRAN mode,
TBXSTA + ½·C_dm·N·b·h*·GBX·σ_T²/g in default mode (C_dm = `vegcdm`).
"""
function veg_bed_stress(state::CshoreState, config::CshoreConfig, j::Int, l::Int,
                        hdep::Float64, sigt::Float64)
    config.user.solver.fortran_numerics &&
        return veg_momentum_multiplier(state, config, j, l, hdep) * state.tbxsta[j]
    veg = veg_drag(config.user)::VegetationInput
    tb = state.tbxsta[j]
    veg.vegn[j, l] <= 0.0 && return tb
    dumh = _veg_hstar(state, veg, j, l, hdep)
    dumh <= 0.0 && return tb
    return tb + 0.5 * veg.vegcdm * veg.vegn[j, l] * veg.vegb[j, l] * dumh * state.gbx[j] * sigt^2 / GRAV
end

"""
    veg_longshore_factor(state, config, j, l, hdep) -> Float64

Factor VEGCV on the longshore friction at node j: `1 + h*·VEGFB` in FORTRAN mode,
`1 + ½·a_d·h*/FB2` in default mode (callers guarantee FB2 > 0).
"""
function veg_longshore_factor(state::CshoreState, config::CshoreConfig, j::Int, l::Int, hdep::Float64)
    veg = veg_drag(config.user)::VegetationInput
    dumh = _veg_hstar(state, veg, j, l, hdep)
    config.user.solver.fortran_numerics && return 1.0 + dumh * veg.vegfb[j, l]
    (veg.vegn[j, l] > 0.0 && dumh > 0.0) || return 1.0
    return 1.0 + 0.5 * _veg_ad(veg, j, l) * dumh / state.fb2[j, l]
end

"""
    initialize_vegetation_bounds!(state, config)

Seed the canopy height `state.vegh` and, when uprooting is tracked (`iveg ∈ {1, 3}`, `iprofl == 1`),
the fixed bounds `vegzd` (canopy top), `vegzr` (root base) and the flag `uproot`. FORTRAN mode with
`iveg == 1` sets `uproot` wherever `vegfb > 0` whatever `iprofl`, as cshore.f does.
"""
function initialize_vegetation_bounds!(state::CshoreState, config::CshoreConfig)
    iveg = veg_mode(config.user)
    iprofl = profile_mode(config.user)
    iveg >= 1 || return nothing
    veg_drag(config.user) === nothing && return nothing

    veg = veg_drag(config.user)::VegetationInput
    track = iveg in (1, 3) && iprofl == 1
    flag_all = iveg == 1 && !track && config.user.solver.fortran_numerics
    has_h = size(veg.vegh, 1) > 0
    has_d = size(veg.vegd, 1) > 0
    (has_h || has_d) || return nothing
    nl = config.grid.nl
    @inbounds for l in 1:nl
        jmax_l = state.jmax[l]
        for j in 1:jmax_l
            vegh0 = has_h ? veg.vegh[j, l] : veg.vegd[j, l]
            state.vegh[j, l] = vegh0
            flag_all && (state.uproot[j, l] = veg.vegfb[j, l] > 0.0 ? 1.0 : 0.0)
            track || continue
            vegrh = veg.vegrh[j, l]
            zb0 = state.zb[j, l]
            state.vegzd[j, l] = zb0 + vegh0
            state.vegzr[j, l] = zb0 - vegrh
            fortran_static = config.user.solver.fortran_numerics && veg_mode(config.user) == 3
            state.uproot[j, l] = (veg.vegfb[j, l] > 0.0 && !fortran_static) ? 1.0 : 0.0
        end
    end
    return nothing
end

"""
    check_vegetation_uprooting!(state, config, l)

Recompute `state.vegh` from the bed: burial (`zb > vegzd`) gives 0 and is reversible; erosion below
the root base `vegzr` uproots permanently (`VegetationInput.uproot = false` turns that off).
The test is cshore.f's `VEGZR .GE. ZB` in FORTRAN mode, strict `>` in default mode.
"""
function check_vegetation_uprooting!(state::CshoreState, config::CshoreConfig, l::Int)
    iveg = veg_mode(config.user)
    iprofl = profile_mode(config.user)
    (iveg in (1, 3) && iprofl == 1) || return nothing
    size(state.uproot, 1) == 0 && return nothing
    veg = veg_drag(config.user)
    can_uproot = veg === nothing || veg.uproot
    fnum = config.user.solver.fortran_numerics

    jmax_l = state.jmax[l]
    @inbounds for j in 1:jmax_l
        if state.uproot[j, l] == 1.0
            vh = state.vegzd[j, l] - state.zb[j, l]
            if vh < 0.0; vh = 0.0; end
            state.vegh[j, l] = vh
            reached = fnum ? state.vegzr[j, l] >= state.zb[j, l] : state.vegzr[j, l] > state.zb[j, l]
            if can_uproot && reached
                state.uproot[j, l] = 0.0
                state.vegh[j, l] = 0.0
            end
        end
    end
    return nothing
end
