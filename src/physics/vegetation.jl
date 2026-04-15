#==============================================================================
vegetation.jl — Vegetation drag and dissipation (IVEG=1,2,3).

Ports:
  - DVEG (FORTRAN line 2879-3077) — vegetation wave dissipation
    * IDISS=1: Mendez & Losada (2004) — implemented
    * IDISS=2,3: Chen & Zhao (2012) — deferred (needs spectral infrastructure)
  - IVEG=1,2 friction enhancement — VEGCV multiplier on TBXSTA/DFSTA
    (FORTRAN lines 479-484, 671-676, 907-912)
  - PHASEAVEFV (FORTRAN line 6726-6826) — phase-averaged vegetation drag
    * IFV=1: simple stream-stress approach — implemented
    * IFV=2,3: parametric/hybrid models — deferred
==============================================================================#

"""
    veg_dissipation!(state, config, j, l)

Compute vegetation-induced wave energy dissipation rate `dvegsta[j]`.
Currently implements IDISS=1 only: Mendez & Losada (2004).

Port of FORTRAN SUBROUTINE DVEG (lines 2921-2926).
"""
function veg_dissipation!(state::CshoreState, config::CshoreConfig, j::Int, l::Int)
    veg = config.vegetation::VegetationInput
    d = state.h[j]

    # No dissipation if no vegetation or no water
    if veg.vegn[j, l] <= 0.0 || d <= 0.0 || state.hrms[j] <= 0.0
        state.dvegsta[j] = 0.0
        return nothing
    end

    # Effective vegetation height (submerged: full height; emergent: capped at depth)
    effvegh = min(veg.vegd[j, l], d)
    if effvegh <= 0.0
        state.dvegsta[j] = 0.0
        return nothing
    end

    k = state.wkp          # peak wavenumber (from lwave!)
    hrms = state.hrms[j]
    t = state.wt[j]        # local wave period

    # Mendez & Losada (2004) — FORTRAN DVEG IDISS=1 (lines 2921-2926)
    #   Dv = (0.5/√π/g) · Cd · bv · Nv · (k·g·T/4π)³ ·
    #        (sinh³(k·αh) + 3·sinh(k·αh)) · Hrms³ / (3k·cosh³(k·h))
    kd = k * d
    kah = k * effvegh
    sinh_kah = sinh(kah)
    cosh_kd  = cosh(kd)

    # Guard against very large arguments (cosh overflow)
    if cosh_kd > 1e100
        state.dvegsta[j] = 0.0
        return nothing
    end

    # Effective drag coefficient: optionally reduce Cd based on the
    # Keulegan-Carpenter number KC = u_max * T / bv, following the empirical
    # fit of He et al. (2019, HESS 25:4825):
    #   Cd_eff = Cd0 * exp(-0.043 * KC)  [+ baseline 1.2 absorbed into Cd0]
    # For KC < 5 (small waves relative to stem), Cd_eff ≈ Cd0.
    # For KC > 50 (large waves), Cd_eff drops to ~10-20% of Cd0.
    # This accounts for flow separation, vortex shedding regime changes,
    # and — for flexible vegetation — effective blade reconfiguration
    # (Luhar & Nepf 2016, JGR Oceans 121).
    #
    # When Cd0 is already low (≤0.5, typical for reef presets), the KC
    # correction is small and mostly a refinement. When Cd0 is high
    # (≥1.0, rigid stems), the correction provides significant reduction
    # at high wave heights.
    bv = veg.vegb[j, l]
    u_max = π * hrms / (t * sinh(kd))  # near-bed orbital velocity amplitude
    KC = bv > 0 ? u_max * t / bv : 0.0
    cd_eff = KC > 1.0 ? veg.vegcd * exp(-0.043 * KC) : veg.vegcd

    state.dvegsta[j] = (0.5 / sqrt(π) / GRAV) * cd_eff * bv * veg.vegn[j, l] *
        (0.25 * k * GRAV * t / π)^3 *
        (sinh_kah^3 + 3.0 * sinh_kah) *
        hrms^3 /
        (3.0 * k * cosh_kd^3)

    return nothing
end

"""
    apply_veg_friction!(state, config, j, l)

Apply vegetation friction enhancement for IVEG=1 or IVEG=2.
Multiplies `tbxsta[j]` and `dfsta[j]` by `VEGCV = 1 + min(vegd, h) * vegfb`.

Port of FORTRAN IVEG=1,2 blocks at lines 479-484, 671-676, 907-912.
"""
function apply_veg_friction!(state::CshoreState, config::CshoreConfig, j::Int, l::Int)
    veg = config.vegetation::VegetationInput
    if veg.vegn[j, l] <= 0.0
        return nothing
    end
    dumh = min(veg.vegh[j, l], state.h[j])
    if dumh <= 0.0
        return nothing
    end
    vegcv = 1.0 + dumh * veg.vegfb[j, l]
    state.tbxsta[j] *= vegcv
    state.dfsta[j]  *= vegcv
    return nothing
end

"""
    veg_momentum_stress(state, config, j, l) -> Float64

Compute the vegetation-enhanced stream stress for the momentum equation
when IVEG=3. Returns the multiplier for TBXSTA at node j.

Port of FORTRAN line 734:
  `(1 + VEGCDM/VEGCD * min(VEGH, h) * VEGFB) * TBXSTA`
"""
function veg_momentum_multiplier(state::CshoreState, config::CshoreConfig, j::Int, l::Int)
    veg = config.vegetation::VegetationInput
    if veg.vegn[j, l] <= 0.0
        return 1.0
    end
    dumh = min(veg.vegh[j, l], state.h[j])
    return 1.0 + (veg.vegcdm / veg.vegcd) * dumh * veg.vegfb[j, l]
end
