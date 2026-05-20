# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
sediment/cohesive.jl — Minimal-viable cohesive (mud) sediment transport.

Adds a single suspended cohesive fraction tracked separately from the
existing sand multifraction stack. Uses the classical Partheniades-Krone
formulation for erosion and deposition:

    Erosion   (τ_b > τ_ce):  E = M · (τ_b / τ_ce - 1)            [kg/m²/s]
    Deposition (τ_b < τ_cd): D = w_s · C · (1 - τ_b / τ_cd)      [kg/m²/s]

with critical shear stresses τ_ce (erosion) and τ_cd (deposition), an
erosion-rate constant M (kg/m²/s), settling velocity w_s (m/s), and
suspended concentration C (kg/m³).

## Out of scope (v1)
- Flocculation dynamics (constant w_s, no time-varying floc size)
- Hindered settling at high concentrations (Richardson-Zaki)
- Bed consolidation / time-varying τ_ce
- Multiple cohesive fractions (just one "mud")
- Feedback into zb (cohesive mass tracked separately; sand stack drives
  bathymetry as before)
- Advection of suspended concentration (treated as locally-equilibrating
  per node — no cross-shore C transport)

These extensions are research-grade and intentionally deferred. The
present module is suitable for screening-level estimates of mud
deposition / resuspension in sheltered cross-shore settings; it should
not be used for production estuarine modeling without further work.
==============================================================================#

# CohesiveSedimentConfig struct lives in config.jl (matching the pattern of
# IgConfig, GroundwaterConfig, DiffusionConfig). All kernels live here.

"""
    initial_cohesive_bed_mass(cohesive::CohesiveSedimentConfig, nn::Int) -> Vector{Float64}

Build the per-node initial cohesive bed-mass vector (uniform fill).
Callers that need spatial variation should overwrite the returned vector
in place before stepping.
"""
initial_cohesive_bed_mass(cohesive::CohesiveSedimentConfig, nn::Int) =
    fill(cohesive.initial_bed_mass, nn)

"""
    cohesive_step!(state, config, l, dt) -> nothing

Advance the cohesive bed mass and suspended concentration on line `l` by
`dt` seconds using a one-step explicit Partheniades-Krone update.

# Bed shear stress
Reads CSHORE's `state.tbxsta` (normalized cross-shore bed shear, length
units) and converts to Pa via `τ_b = ρ_w · g · |tbxsta|`. The absolute
value is used so the magnitude of the wave-orbital shear stress drives
both erosion and deposition (Partheniades-Krone is direction-agnostic).

# Mass conservation
Erosion adds mass to the suspended pool and removes it from the bed pool;
deposition does the reverse. Both branches are clamped so neither pool
can go negative. When the bed is exhausted, erosion is capped at the
available bed mass.

No-op when `config.cohesive === nothing`.
"""
function cohesive_step!(state::CshoreState, config::CshoreConfig, l::Int, dt::Float64)
    coh = config.cohesive
    coh === nothing && return nothing
    dt > 0 || return nothing

    rho_w = coh.rho_water
    ws    = coh.settling_velocity
    tau_ce = coh.tau_ce
    tau_cd = coh.tau_cd
    M     = coh.M

    # Convert per-node depth-averaged concentration into a depth-times-C
    # so we can rewrite the explicit Euler step in mass-per-area units.
    jmax_l = state.jmax[l]
    @inbounds for j in 1:jmax_l
        # Skip dry nodes — no water column to support suspension.
        h_j = state.h[j]
        h_j > 1e-6 || continue

        # Bed shear in Pa from CSHORE's normalized tbxsta.
        tau_b = abs(state.tbxsta[j]) * rho_w * GRAV

        # Current pools (kg/m² and kg/m³ respectively).
        bed_j  = state.cohesive_bed_mass[j]
        conc_j = state.cohesive_concentration[j]

        # Erosion flux E (kg/m²/s), only when τ_b exceeds the erosion threshold.
        E = tau_b > tau_ce ? M * (tau_b / tau_ce - 1.0) : 0.0
        # Cap by available bed mass over this step (mass-conservative).
        E_max = bed_j / dt
        E = min(E, E_max)

        # Deposition flux D (kg/m²/s), only when τ_b is below the deposition
        # threshold AND there is something suspended to fall out.
        D = (tau_b < tau_cd && conc_j > 0.0) ?
            ws * conc_j * (1.0 - tau_b / tau_cd) : 0.0
        # Cap by available suspended mass over this step (= conc·h).
        D_max = (conc_j * h_j) / dt
        D = min(D, D_max)

        # Update pools. ΔC over the column is (E - D)·dt / h.
        dC = (E - D) * dt / h_j
        new_conc = max(conc_j + dC, 0.0)
        new_bed  = max(bed_j + (D - E) * dt, 0.0)

        state.cohesive_concentration[j] = new_conc
        state.cohesive_bed_mass[j]      = new_bed
    end
    return nothing
end
