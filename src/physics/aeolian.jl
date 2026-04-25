#==============================================================================
aeolian.jl — Wind-driven sediment transport (IAEOLIAN=1).

Phase 1: DRT-style Kawamura (1951) transport with Delgado-Fernández (2011)
fetch limitation, extended for multifraction sand and contour-based trapping.

Reference: Dune Response Tool (https://github.com/erdc/dune-response-tool),
specifically the `drt_accretion.m` file. The Julia port:

- Operates per cross-shore line, on the dry beach above SWL + runup_buffer.
- Computes the friction velocity u* from a 10 m wind speed via a log-law
  with z0 = z0_factor · D50 (Nikuradse-style roughness).
- Applies a per-fraction Bagnold/Kawamura threshold u*_t,k from each grain
  diameter d_k (so fine sand mobilises before coarse, giving armouring
  for free without any explicit armouring term).
- Sums per-fraction Kawamura flux  Q_k = Ck · ρ_a/g · (u* - u*_t,k) · (u* + u*_t,k)²
  weighted by surface availability comp_k (active-layer fractions).
- Applies fetch limitation: F = beach_width / |cos θ_w|, multiplied by
  sin(π F / 2 Fc) when F < Fc = a · u_w + b. Cross-shore projection by cos.
- Trapping is delegated to an `AeolianTrappingModel`. `ContourTrap` (DRT-
  parity) deposits 100% above z_contour with optional exponential ramp-up.

Bed change is applied to `state.zb` directly. Losses exiting the domain
landward / seaward are accumulated in `state.ae_loss_landward / _seaward`
for mass-balance bookkeeping.

PHASE 2 hooks (left as TODO comments):
- VegetationDensityTrap with continuous trapping efficiency
- Time-varying surface moisture from wave-action wet/dry cycle
- Sheltering from non-erodible (coarse) fractions
==============================================================================#

"""
    trap_efficiency(model::AeolianTrappingModel, j::Int, state, l::Int) -> η

Return the per-cell aeolian trap efficiency `η ∈ [0, 1]`. Cell `j` retains
fraction `η` of the incoming wind-blown flux; the remainder passes downwind.
"""
function trap_efficiency end

@inline function trap_efficiency(t::ContourTrap, j::Int, state::CshoreState, l::Int)
    isnan(t.z_contour) && return 0.0          # no trap configured → flux passes through
    z = state.zb[j, l]
    if z < t.z_contour
        return 0.0
    end
    if t.decay_length <= 0.0
        return 1.0                             # sharp Heaviside
    end
    return 1.0 - exp(-(z - t.z_contour) / t.decay_length)
end

"""
    _ust_threshold_kawamura(d_k, moisture)

Belly-Johnson moisture-modified Bagnold threshold. Uses the form

    u*_t = 0.1 · √( g · D · (ρ_s/ρ_a) · (1 + C·M) )

with C = 1.87 and dry-sand specific gravity 2.65 (so ρ_s/ρ_a ≈ 2160).
M ∈ [0, 1] is the volumetric surface-moisture content. M = 0 (default)
recovers the canonical dry threshold; higher M steepens the threshold,
suppressing transport on damp sand.
"""
@inline function _ust_threshold_kawamura(d_k::Float64, moisture::Float64)
    rho_s = 2650.0
    rho_a = 1.225
    return 0.1 * sqrt(GRAV * d_k * (rho_s / rho_a) * (1.0 + 1.87 * moisture))
end

"""
    _surface_d50(state, j, k_range, mf)

Surface-fraction-weighted D50 used to set the aerodynamic roughness z0.
With single-grain sand this is just the grain diameter; with multifraction
it reflects the active-layer composition.
"""
@inline function _surface_d50(state::CshoreState, j::Int, mf::MultifractionConfig)
    nf = nfractions(mf)
    d_k_sum = 0.0
    w_sum   = 0.0
    @inbounds for k in 1:nf
        w = state.active_frac[j, k]
        d_k_sum += w * mf.grain_sizes[k]
        w_sum   += w
    end
    return w_sum > 0 ? d_k_sum / w_sum : mf.grain_sizes[1]
end

"""
    step_aeolian!(state, config, itime; dt::Float64)

Apply one aeolian sub-step over duration `dt` (seconds). Reads the wind
record (BoundaryTimeSeries.w10, .wangle) at the current `state.time`,
computes per-fraction Kawamura flux on the dry beach, applies trapping
according to `config.aeolian.trapping`, and updates `state.zb`. Tracks
mass loss to the domain edges.

Wind-direction convention:
  `wangle` (rad) is the wind direction in the same sense as `wangbc`
  (used for wind stress on water surface): the angle measured from
  shore-normal toward +y, in the direction the wind is blowing TO.
  cos(wangle) > 0 ⇒ onshore (toward landward), cos(wangle) < 0 ⇒ offshore.

Skips silently if IAEOLIAN=0 or no AeolianConfig is provided.
"""
function step_aeolian!(state::CshoreState, config::CshoreConfig,
                       itime::Int; dt::Float64)
    config.options.iaeolian == 1 || return nothing
    cfg = config.aeolian
    cfg === nothing && return nothing
    dt > 0.0 || return nothing

    bc      = config.boundary
    mf      = config.multifraction
    nf      = nfractions(mf)
    dx      = config.grid.dx
    rho_a   = cfg.rho_air
    rho_s   = config.sediment.sg * 1000.0      # kg/m³
    sporo1  = config.sediment.sporo1           # 1 - porosity
    g       = GRAV

    # Wind at current time
    u10  = _aeolian_interp(bc.w10,    bc.timebc, state.time)
    wdir = _aeolian_interp(bc.wangle, bc.timebc, state.time)

    cos_w = cos(wdir)
    abs_cos_w = abs(cos_w)
    if abs_cos_w < 1e-3 || u10 <= 0
        # Pure alongshore or calm — no cross-shore aeolian transport
        return nothing
    end
    onshore = cos_w > 0     # wind blowing in +x direction (toward landward)

    for l in 1:config.options.iline
        jmax = state.jmax[l]

        # Fill zero by default (so diagnostic reads make sense)
        @inbounds for j in 1:jmax
            state.qae[j] = 0.0
            state.ae_dz[j] = 0.0
            for k in 1:nf
                state.qae_k[j, k] = 0.0
            end
        end

        # ------------------------------------------------------------
        # 1. Identify the dry-beach (active) zone vs the trap zone
        # ------------------------------------------------------------
        swl = _aeolian_interp(bc.swlbc, bc.timebc, state.time)
        z_dry = swl + cfg.runup_buffer

        # First dry cell from waterline landward (cell where z > swl + buffer)
        i_runup = 0
        @inbounds for j in 1:jmax
            if state.zb[j, l] > z_dry
                i_runup = j; break
            end
        end
        i_runup == 0 && continue   # entire profile is below SWL → no dry beach

        # Trap zone: cells where the trapping model gives η > 0. For ContourTrap
        # this is z >= z_contour. We define `i_trap_start` as the seaward edge
        # of the trap zone; cells j ∈ [i_runup, i_trap_start) form the
        # "active beach" (entrainment-only zone).
        i_trap_start = jmax + 1   # default: no trap, flux exits landward
        @inbounds for j in i_runup:jmax
            if trap_efficiency(cfg.trapping, j, state, l) > 0.0
                i_trap_start = j; break
            end
        end
        active_lo = i_runup
        active_hi = min(i_trap_start - 1, jmax)
        if active_lo > active_hi
            # Trap reaches to the runup line — no fetch
            continue
        end

        # ------------------------------------------------------------
        # 2. Fetch & cross-shore projection
        # ------------------------------------------------------------
        beach_width = (active_hi - active_lo + 1) * dx
        # Effective fetch over erodible bed (oblique winds traverse a longer
        # path before crossing the active zone). Same form as DRT.
        fetch = beach_width / abs_cos_w
        Fc = cfg.fetch_critical_a * u10 + cfg.fetch_critical_b
        fetch_factor = if Fc <= 0
            1.0
        elseif fetch >= Fc
            1.0
        else
            sin(0.5 * π * fetch / Fc)
        end
        # Cosine projection of the flux onto the cross-shore direction
        proj = abs_cos_w

        # ------------------------------------------------------------
        # 3. Per-fraction Kawamura flux at every active-beach cell
        # ------------------------------------------------------------
        # Per-cell roughness from surface D50; per-fraction threshold from d_k.
        # Q_k(j) is the equilibrium-capacity sand-mass flux at cell j (kg/m/s).
        # We assume each cell carries its capacity (no spatial saturation
        # ramp-up beyond the global fetch_factor) — this is DRT-equivalent.
        @inbounds for j in active_lo:active_hi
            d50_local = _surface_d50(state, j, mf)
            z0 = max(cfg.z0_factor * d50_local, 1e-6)
            ust = u10 * cfg.karman / log(cfg.z_meas / z0)
            state.ust[j] = ust
            q_total = 0.0
            for k in 1:nf
                d_k = mf.grain_sizes[k]
                ust_t = _ust_threshold_kawamura(d_k, cfg.moisture)
                state.ust_threshold[j, k] = ust_t
                comp_k = state.active_frac[j, k]
                if comp_k <= 0 || ust <= ust_t
                    state.qae_k[j, k] = 0.0
                    continue
                end
                q_k_kg = cfg.Ck * (rho_a / g) *
                         (ust - ust_t) * (ust + ust_t)^2 *
                         comp_k * fetch_factor * proj      # kg/m/s
                # Convert to volume flux (m²/s sand grains, no pore space)
                q_k_vol = q_k_kg / rho_s
                state.qae_k[j, k] = q_k_vol
                q_total += q_k_vol
            end
            state.qae[j] = q_total
        end

        # ------------------------------------------------------------
        # 4. Bed-change application — DRT-style bulk transport
        # ------------------------------------------------------------
        # Source: each active-beach cell donates its capacity (uniform DRT
        # treatment). Sink: the trap zone (or domain edge if no trap).
        # We compute the total transported mass per fraction, distribute the
        # erosion uniformly over the active beach, and dispose at the trap.
        n_active = active_hi - active_lo + 1
        if n_active <= 0; continue; end

        # Total volume flux per fraction integrated across the active beach.
        # With DRT's "bulk" interpretation, the entire active zone supplies
        # at its capacity rate (this is a strong assumption — Phase 2 will
        # replace with a saturated-flux Exner solver).
        @inbounds for k in 1:nf
            q_avg_k = 0.0
            for j in active_lo:active_hi
                q_avg_k += state.qae_k[j, k]
            end
            q_avg_k /= n_active                              # m²/s per cell

            # Erosion volume per active cell over dt (m³/m alongshore)
            vol_per_cell = q_avg_k * dt                      # sand vol / cell-width
            # Convert to bed-elevation change including pore space
            dz_per_cell = vol_per_cell / sporo1              # m
            for j in active_lo:active_hi
                state.zb[j, l] -= dz_per_cell
                state.ae_dz[j] -= dz_per_cell / dt           # rate, m/s
            end

            # Total volume removed from active beach (m³/m alongshore)
            vol_removed = vol_per_cell * n_active            # m²/m × n_cells = m³/m

            # ---- Disposal ----
            if onshore
                # Wind blowing landward → deposit in trap zone, or lose at
                # landward edge if no trap.
                if i_trap_start <= jmax
                    # Distribute over trap cells weighted by trap efficiency.
                    eta_sum = 0.0
                    for j in i_trap_start:jmax
                        eta_sum += trap_efficiency(cfg.trapping, j, state, l)
                    end
                    if eta_sum > 0
                        for j in i_trap_start:jmax
                            eta = trap_efficiency(cfg.trapping, j, state, l)
                            if eta > 0
                                share = eta / eta_sum
                                state.zb[j, l] += share * vol_removed / sporo1
                                state.ae_dz[j] += share * vol_removed / sporo1 / dt
                            end
                        end
                    else
                        # Trap exists but η = 0 everywhere — deposit at first cell
                        state.zb[i_trap_start, l] += vol_removed / sporo1
                        state.ae_dz[i_trap_start] += vol_removed / sporo1 / dt
                    end
                else
                    # No trap → mass exits landward
                    state.ae_loss_landward += vol_removed
                end
            else
                # Offshore wind → deposit just seaward of the active zone
                # (in the swash / wet bed). To avoid concentrating an entire
                # beach's worth of sand into a single cell, we spread the
                # deposit over a small exponential decay length seaward of
                # active_lo (default 5 m, ~5 grid cells at dx=1 m). Anything
                # outside the seaward boundary becomes the seaward loss term.
                decay_len = 5.0      # m — Phase 2 hook: expose as parameter
                # Build exponential weights at cells [active_lo-1, active_lo-2, ...]
                # going seaward; weight = exp(-Δx/decay_len).
                wsum = 0.0
                jstart = active_lo - 1
                jend   = max(1, active_lo - max(3, ceil(Int, 3 * decay_len / dx)))
                for j in jstart:-1:jend
                    Δx = (active_lo - j) * dx
                    wsum += exp(-Δx / decay_len)
                end
                if wsum > 0
                    for j in jstart:-1:jend
                        Δx = (active_lo - j) * dx
                        share = exp(-Δx / decay_len) / wsum
                        state.zb[j, l] += share * vol_removed / sporo1
                        state.ae_dz[j] += share * vol_removed / sporo1 / dt
                    end
                else
                    state.ae_loss_seaward += vol_removed
                end
            end
        end
    end

    return nothing
end

"""
Linear interpolation helper local to this module so we don't depend on
`driver.jl` being loaded first.
"""
@inline function _aeolian_interp(values::Vector{Float64},
                                 times::Vector{Float64}, t::Float64)
    n = length(times)
    n == 0 && return 0.0
    t <= times[1]   && return values[1]
    t >= times[n]   && return values[n]
    i = searchsortedlast(times, t)
    i = clamp(i, 1, n - 1)
    w = (t - times[i]) / (times[i + 1] - times[i])
    return (1 - w) * values[i] + w * values[i + 1]
end
