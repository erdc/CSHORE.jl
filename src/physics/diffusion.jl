# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
diffusion.jl — Hillslope diffusion for non-wave gravity-driven mass wasting.

Implements slope-dependent, thermally-controlled diffusion:
  dz/dt = d/dx[ D(S,T) · dz/dx ]

where D increases nonlinearly with slope and is zero in frozen ground.
==============================================================================#

"""
    compute_diffusivity(slope, cfg::DiffusionConfig) -> Float64

Compute the nonlinear slope-dependent diffusivity (m²/day).

    D = D_base × [1 + (tan(S)/tan(S_c))^n × f_c]

where S = atan(|slope|), S_c = critical slope, n = slope exponent,
f_c = critical factor. Clamped to [0, max_diffusivity].
"""
@inline function compute_diffusivity(slope::Float64, cfg)
    S = atan(abs(slope))
    tan_ratio = tan(S) / tan(cfg.critical_slope)
    D = cfg.D_base * (1.0 + tan_ratio^cfg.slope_exponent * cfg.critical_factor)
    return clamp(D, 0.0, cfg.max_diffusivity)
end

"""
    compute_diffusivity_local(slope, D_base, crit_slope, slope_exp, crit_factor, max_diff)

Inlined per-cell variant for use when wet/dry zones use distinct critical
slopes / D_base / max_diffusivity. Returns the same expression as
`compute_diffusivity` but with the parameters passed explicitly.
"""
@inline function compute_diffusivity_local(slope::Float64, D_base::Float64,
                                            crit_slope::Float64,
                                            slope_exp::Float64,
                                            crit_factor::Float64,
                                            max_diff::Float64)
    S = atan(abs(slope))
    tan_ratio = tan(S) / tan(crit_slope)
    D = D_base * (1.0 + tan_ratio^slope_exp * crit_factor)
    return clamp(D, 0.0, max_diff)
end

"""
    apply_hillslope_diffusion!(state, config, l, dt_seconds)

Apply hillslope diffusion to the bed profile on line `l` over `dt_seconds`.

Physics:
- Diffusivity is nonlinear with slope: steep faces diffuse faster
- Frozen ground (ALT < threshold) has zero diffusivity
- Face diffusivity uses min(D_left, D_right) so frozen cells block flux
- Hardbottom enforced each sub-step: zb cannot drop below zb_hard
- CFL-adaptive sub-stepping for stability
- Bed mass updated proportionally to elevation change

When `config.diffusion.thermal_control == true` AND thermal state exists,
diffusion is blocked where:
  1. ALT < thaw_threshold (permafrost frozen solid)
  2. hp ≤ 0 (exposed bedrock, no sediment to move)
"""
function apply_hillslope_diffusion!(state::CshoreState, config::CshoreConfig,
                                     l::Int, dt_seconds::Float64)
    dcfg = config.diffusion
    dcfg === nothing && return nothing
    dcfg.D_base ≤ 0.0 && return nothing

    dx = config.grid.dx
    jmax = state.jmax[l]
    jmax < 3 && return nothing

    # Convert dt from seconds to days (diffusivity is in m²/day)
    dt_days = dt_seconds / 86400.0
    dt_days ≤ 0.0 && return nothing

    # ── 1. Identify swash zone (partially wet, pwet ∈ (min, max)) ──
    # Fully-submerged cells (pwet ≥ swash_pwet_max) are excluded — they're
    # handled by the underwater sediment-transport solver, not hillslope
    # diffusion. Buffer cells landward of the most-landward swash cell are
    # included to capture wave-loaded soil just above the swash band.
    has_wet_config = isfinite(dcfg.wet_critical_slope)
    wet_d_base   = isfinite(dcfg.wet_d_base)          ? dcfg.wet_d_base          : dcfg.D_base
    wet_crit     = isfinite(dcfg.wet_critical_slope)  ? dcfg.wet_critical_slope  : dcfg.critical_slope
    wet_max_diff = isfinite(dcfg.wet_max_diffusivity) ? dcfg.wet_max_diffusivity : dcfg.max_diffusivity

    is_wet_zone     = falses(jmax)   # swash + buffer cells get wet diffusion
    is_full_submerged = falses(jmax) # fully submerged: zero diffusion
    if has_wet_config
        @inbounds for j in 1:jmax
            pw = state.pwet[j]
            if pw > dcfg.swash_pwet_max
                is_full_submerged[j] = true
            elseif pw > dcfg.swash_pwet_min
                is_wet_zone[j] = true
            end
        end
        # Add `swash_buffer_cells` landward of the most-landward swash cell.
        if dcfg.swash_buffer_cells > 0
            last_wet = findlast(is_wet_zone)
            if last_wet !== nothing
                last_buf = min(jmax, last_wet + dcfg.swash_buffer_cells)
                @inbounds for j in (last_wet+1):last_buf
                    is_wet_zone[j] = true
                end
            end
        end
    end

    # ── 2. Compute per-node slope and per-zone diffusivity ─────────────────
    D = Vector{Float64}(undef, jmax)
    @inbounds for j in 1:jmax
        if j == 1
            slope = (state.zb[2, l] - state.zb[1, l]) / dx
        elseif j == jmax
            slope = (state.zb[jmax, l] - state.zb[jmax-1, l]) / dx
        else
            slope = (state.zb[j+1, l] - state.zb[j-1, l]) / (2.0 * dx)
        end
        if is_wet_zone[j]
            D_raw = compute_diffusivity_local(slope, wet_d_base, wet_crit,
                                              dcfg.slope_exponent,
                                              dcfg.critical_factor, wet_max_diff)
            # Optional pwet scaling (opt-in via DiffusionConfig.wet_pwet_scaling).
            # Produces a gradient-driven flux divergence on a straight swash
            # face; required for calibrations that tune wet_max_diffusivity
            # against the effective `D × pwet` (e.g. the Tuk hindcast).
            if dcfg.wet_pwet_scaling
                pw_scale = clamp(state.pwet[j], dcfg.wet_pwet_scale_floor, 1.0)
                D[j] = D_raw * pw_scale
            else
                D[j] = D_raw
            end
        else
            D[j] = compute_diffusivity(slope, dcfg)
        end
    end

    # ── 3. Block fully submerged + frozen + hardbottom ──────
    # In wet-config mode, fully submerged cells (pwet ≥ swash_pwet_max) are
    # blocked because underwater sediment transport handles them. In legacy
    # mode (no wet config), block ANY submerged cell (swldep > 0).
    has_thermal = state.thermal !== nothing
    @inbounds for j in 1:jmax
        blocked = false

        if has_wet_config
            if is_full_submerged[j]
                blocked = true
            end
        elseif state.swldep[j, l] > 0.0
            blocked = true
        end

        # Thermal/hardbottom control (always, when thermal_control enabled)
        if dcfg.thermal_control && !blocked
            if has_thermal
                alt_j = state.thermal.ALT[j]
                if alt_j < dcfg.thaw_threshold
                    blocked = true
                end
            end
            zh = state.zb_hard[j, l]
            if zh > -1e20
                hp_j = state.zb[j, l] - zh
                if hp_j ≤ 0.0
                    blocked = true
                end
            end
        end

        if blocked
            D[j] = 0.0
        end
    end

    # ── 3. CFL sub-stepping ────────────────────────────────────────────────
    D_max = maximum(D)
    D_max ≤ 0.0 && return nothing  # nothing to diffuse

    dt_stable = dx^2 / (2.0 * D_max)  # CFL limit (days)
    n_sub = max(1, isfinite(dt_stable) && dt_stable > 0 ? ceil(Int, dt_days / dt_stable) : 1)
    dt_sub = dt_days / n_sub

    # ── 4. Explicit diffusion sub-steps ────────────────────────────────────
    zb_work = Vector{Float64}(undef, jmax)
    @inbounds for j in 1:jmax
        zb_work[j] = state.zb[j, l]
    end
    flux = Vector{Float64}(undef, jmax - 1)  # face fluxes (j+½)

    for _isub in 1:n_sub
        # Face flux: q[j+½] = -D_face · (zb[j+1] - zb[j]) / dx
        # Standard geomorphic diffusion (Culling 1960). The negative sign
        # ensures flux is always downslope: material moves from high to low.
        # The divergence then erodes peaks and fills valleys.
        #
        # Source limitation: each face flux is clamped so the source cell
        # (the higher one) cannot export more sediment than it has above
        # the hardbottom. This prevents creating mass from nothing.
        @inbounds for f in 1:(jmax - 1)
            # Face diffusivity: standard min() prevents mass leaks into
            # disabled neighbours (e.g. fully-submerged cells). BUT at the
            # wet/dry interface, this creates a one-way valve: when a
            # submerged cell is scoured deep by waves, the adjacent dry
            # bluff face cannot slump into it (D_face = min(D_dry, 0) = 0).
            # That's exactly the runaway-scour-with-stagnant-bluff failure
            # mode. Allow material to flow FROM the dry source cell INTO
            # the submerged sink (source-only diffusion across the
            # interface) by using max() when one side is disabled — the
            # source-limit clamp below still bounds total flux to what the
            # source cell physically has.
            if D[f] > 0.0 && D[f + 1] > 0.0
                D_face = min(D[f], D[f + 1])     # both active — standard
            else
                D_face = max(D[f], D[f + 1])     # one disabled — slump in
            end
            dz = zb_work[f + 1] - zb_work[f]
            flux[f] = -D_face * dz / dx

            # Source-limit: identify which cell is the source (higher one)
            if flux[f] > 0
                # Flux goes left→right, source is left cell (f)
                zh_src = state.zb_hard[f, l]
                if zh_src > -1e20
                    avail = max(0.0, zb_work[f] - zh_src)
                    max_flux = avail * dx / dt_sub
                    flux[f] = min(flux[f], max_flux)
                end
            elseif flux[f] < 0
                # Flux goes right→left, source is right cell (f+1)
                zh_src = state.zb_hard[f + 1, l]
                if zh_src > -1e20
                    avail = max(0.0, zb_work[f + 1] - zh_src)
                    max_flux = avail * dx / dt_sub
                    flux[f] = max(flux[f], -max_flux)
                end
            end
        end

        # Divergence + update
        @inbounds for j in 2:(jmax - 1)
            dzb = dt_sub * (flux[j - 1] - flux[j]) / dx
            zb_work[j] += dzb
        end

        # Hardbottom clamp: bed cannot drop below frozen layer
        @inbounds for j in 1:jmax
            zh = state.zb_hard[j, l]
            if zh > -1e20 && zb_work[j] < zh
                zb_work[j] = zh
            end
        end

        # Recompute D each sub-step (slope changes as profile evolves);
        # honour wet/dry zone assignment from step 1.
        @inbounds for j in 1:jmax
            if D[j] > 0  # only for active (non-blocked) cells
                if j == 1
                    slope = (zb_work[2] - zb_work[1]) / dx
                elseif j == jmax
                    slope = (zb_work[jmax] - zb_work[jmax-1]) / dx
                else
                    slope = (zb_work[j+1] - zb_work[j-1]) / (2.0 * dx)
                end
                if is_wet_zone[j]
                    # No pwet scaling — see note on the matching block above.
                    D_raw = compute_diffusivity_local(slope, wet_d_base, wet_crit,
                                                      dcfg.slope_exponent,
                                                      dcfg.critical_factor, wet_max_diff)
                    if dcfg.wet_pwet_scaling
                        pw_scale = clamp(state.pwet[j], dcfg.wet_pwet_scale_floor, 1.0)
                        D[j] = D_raw * pw_scale
                    else
                        D[j] = D_raw
                    end
                else
                    D[j] = compute_diffusivity(slope, dcfg)
                end
            end
        end
    end

    # ── 5. Apply changes to state ──────────────────────────────────────────
    # Update zb and redistribute bed_mass proportionally
    nf = size(state.bed_mass, 3)
    nlayers = size(state.bed_mass, 2)
    ρs = config.sediment.sg * 1000.0
    one_minus_n = 1.0 - config.multifraction.porosity
    mass_per_m = ρs * one_minus_n

    @inbounds for j in 1:jmax
        dz = zb_work[j] - state.zb[j, l]
        if abs(dz) > 1e-15
            state.zb[j, l] = zb_work[j]

            # Distribute mass change across surface layer fractions proportionally
            # to current composition
            total_surf = 0.0
            for k in 1:nf
                total_surf += max(0.0, state.bed_mass[j, 1, k])
            end
            dm_total = dz * mass_per_m  # positive = accretion, negative = erosion

            if total_surf > 0
                for k in 1:nf
                    frac_k = max(0.0, state.bed_mass[j, 1, k]) / total_surf
                    state.bed_mass[j, 1, k] += dm_total * frac_k
                    state.bed_mass[j, 1, k] = max(0.0, state.bed_mass[j, 1, k])
                end
            elseif dm_total > 0
                # Accretion onto empty surface: use initial fractions
                for k in 1:nf
                    state.bed_mass[j, 1, k] += dm_total * config.multifraction.initial_fractions[k]
                end
            end
        end
    end

    return nothing
end
