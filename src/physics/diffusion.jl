#==============================================================================
diffusion.jl — Hillslope diffusion for non-wave gravity-driven mass wasting.

Implements slope-dependent, thermally-controlled diffusion:
  dz/dt = d/dx[ D(S,T) · dz/dx ]

where D increases nonlinearly with slope and is zero in frozen ground.

Port of cshore-permafrost/src/julia/HillslopeDiffusion.jl, adapted for
CSHORE.jl state/config conventions.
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

    # ── 1. Compute per-node slope and diffusivity ──────────────────────────
    D = Vector{Float64}(undef, jmax)
    @inbounds for j in 1:jmax
        # Central-difference slope (one-sided at boundaries)
        if j == 1
            slope = (state.zb[2, l] - state.zb[1, l]) / dx
        elseif j == jmax
            slope = (state.zb[jmax, l] - state.zb[jmax-1, l]) / dx
        else
            slope = (state.zb[j+1, l] - state.zb[j-1, l]) / (2.0 * dx)
        end
        D[j] = compute_diffusivity(slope, dcfg)
    end

    # ── 2. Block diffusion in submerged cells + frozen zones ─────────────
    # Hillslope diffusion is a subaerial process — it should not operate
    # on cells that are underwater. Also blocked where ground is frozen.
    has_thermal = state.thermal !== nothing
    @inbounds for j in 1:jmax
        blocked = false

        # Submerged check: if still-water depth > 0, cell is underwater
        if state.swldep[j, l] > 0.0
            blocked = true
        end

        # Thermal/hardbottom control (only when thermal_control enabled)
        if dcfg.thermal_control && !blocked
            # Check thermal ALT if available
            if has_thermal
                alt_j = state.thermal.ALT[j]
                if alt_j < dcfg.thaw_threshold
                    blocked = true
                end
            end

            # Check hardbottom: if bedrock exposed (hp ≤ 0), no sediment to move
            zh = state.zb_hard[j, l]
            if zh > -1e20  # has hardbottom constraint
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
        # This is standard geomorphic diffusion (Culling 1960). The negative
        # sign ensures flux is always DOWNSLOPE: material moves from high
        # to low. The divergence then erodes peaks and fills valleys.
        #
        # Source limitation: each face flux is clamped so the source cell
        # (the higher one) cannot export more sediment than it has above
        # the hardbottom. This prevents creating mass from nothing.
        @inbounds for f in 1:(jmax - 1)
            D_face = min(D[f], D[f + 1])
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

        # Recompute D each sub-step (slope changes as profile evolves)
        @inbounds for j in 1:jmax
            if D[j] > 0  # only for active (non-blocked) cells
                if j == 1
                    slope = (zb_work[2] - zb_work[1]) / dx
                elseif j == jmax
                    slope = (zb_work[jmax] - zb_work[jmax-1]) / dx
                else
                    slope = (zb_work[j+1] - zb_work[j-1]) / (2.0 * dx)
                end
                D[j] = compute_diffusivity(slope, dcfg)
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
