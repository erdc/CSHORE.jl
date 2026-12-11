# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    compute_diffusivity(slope, cfg::DiffusionConfig) -> Float64

Slope-dependent diffusivity (m²/day): D = D_base·[1 + (|slope|/tan S_c)^n·f_c],
S_c = `critical_angle_deg`, clamped to [0, max_diffusivity].
"""
@inline function compute_diffusivity(slope::Float64, cfg)
    S = atan(abs(slope))
    tan_ratio = tan(S) / tan(deg2rad(cfg.critical_angle_deg))
    D = cfg.D_base * (1.0 + tan_ratio^cfg.slope_exponent * cfg.critical_factor)
    return clamp(D, 0.0, cfg.max_diffusivity)
end

"""
    compute_diffusivity_local(slope, D_base, crit_angle_deg, slope_exp, crit_factor, max_diff)

`compute_diffusivity` with the parameters passed explicitly (wet-zone values).
"""
@inline function compute_diffusivity_local(slope::Float64, D_base::Float64,
                                            crit_angle_deg::Float64,
                                            slope_exp::Float64,
                                            crit_factor::Float64,
                                            max_diff::Float64)
    S = atan(abs(slope))
    tan_ratio = tan(S) / tan(deg2rad(crit_angle_deg))
    D = D_base * (1.0 + tan_ratio^slope_exp * crit_factor)
    return clamp(D, 0.0, max_diff)
end

"""
    apply_hillslope_diffusion!(state, config, l, dt_seconds; pickup = nothing)

Explicit, CFL sub-stepped hillslope diffusion of line `l`. D = 0 where the cell
is submerged, frozen (`_slope_source_ok`) or bare; a cell's total outflow is
limited to its cover. Edges are walls; with `landward_sediment = :open` the last
cell is a fixed-level sink (it only receives), booked in `state.sed_export_landward`.
The column mass follows each face's net volume in upwind order (landward faces
seaward to landward, then seaward faces landward to seaward), so a donor has
received its through-flow before it passes it on. The per-fraction masses moved are added to
`pickup` (kg/m², erosion positive) when given.
"""
function apply_hillslope_diffusion!(state::CshoreState, config::CshoreConfig,
                                     l::Int, dt_seconds::Float64;
                                     pickup::Union{Nothing,AbstractMatrix{Float64}} = nothing)
    dcfg = config.user.bed.slopes.creep
    dcfg === nothing && return nothing
    dcfg.D_base ≤ 0.0 && return nothing

    dxf = state.dxf
    dxc = state.dxc
    jmax = state.jmax[l]
    jmax < 3 && return nothing

    dt_days = dt_seconds / 86400.0
    dt_days ≤ 0.0 && return nothing

    wet_d_base   = isfinite(dcfg.wet_d_base)          ? dcfg.wet_d_base          : dcfg.D_base
    wet_crit     = isfinite(dcfg.wet_critical_angle_deg) ? dcfg.wet_critical_angle_deg : dcfg.critical_angle_deg
    wet_max_diff = isfinite(dcfg.wet_max_diffusivity) ? dcfg.wet_max_diffusivity : dcfg.max_diffusivity
    zone = Vector{SlopeZone}(undef, jmax)
    classify_slope_zones!(zone, state, config, l)
    is_wet_zone = [zone[j] == ZONE_SWASH for j in 1:jmax]

    D = Vector{Float64}(undef, jmax)
    @inbounds for j in 1:jmax
        if j == 1
            slope = (state.zb[2, l] - state.zb[1, l]) / dxf[1]
        elseif j == jmax
            slope = (state.zb[jmax, l] - state.zb[jmax-1, l]) / dxf[jmax-1]
        else
            slope = (state.zb[j+1, l] - state.zb[j-1, l]) / (dxf[j-1] + dxf[j])
        end
        if is_wet_zone[j]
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

    @inbounds for j in 1:jmax
        blocked = zone[j] == ZONE_SUBMERGED || !_slope_source_ok(state, config, j, l)
        if !blocked
            zh = _sed_floor(state, j, l)
            blocked = zh > -1e20 && (state.zb[j, l] - zh) ≤ 0.0
        end
        blocked && (D[j] = 0.0)
    end

    maximum(D) ≤ 0.0 && return nothing

    dx_min = minimum(view(dxf, 1:(jmax - 1)))
    zb_work = Vector{Float64}(undef, jmax)
    @inbounds for j in 1:jmax
        zb_work[j] = state.zb[j, l]
    end
    flux = Vector{Float64}(undef, jmax - 1)
    vface = zeros(jmax - 1)
    open_edge = config.user.bed.landward_sediment === :open

    t_left = dt_days
    while t_left > 0.0
        dt_stable = dx_min^2 / (2.0 * maximum(D))
        dt_sub = t_left / max(1, ceil(Int, t_left / dt_stable))
        t_left -= dt_sub
        t_left < 1e-12 * dt_days && (t_left = 0.0)
        @inbounds for f in 1:(jmax - 1)
            flux[f] = -min(D[f], D[f + 1]) * (zb_work[f + 1] - zb_work[f]) / dxf[f]
        end
        open_edge && (flux[jmax - 1] = max(flux[jmax - 1], 0.0))
        @inbounds for j in 1:jmax
            zh = _sed_floor(state, j, l)
            zh > -1e20 || continue
            out = (j < jmax ? max(flux[j], 0.0) : 0.0) + (j > 1 ? max(-flux[j - 1], 0.0) : 0.0)
            out > 0.0 || continue
            avail = max(0.0, zb_work[j] - zh) * dxc[j] / dt_sub
            if out > avail
                r = avail / out
                j < jmax && flux[j] > 0.0 && (flux[j] *= r)
                j > 1 && flux[j - 1] < 0.0 && (flux[j - 1] *= r)
            end
        end

        @inbounds for f in 1:(jmax - 1)
            vface[f] += dt_sub * flux[f]
        end
        @inbounds for j in 2:(jmax - 1)
            zb_work[j] += dt_sub * (flux[j - 1] - flux[j]) / dxc[j]
        end
        zb_work[1] -= dt_sub * flux[1] / dxc[1]
        if open_edge
            state.sed_export_landward += dt_sub * flux[jmax - 1]
            state.line_budget[2, l] += dt_sub * flux[jmax - 1]
        else
            zb_work[jmax] += dt_sub * flux[jmax - 1] / dxc[jmax]
        end

        @inbounds for j in 1:jmax
            zh = _sed_floor(state, j, l)
            if zh > -1e20 && zb_work[j] < zh
                zb_work[j] = zh
            end
        end

        @inbounds for j in 1:jmax
            if D[j] > 0
                if j == 1
                    slope = (zb_work[2] - zb_work[1]) / dxf[1]
                elseif j == jmax
                    slope = (zb_work[jmax] - zb_work[jmax-1]) / dxf[jmax-1]
                else
                    slope = (zb_work[j+1] - zb_work[j-1]) / (dxf[j-1] + dxf[j])
                end
                if is_wet_zone[j]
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

    mass_per_m = sediment(config.user).sg * 1000.0 * (1.0 - config.user.initial.composition.porosity)
    @inbounds for j in 1:jmax
        state.zb[j, l] = zb_work[j]
    end
    nf = size(state.bed_mass, 3); out_k = zeros(nf)
    @inbounds for pass in 1:2, i in 1:(jmax - 1)
        f = pass == 1 ? i : jmax - i
        v = vface[f]
        (pass == 1 ? v > 1e-15 : v < -1e-15) || continue
        src, rcv = v > 0 ? (f, f + 1) : (f + 1, f)
        M = abs(v) / dxc[src] * mass_per_m
        if open_edge && rcv == jmax
            _column_remove!(state.bed_mass, src, M, view(state.reservoir_frac, src, :),
                            size(state.bed_mass, 2), nf, out_k,
                            mass_per_m * config.user.initial.composition.layer_thickness;
                            target = _cover_target(state, src, mass_per_m))
            if pickup !== nothing
                for k in 1:nf; pickup[src, k] += out_k[k]; end
            end
        else
            _transfer_column_mass!(state, config, src, rcv, M; pickup = pickup)
        end
    end

    return nothing
end
