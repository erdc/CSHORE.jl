# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    capture_efficiency(model::AeolianVegetationModel, j::Int, state, l::Int) -> η

Fraction `η ∈ [0, 1]` of the incoming wind-blown flux retained by cell `j`.
"""
function capture_efficiency end

@inline function capture_efficiency(t::ContourVegetation, j::Int, state::CshoreState, l::Int)
    isnan(t.z_contour) && return 0.0
    z = state.zb[j, l]
    if z < t.z_contour
        return 0.0
    end
    if t.decay_length <= 0.0
        return 1.0
    end
    return 1.0 - exp(-(z - t.z_contour) / t.decay_length)
end

@inline function capture_efficiency(t::DensityVegetation, j::Int,
                                 state::CshoreState, l::Int)
    v = isempty(state.ae_vegrho) ? t.vegrho : state.ae_vegrho
    rho = j <= length(v) ? v[j] : 0.0
    rho <= 0.0 && return 0.0
    return 1.0 - exp(-t.alpha * rho)
end

@inline function capture_efficiency(t::MultiSpeciesVegetation, j::Int,
                                  state::CshoreState, l::Int)
    Bm = size(state.ae_biomass) == size(t.biomass) ? state.ae_biomass : t.biomass
    nrows = size(Bm, 1)
    j <= nrows || return 0.0
    nspecies = size(Bm, 2)
    nspecies == length(t.species) || return 0.0
    lambda = 0.0
    @inbounds for s in 1:nspecies
        sp = t.species[s]
        B = Bm[j, s]
        B_eq = t.biomass_eq[j, s]
        (B <= 0.0 || B_eq <= 0.0) && continue
        cover_s = 1.0 - exp(-sp.cover_per_biomass * B / B_eq)
        lambda += sp.frontal_area_factor * sp.alpha * cover_s
    end
    return lambda <= 0.0 ? 0.0 : (1.0 - exp(-lambda))
end

"""
    _ust_threshold_kawamura(d_k, moisture, rho_s, rho_a)

Bagnold threshold with Belly-Johnson moisture: u*_t = 0.1 √(g D (ρ_s/ρ_a)(1 + 1.87 M)), M volumetric;
ρ_s = `SedimentConfig.sg`·1000, ρ_a = `AeolianConfig.rho_air`.
"""
@inline function _ust_threshold_kawamura(d_k::Float64, moisture::Float64, rho_s::Float64, rho_a::Float64)
    return 0.1 * sqrt(GRAV * d_k * (rho_s / rho_a) * (1.0 + 1.87 * moisture))
end

"""
    _surface_d50(state, j, mf)

Active-layer-fraction-weighted D50 (m).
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

One aeolian step of `dt` (s) on every line, updating `state.zb`. `wangle` (degrees) is the
direction the wind blows to, from shore-normal: cos(wangle) > 0 is onshore.
"""
function step_aeolian!(state::CshoreState, config::CshoreConfig,
                       itime::Int; dt::Float64)
    for l in 1:config.grid.nl
        _step_aeolian_line!(state, config, l, dt)
    end
    update_vegetation_density!(state, config, dt)
    return nothing
end

"""
    _step_aeolian_line!(state, config, l, dt; t_force = state.time, prov_state = nothing, prov_cfg = nothing)

Aeolian transport for one line over `dt`, with wind and SWL read at `t_force`, in sub-steps of at
most `AeolianConfig.dt_aeolian_max`, each routed through the provenance ledger when one is given
(the blown-out sand leaves through the downwind boundary). The aeolian arrays carry no line index
(line-1 physics).
"""
function _step_aeolian_line!(state::CshoreState, config::CshoreConfig,
                             l::Int, dt::Float64; t_force::Float64 = state.time,
                             prov_state = nothing, prov_cfg = nothing)
    has_aeolian(config.user) || return nothing
    cfg = aeolian_kernel(config.user)
    cfg === nothing && return nothing
    jm = state.jmax[l]
    nsub = (dt > 0.0 && isfinite(cfg.dt_aeolian_max) && cfg.dt_aeolian_max > 0.0) ?
           max(1, ceil(Int, dt / cfg.dt_aeolian_max - 1e-9)) : 1
    pickup = zeros(jm, nfractions(multifraction(config.user)))
    bc = config.boundary
    u10_f  = _aeolian_interp(bc.w10,    bc.timebc, t_force)
    cosw_f = cos(deg2rad(_aeolian_interp(bc.wangle, bc.timebc, t_force)))
    if dt > 0.0 && (abs(cosw_f) < 1e-3 || u10_f <= 0)
        _step_aeolian_line_core!(state, config, l, dt, pickup; t_force = t_force)
        apply_bed_exchange!(state, config, l, pickup)
        return nothing
    end
    dts = dt / nsub
    dz_acc = nsub > 1 ? zeros(jm) : Float64[]
    for isub in 1:nsub
        isub > 1 && _update_hp_from_hardbottom!(state, l)
        _column_sync_cover!(state, config, l)
        active_layer_fractions!(state, config, l)
        smooth_active_composition!(state, config, l)
        fill!(pickup, 0.0)
        zb_before = state.zb[1:jm, l]
        _step_aeolian_line_core!(state, config, l, dts, pickup; t_force = t_force)
        apply_bed_exchange!(state, config, l, pickup; zb_before = zb_before)
        (prov_state === nothing || prov_cfg === nothing) ||
            step_provenance!(prov_state, prov_cfg, zeros(0, 0), state, config, l;
                             pickup = pickup, outlet = cosw_f > 0 ? :landward : :seaward)
        if nsub > 1
            @inbounds for j in 1:jm; dz_acc[j] += state.ae_dz[j] * dts; end
        end
    end
    if nsub > 1
        @inbounds for j in 1:jm; state.ae_dz[j] = dz_acc[j] / dt; end
    end
    return nothing
end

function _step_aeolian_line_core!(state::CshoreState, config::CshoreConfig,
                                  l::Int, dt::Float64, pickup::Matrix{Float64};
                                  t_force::Float64 = state.time)
    cfg = aeolian_kernel(config.user)
    dt > 0.0 || return nothing

    bc      = config.boundary
    mf      = multifraction(config.user)
    nf      = nfractions(mf)
    dx      = config.grid.dx
    dxc     = state.dxc
    tele    = is_telescoping(config.grid)
    rho_a   = cfg.rho_air
    rho_s   = sediment(config.user).sg * 1000.0
    sporo1  = 1.0 - config.user.initial.composition.porosity
    g       = GRAV

    u10  = _aeolian_interp(bc.w10,    bc.timebc, t_force)
    wdir = _aeolian_interp(bc.wangle, bc.timebc, t_force)
    swl_now = _aeolian_interp(bc.swlbc, bc.timebc, t_force)

    cos_w = cos(deg2rad(wdir))
    abs_cos_w = abs(cos_w)
    onshore = cos_w > 0

    begin
        jmax = state.jmax[l]

        @inbounds for j in 1:jmax
            state.qae[j] = 0.0
            state.ae_dz[j] = 0.0
            for k in 1:nf
                state.qae_k[j, k] = 0.0
            end
        end

        if cfg.dry_time > 0.0
            j_wet_landward = config.user.solver.swash_zone && state.jdry > 0 ?
                              state.jdry : (state.jswl[l] > 0 ? state.jswl[l] : 0)
            @inbounds for j in 1:jmax
                if state.zb[j, l] <= swl_now || (j_wet_landward > 0 && j <= j_wet_landward)
                    state.ae_t_last_wet[j] = state.time
                    state.ae_moisture[j] = cfg.moisture
                else
                    if isfinite(state.ae_t_last_wet[j])
                        f = clamp((state.time - state.ae_t_last_wet[j]) / cfg.dry_time,
                                  0.0, 1.0)
                        state.ae_moisture[j] = cfg.moisture +
                                               f * (cfg.moisture_dry - cfg.moisture)
                    else
                        state.ae_moisture[j] = cfg.moisture_dry
                    end
                end
            end
        end

        if abs_cos_w < 1e-3 || u10 <= 0
            return nothing
        end

        swl = swl_now
        i_runup = _aeolian_runup_node(state, config, l, swl)
        i_runup == 0 && return nothing

        i_contour_start = jmax + 1
        @inbounds for j in i_runup:jmax
            if capture_efficiency(cfg.vegetation, j, state, l) > 0.0
                i_contour_start = j; break
            end
        end

        i_dep_start = i_contour_start
        if i_contour_start <= jmax && cfg.veg_deposition_center > 0.0
            x_dep_target = state.xb[i_contour_start] + cfg.veg_deposition_center
            found = jmax + 1
            @inbounds for j in i_contour_start:jmax
                if state.xb[j] >= x_dep_target
                    found = j; break
                end
            end
            i_dep_start = found
        end

        active_lo = i_runup
        active_hi = min(i_contour_start - 1, jmax)
        if active_lo > active_hi
            return nothing
        end

        compute_wind_shear!(state, config, l, swl;
                             wind_direction = onshore ? :onshore : :offshore)

        n_wet_active = 0; wet_width = 0.0
        @inbounds for j in active_lo:active_hi
            if state.zb[j, l] <= swl
                n_wet_active += 1; wet_width += dxc[j]
            end
        end
        beach_width = tele ? sum(view(dxc, active_lo:active_hi)) :
                             (active_hi - active_lo + 1) * dx
        if n_wet_active > 0
            beach_width = tele ? beach_width - wet_width : (active_hi - active_lo + 1 - n_wet_active) * dx
        end
        fetch = beach_width / abs_cos_w
        Fc = cfg.fetch_critical_a * u10 + cfg.fetch_critical_b
        fetch_factor = if Fc <= 0
            1.0
        elseif fetch >= Fc
            1.0
        else
            sin(0.5 * π * fetch / Fc)
        end
        proj = abs_cos_w

        @inbounds for j in active_lo:active_hi
            state.zb[j, l] <= swl && continue
            d50_local = _surface_d50(state, j, mf)
            z0 = max(cfg.z0_factor * d50_local, 1e-6)
            ust_uniform = u10 * cfg.karman / log(cfg.z_meas / z0)
            ust = ust_uniform * sqrt(state.tau_perturbation[j])
            state.ust[j] = ust
            M_local = if groundwater_model(config.user) !== nothing
                state.theta[j, l]
            elseif cfg.dry_time > 0.0
                state.ae_moisture[j]
            else
                cfg.moisture
            end
            isedav = enforces_floor(config.user) ? 1 : 0
            apply_brf = abs(isedav) ≥ 1
            hp_j = apply_brf ? state.hp[j, l] : Inf
            bedlm = sediment(config.user).bedlm

            shelter_lambda = 0.0
            if cfg.iuth_sheltering && nf > 1
                for k in 1:nf
                    d_k = mf.grain_sizes[k]
                    ust_t_k = _ust_threshold_kawamura(d_k, M_local, rho_s, rho_a)
                    if ust_t_k > ust
                        shelter_lambda += state.active_frac[j, k]
                    end
                end
            end
            shelter_factor = cfg.iuth_sheltering ?
                sqrt(1.0 + cfg.sheltering_msigma * shelter_lambda) : 1.0

            slope_factor = 1.0
            if cfg.iuth_bedslope
                bs = state.bslope[j, l]
                tan_phi = sediment(config.user).tanphi
                α = atan(bs)
                cosα = cos(α)
                tanα = tan(α)
                slope_sign = onshore ? 1.0 : -1.0
                inner = cosα * (1.0 + slope_sign * tanα / tan_phi)
                slope_factor = inner > 0.05 ? sqrt(inner) : 0.05
            end

            q_total = 0.0
            for k in 1:nf
                d_k = mf.grain_sizes[k]
                ust_t = _ust_threshold_kawamura(d_k, M_local, rho_s, rho_a) *
                        shelter_factor * slope_factor
                state.ust_threshold[j, k] = ust_t
                comp_k = state.active_frac[j, k]
                if comp_k <= 0 || ust <= ust_t
                    state.qae_k[j, k] = 0.0
                    continue
                end
                q_k_kg = cfg.Ck * (rho_a / g) *
                         (ust - ust_t) * (ust + ust_t)^2 *
                         comp_k * fetch_factor * proj
                q_k_vol = q_k_kg / rho_s
                if apply_brf && isfinite(hp_j)
                    brf = hp_j >= d_k ? 1.0 : (hp_j / d_k)^bedlm
                    q_k_vol *= brf
                end
                state.qae_k[j, k] = q_k_vol
                q_total += q_k_vol
            end
            state.qae[j] = q_total
        end

        L_sat  = cfg.saturation_length
        L_dune = cfg.dune_decay_length

        if onshore
            j_first = max(1, active_lo)
            march_step = +1
            j_last = jmax
        else
            j_first = i_contour_start <= jmax ? i_contour_start - 1 : jmax
            j_first = clamp(j_first, 1, jmax)
            march_step = -1
            j_last = 1
        end

        @inbounds q_k = zeros(nf)
        gain_k = zeros(nf)
        supply_cut = 0.0
        nl_col = size(state.bed_mass, 2)
        mpm_col = rho_s * (1.0 - config.user.initial.composition.porosity)
        triangle_applied = false

        @inbounds j = j_first
        while true
            in_active = active_lo <= j <= active_hi
            in_dep   = !in_active && (j >= i_dep_start)
            below_runup = j < active_lo

            if onshore && in_dep && !triangle_applied &&
               cfg.deposition_shape in (:triangular, :right_triangle, :gaussian)
                _apply_triangular_deposit!(state, cfg, l, j, dt, sporo1,
                                           q_k, jmax, pickup; rho_s = rho_s)
                triangle_applied = true
            end

            mass_per_m = sporo1 * rho_s
            dxj = dxc[j]
            inv_dx_sporo = 1.0 / (dxj * sporo1)

            wet_active = in_active && state.zb[j, l] <= swl
            if in_active && !wet_active
                r_sat = 1.0 - exp(-dxj / L_sat)
                g_pos = 0.0
                for k in 1:nf
                    g = (state.qae_k[j, k] - q_k[k]) * r_sat
                    if g > 0.0
                        s_k = _cell_fraction_stock(state, state.bed_mass, j, k, l, mpm_col, nf, nl_col)
                        g_max = s_k * dxj / (dt * rho_s)
                        if g > g_max
                            supply_cut += (g - g_max) * dt / sporo1
                            g = g_max
                        end
                        g_pos += g
                    end
                    gain_k[k] = g
                end
                hp_j = _sed_cover(state, j, l)
                if g_pos > 0.0 && isfinite(hp_j)
                    g_tot_max = hp_j * dxj * sporo1 / dt
                    if g_pos > g_tot_max
                        f_cut = g_tot_max / g_pos
                        for k in 1:nf
                            gain_k[k] > 0.0 || continue
                            supply_cut += gain_k[k] * (1.0 - f_cut) * dt / sporo1
                            gain_k[k] *= f_cut
                        end
                    end
                end
            end

            for k in 1:nf
                if in_active && !wet_active
                    q_new = q_k[k] + gain_k[k]
                    dz = -(q_new - q_k[k]) * dt * inv_dx_sporo
                    state.zb[j, l] += dz
                    state.ae_dz[j] += dz / dt
                    _update_bed_mass!(pickup, j, k, dz, mass_per_m)
                    q_k[k] = q_new
                elseif wet_active
                    q_new = q_k[k] * exp(-dxj / L_dune)
                    dz = -(q_new - q_k[k]) * dt * inv_dx_sporo
                    state.zb[j, l] += dz
                    state.ae_dz[j] += dz / dt
                    _update_bed_mass!(pickup, j, k, dz, mass_per_m)
                    q_k[k] = q_new
                elseif in_dep && onshore
                    if cfg.deposition_shape == :exponential
                        eta = capture_efficiency(cfg.vegetation, j, state, l)
                        q_new = eta > 0.0 ? q_k[k] * exp(-eta * dxj / L_dune) : q_k[k]
                        dz = -(q_new - q_k[k]) * dt * inv_dx_sporo
                        state.zb[j, l] += dz
                        state.ae_dz[j] += dz / dt
                        _update_bed_mass!(pickup, j, k, dz, mass_per_m)
                        q_k[k] = q_new
                    end
                elseif below_runup && !onshore
                    q_new = q_k[k] * exp(-dxj / L_dune)
                    dz = -(q_new - q_k[k]) * dt * inv_dx_sporo
                    state.zb[j, l] += dz
                    state.ae_dz[j] += dz / dt
                    _update_bed_mass!(pickup, j, k, dz, mass_per_m)
                    q_k[k] = q_new
                else
                end
            end

            qtot = 0.0
            for k in 1:nf; qtot += q_k[k]; end
            state.qae[j] = qtot

            if (march_step == +1 && j == j_last) ||
               (march_step == -1 && j == j_last)
                break
            end
            j += march_step
        end

        q_residual = 0.0
        @inbounds for k in 1:nf
            q_residual += q_k[k]
            state.ae_export_k[k] += q_k[k] * dt / sporo1
        end
        residual_vol = q_residual * dt
        if onshore
            state.ae_loss_landward += residual_vol
        else
            state.ae_loss_seaward  += residual_vol
        end
        state.line_budget[4, l] += residual_vol / sporo1

        state.ae_supply_limited += supply_cut

        @inbounds for j in 1:jmax
            zh = _sed_floor(state, j, l)
            isfinite(zh) || continue
            if state.zb[j, l] < zh
                lift = zh - state.zb[j, l]
                state.hardbottom_injected += lift * state.dxc[j]
                lift > 1e-10 && (state.ae_floor_trips += 1)
                state.zb[j, l] = zh
            end
        end
    end
    return nothing
end

"""
    update_vegetation_density!(state, config, dt)

Evolve the aeolian vegetation cover over `dt` (s) when `dynamics_enabled`:
dρ/dt = (ρ_eq - ρ)/τ_growth − max(0, ae_dz)·k_burial, clamped to [0, 1].
"""
function update_vegetation_density!(state::CshoreState, config::CshoreConfig,
                                     dt::Float64)
    cfg = aeolian_kernel(config.user)
    cfg === nothing && return nothing
    veg = cfg.vegetation
    if veg isa DensityVegetation
        _update_density_vegetation!(state, veg, dt)
    elseif veg isa MultiSpeciesVegetation
        _update_multispecies_vegetation!(state, veg, dt)
    end
    return nothing
end

@inline function _update_density_vegetation!(state::CshoreState,
                                             veg::DensityVegetation, dt::Float64)
    veg.dynamics_enabled || return nothing
    inv_tau = 1.0 / max(veg.tau_growth, 1.0)
    ρ_eq_arr = isempty(veg.vegrho_eq) ? veg.vegrho : veg.vegrho_eq
    vr = state.ae_vegrho
    n = length(vr)
    @inbounds for j in 1:n
        ρ = vr[j]
        ρeq = j <= length(ρ_eq_arr) ? ρ_eq_arr[j] : ρ
        burial_rate = j <= length(state.ae_dz) ? max(0.0, state.ae_dz[j]) : 0.0
        dρdt = (ρeq - ρ) * inv_tau - burial_rate * veg.k_burial
        ρ_new = ρ + dρdt * dt
        vr[j] = clamp(ρ_new, 0.0, 1.0)
    end
    return nothing
end

"""
    _init_aeolian_vegetation!(state, config)

Copy the configured vegetation cover into the run state; the configuration is never modified.
"""
function _init_aeolian_vegetation!(state::CshoreState, config::CshoreConfig)
    has_aeolian(config.user) || return state
    k = aeolian_kernel(config.user)
    k === nothing && return state
    v = k.vegetation
    if v isa DensityVegetation
        state.ae_vegrho = copy(v.vegrho)
    elseif v isa MultiSpeciesVegetation
        state.ae_biomass = copy(v.biomass)
    end
    return state
end

@inline function _update_multispecies_vegetation!(state::CshoreState,
                                                  veg::MultiSpeciesVegetation,
                                                  dt::Float64)
    veg.dynamics_enabled || return nothing
    Bm = state.ae_biomass
    size(Bm) == size(veg.biomass) || return nothing
    nrows = size(Bm, 1)
    nspecies = size(Bm, 2)
    nspecies == length(veg.species) || return nothing
    @inbounds for s in 1:nspecies
        sp = veg.species[s]
        inv_tau_s = 1.0 / max(sp.tau_growth, 1.0)
        for j in 1:nrows
            B = Bm[j, s]
            B_eq = veg.biomass_eq[j, s]
            burial_rate = j <= length(state.ae_dz) ? max(0.0, state.ae_dz[j]) : 0.0
            dBdt = (B_eq - B) * inv_tau_s - burial_rate * sp.k_burial * B
            B_new = B + dBdt * dt
            B_max = 2.0 * max(B_eq, 0.0)
            Bm[j, s] = clamp(B_new, 0.0, B_max)
        end
    end
    return nothing
end

"""
    _apply_triangular_deposit!(state, cfg, l, j_seaward, dt, sporo1,
                                          q_k, jmax, pickup; rho_s)

One-shot dune deposition: a triangle of length `dune_decay_length` from the seaward face of cell
`j_seaward`, rescaled to the incoming bed volume. Deposits past `jmax` go to `ae_loss_landward`.
"""
function _apply_triangular_deposit!(state::CshoreState, cfg::AeolianConfig,
                                               l::Int, j_seaward::Int, dt::Float64,
                                               sporo1::Float64, q_k::Vector{Float64},
                                               jmax::Int, pickup::Matrix{Float64};
                                               rho_s::Float64 = 2650.0)
    nf = length(q_k)
    Q_in_total = sum(q_k)
    Q_in_total > 0 || return nothing
    frac_share = q_k ./ Q_in_total
    mass_per_m = sporo1 * rho_s
    L_dep = cfg.dune_decay_length
    xpk = cfg.deposition_shape == :right_triangle ? 0.0 : (L_dep / 3.0)
    bed_vol_per_m = Q_in_total * dt / sporo1
    h_peak = 2.0 * bed_vol_per_m / L_dep
    x_edge = state.xb[j_seaward] - 0.5 * state.dxc[j_seaward]
    cells = Int[]; xc = Float64[]; h = Float64[]
    j = j_seaward
    while j <= jmax
        xl = state.xb[j] - x_edge
        xl >= L_dep && break
        push!(cells, j); push!(xc, state.xb[j])
        push!(h, xl <= xpk ? (xpk > 0 ? h_peak / xpk * xl : h_peak) :
                             h_peak * (L_dep - xl) / (L_dep - xpk))
        j += 1
    end
    if isempty(cells)
        push!(cells, j_seaward); push!(xc, state.xb[j_seaward]); push!(h, 1.0)
    end
    w = [state.dxc[c] for c in cells]
    if cfg.deposition_shape == :gaussian && cfg.gaussian_smooth_sigma > 0
        s2 = 2.0 * cfg.gaussian_smooth_sigma^2
        hs = similar(h)
        for i in eachindex(h)
            num = 0.0; den = 0.0
            for m in eachindex(h)
                g = exp(-(xc[i] - xc[m])^2 / s2) * w[m]
                num += g * h[m]; den += g
            end
            hs[i] = den > 0 ? num / den : h[i]
        end
        h = hs
    end
    x_end = state.xb[jmax] + 0.5 * state.dxc[jmax] - x_edge
    frac_beyond = x_end >= L_dep ? 0.0 :
        (x_end <= xpk ? 1.0 - x_end^2 / (xpk * L_dep) :
                        (L_dep - x_end)^2 / (L_dep * (L_dep - xpk)))
    frac_beyond = clamp(frac_beyond, 0.0, 1.0)
    area = sum(h .* w)
    area > 0 || return nothing
    h .*= (1.0 - frac_beyond) * bed_vol_per_m / area
    for (i, c) in enumerate(cells)
        hi = h[i]
        hi <= 0 && continue
        @inbounds state.zb[c, l] += hi
        @inbounds state.ae_dz[c] += hi / dt
        @inbounds for k in 1:nf
            _update_bed_mass!(pickup, c, k, hi * frac_share[k], mass_per_m)
        end
    end
    if frac_beyond > 0
        state.ae_loss_landward += frac_beyond * bed_vol_per_m * sporo1
        state.line_budget[4, l] += frac_beyond * bed_vol_per_m
        @inbounds for k in 1:nf
            state.ae_export_k[k] += frac_beyond * bed_vol_per_m * frac_share[k]
        end
    end
    fill!(q_k, 0.0)
    return nothing
end

"""
    _gaussian_smooth_mass_conserving(h, sigma, dx) -> Vector

Gaussian smoothing (σ = `sigma` m, truncated at ±3σ) rescaled to conserve the total.
"""
function _gaussian_smooth_mass_conserving(h::Vector{Float64},
                                          sigma::Float64, dx::Float64)
    n = length(h)
    sigma > 0 || return h
    half_w = max(1, ceil(Int, 3 * sigma / dx))
    inv2sig2 = 1.0 / (2 * sigma * sigma)
    kernel = Float64[exp(-((i * dx)^2) * inv2sig2) for i in -half_w:half_w]
    ksum = sum(kernel)
    kernel ./= ksum

    area_in = sum(h)

    out = zeros(Float64, n)
    @inbounds for i in 1:n
        s = 0.0
        for k in -half_w:half_w
            ji = i + k
            if 1 <= ji <= n
                s += kernel[k + half_w + 1] * h[ji]
            end
        end
        out[i] = s
    end

    area_out = sum(out)
    if area_out > 1e-15
        out .*= area_in / area_out
    end
    return out
end

"""
    _aeolian_runup_node(state, config, l, swl) -> Int

Seaward index of the dry beach (0 if none): from `state.jdry`, or `state.jswl[l]` when
`swash_zone = false` (FORTRAN IOVER=0), raised by `runup_buffer`.
"""
function _aeolian_runup_node(state::CshoreState, config::CshoreConfig,
                              l::Int, swl::Float64)
    cfg = aeolian_kernel(config.user)
    cfg === nothing && return 0
    jmax = state.jmax[l]

    j_src = if config.user.solver.swash_zone && state.jdry > 0 && state.jdry <= jmax
        state.jdry
    elseif state.jswl[l] > 0 && state.jswl[l] <= jmax
        state.jswl[l]
    else
        return 0
    end
    @inbounds while j_src <= jmax && state.zb[j_src, l] <= swl
        j_src += 1
    end
    j_src > jmax && return 0

    if cfg.runup_buffer <= 0
        return j_src
    end
    z_target = state.zb[j_src, l] + cfg.runup_buffer
    @inbounds for j in j_src:jmax
        if state.zb[j, l] >= z_target
            return j
        end
    end
    return jmax
end

"""
    _update_bed_mass!(pickup, j, k, dz_k, mass_per_m)

Book a bed change `dz_k` (m, positive = deposition) into `pickup` (kg/m², erosion positive).
"""
@inline function _update_bed_mass!(pickup::Matrix{Float64}, j::Int, k::Int,
                                   dz_k::Float64, mass_per_m::Float64)
    pickup[j, k] -= dz_k * mass_per_m
    return nothing
end

"Linear interpolation in time."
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
