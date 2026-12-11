# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    initialize_thermal_state(thconfig, state; swl_init = 0.0) -> ThermalState

Allocate the `ThermalState`. Call after `apply_initial_bathymetry!`. `T_init_profile` applies
to nodes above the initial still-water level `swl_init` (`config.boundary.swlbc[1]`).
"""
function initialize_thermal_state(thconfig::ThermalConfig, state::CshoreState; swl_init::Float64 = 0.0)
    dz = thconfig.dz
    nn = length(state.xb)

    nz_node = Vector{Int}(undef, nn)
    if isfinite(thconfig.z_bottom)
        @inbounds for j in 1:nn
            col_depth = state.zb[j, 1] - thconfig.z_bottom
            nz_node[j] = max(1, isfinite(col_depth) ? ceil(Int, col_depth / dz) : thconfig.nz)
        end
    else
        fill!(nz_node, thconfig.nz)
    end
    nz_max = maximum(nz_node)

    T = fill(thconfig.T_init, nz_max, nn)
    init_ice = thconfig.T_init < 0.0 ? 1.0 : 0.0
    ice_frac = fill(init_ice, nz_max, nn)

    prof = thconfig.T_init_profile
    if !isempty(prof)
        prof_depths = Float64[p[1] for p in prof]
        prof_temps  = Float64[p[2] for p in prof]

        @inbounds for j in 1:nn
            nz_j = nz_node[j]
            if state.zb[j, 1] > swl_init
                for iz in 1:nz_j
                    z = (iz - 0.5) * dz
                    if z <= prof_depths[1]
                        T[iz, j] = prof_temps[1]
                    elseif z >= prof_depths[end]
                        T[iz, j] = prof_temps[end]
                    else
                        for k in 1:length(prof_depths)-1
                            if prof_depths[k] <= z <= prof_depths[k+1]
                                frac = (z - prof_depths[k]) / (prof_depths[k+1] - prof_depths[k])
                                T[iz, j] = prof_temps[k] + frac * (prof_temps[k+1] - prof_temps[k])
                                break
                            end
                        end
                    end
                    ice_frac[iz, j] = T[iz, j] < 0.0 ? 1.0 : 0.0
                end
            end
        end
    end

    ALT = zeros(Float64, nn)
    z_top_last = copy(state.zb[:, 1])

    R_insulation = if !isempty(thconfig.R_insulation)
        length(thconfig.R_insulation) >= nn ?
            thconfig.R_insulation[1:nn] : vcat(thconfig.R_insulation, zeros(nn - length(thconfig.R_insulation)))
    else
        zeros(Float64, nn)
    end
    Q_thermosyphon = if !isempty(thconfig.Q_thermosyphon)
        length(thconfig.Q_thermosyphon) >= nn ?
            thconfig.Q_thermosyphon[1:nn] : vcat(thconfig.Q_thermosyphon, zeros(nn - length(thconfig.Q_thermosyphon)))
    else
        zeros(Float64, nn)
    end

    snow_depth = zeros(Float64, nn)
    R_sod_base = copy(R_insulation)

    zb_hard_init = copy(state.zb_hard[:, 1])
    deposit = zeros(Float64, nn)

    return ThermalState(T, ice_frac, ALT, nz_node, z_top_last, R_insulation, Q_thermosyphon,
                        snow_depth, R_sod_base, zb_hard_init, deposit)
end

const HYBRID_THERMOSYPHON_T = Ref(Inf)

"""
    _step_heat_column!(T, ice_frac, T_surface, thconfig, dt)

Advance one thermal column by `dt` s with surface temperature `T_surface` (°C) and lower BC
`thconfig.T_lower`. With no latent heat (`L·moisture_eff ≤ 0`) a cell's phase follows its temperature.
"""
function _step_heat_column!(T::AbstractVector{Float64},
                            ice_frac::AbstractVector{Float64},
                            T_surface::Float64,
                            thconfig::ThermalConfig,
                            dt::Float64,
                            moisture_eff::Float64=thconfig.moisture,
                            R_insul::Float64=0.0,
                            Q_thermo::Float64=0.0,
                            nz::Int=thconfig.nz)
    dz = thconfig.dz
    @inline function α_of(cell::Int)
        if T[cell] < 0 && ice_frac[cell] > 0.5
            return thconfig.k_frozen / thconfig.C_frozen
        else
            return thconfig.k_thawed / thconfig.C_thawed
        end
    end
    @inline function k_of(cell::Int)
        if T[cell] < 0 && ice_frac[cell] > 0.5
            return thconfig.k_frozen
        else
            return thconfig.k_thawed
        end
    end
    @inline function C_of(cell::Int)
        if T[cell] < 0 && ice_frac[cell] > 0.5
            return thconfig.C_frozen
        else
            return thconfig.C_thawed
        end
    end

    α_max = max(thconfig.k_frozen / thconfig.C_frozen,
                thconfig.k_thawed / thconfig.C_thawed)
    dt_cfl = thconfig.cfl_safety * dz * dz / α_max
    n_sub  = max(1, ceil(Int, dt / dt_cfl))
    dt_sub = dt / n_sub

    L_eff = thconfig.L * moisture_eff

    flux = Vector{Float64}(undef, nz + 1)
    kc = Vector{Float64}(undef, nz)
    Cc = Vector{Float64}(undef, nz)
    @inbounds for _ in 1:n_sub
        for i in 1:nz
            fz = T[i] < 0 && ice_frac[i] > 0.5
            kc[i] = fz ? thconfig.k_frozen : thconfig.k_thawed
            Cc[i] = fz ? thconfig.C_frozen : thconfig.C_thawed
        end
        k_top = k_of(1)
        flux[1] = -(T[1] - T_surface) / (0.5 * dz / k_top + R_insul)
        if Q_thermo > 0.0 && T_surface < T[1]
            Q_max = C_of(1) * (T[1] - T_surface) * dz / dt_sub
            flux[1] -= min(Q_thermo, Q_max)
        elseif Q_thermo > 0.0 && HYBRID_THERMOSYPHON_T[] < T[1]
            Q_max = C_of(1) * (T[1] - HYBRID_THERMOSYPHON_T[]) * dz / dt_sub
            flux[1] -= min(Q_thermo, Q_max)
        end
        for i in 2:nz
            k_face = 0.5 * (kc[i - 1] + kc[i])
            flux[i] = -k_face * (T[i] - T[i - 1]) / dz
        end
        k_bot = kc[nz]
        flux[nz + 1] = -k_bot * (thconfig.T_lower - T[nz]) / (0.5 * dz)

        for i in 1:nz
            C_i = Cc[i]
            dQ  = (flux[i] - flux[i + 1]) * dt_sub / dz
            ifr = ice_frac[i]
            Ti  = T[i]
            if L_eff <= 0.0
                Tn = Ti + dQ / C_i
                T[i] = Tn
                Tn != 0.0 && (ice_frac[i] = Tn < 0.0 ? 1.0 : 0.0)
                continue
            end

            is_mid    = 0.0 < ifr < 1.0
            is_frozen = ifr >= 1.0 && Ti <= 0.0
            is_thawed = ifr <= 0.0 && Ti >= 0.0
            if !is_mid && Ti == 0.0 && ifr == 1.0 && dQ > 0.0
                is_mid = true
            end
            if !is_mid && Ti == 0.0 && ifr == 0.0 && dQ < 0.0
                is_mid = true
            end

            if is_mid
                d_ice = -dQ / L_eff
                new_ice = ifr + d_ice
                T[i] = 0.0
                if new_ice < 0.0
                    residual = -new_ice * L_eff
                    ice_frac[i] = 0.0
                    T[i] = residual / thconfig.C_thawed
                elseif new_ice > 1.0
                    residual = (new_ice - 1.0) * L_eff
                    ice_frac[i] = 1.0
                    T[i] = -residual / thconfig.C_frozen
                else
                    ice_frac[i] = new_ice
                end
            elseif is_frozen
                dT_proposed = dQ / C_i
                if Ti + dT_proposed > 0.0 && dQ > 0.0
                    used     = (-Ti) * C_i
                    leftover = dQ - used
                    if leftover > L_eff
                        ice_frac[i] = 0.0
                        T[i] = (leftover - L_eff) / thconfig.C_thawed
                    else
                        T[i] = 0.0
                        ice_frac[i] = clamp(1.0 - leftover / L_eff, 0.0, 1.0)
                    end
                else
                    T[i] = Ti + dT_proposed
                end
            elseif is_thawed
                dT_proposed = dQ / C_i
                if Ti + dT_proposed < 0.0 && dQ < 0.0
                    used     = (-Ti) * C_i
                    leftover = dQ - used
                    if -leftover > L_eff
                        ice_frac[i] = 1.0
                        T[i] = (leftover + L_eff) / thconfig.C_frozen
                    else
                        T[i] = 0.0
                        ice_frac[i] = clamp(-leftover / L_eff, 0.0, 1.0)
                    end
                else
                    T[i] = Ti + dT_proposed
                end
            else
                T[i] = Ti + dQ / C_i
            end
        end
    end
    return nothing
end

"""
    _shift_column_down!(T, ice_frac, n_shift, thconfig, nz, T_fresh)

Shift the column down `n_shift` cells to follow accretion; the new top cells are unfrozen at
`max(T_fresh, 0)` (below 0 °C they freeze by giving up their latent heat), so the thaw front
keeps its absolute elevation.
"""
function _shift_column_down!(T::AbstractVector{Float64},
                             ice_frac::AbstractVector{Float64},
                             n_shift::Int, thconfig::ThermalConfig,
                             nz::Int, T_fresh::Float64)
    n_shift = min(max(n_shift, 0), nz)
    n_shift == 0 && return nothing
    @inbounds for i in nz:-1:(n_shift + 1)
        T[i] = T[i - n_shift]
        ice_frac[i] = ice_frac[i - n_shift]
    end
    T_new = max(T_fresh, 0.0)
    @inbounds for i in 1:n_shift
        T[i] = T_new
        ice_frac[i] = 0.0
    end
    return nothing
end

"""
    _shift_column_up!(T, ice_frac, n_shift, thconfig)

Shift the column up `n_shift` cells to follow erosion; the bottom cells are filled at `T_lower`,
frozen unless `T_lower > 0`.
"""
function _shift_column_up!(T::AbstractVector{Float64},
                            ice_frac::AbstractVector{Float64},
                            n_shift::Int, thconfig::ThermalConfig,
                            nz::Int=thconfig.nz)
    n_shift = min(max(n_shift, 0), nz)
    n_shift == 0 && return nothing
    @inbounds for i in 1:(nz - n_shift)
        T[i] = T[i + n_shift]
        ice_frac[i] = ice_frac[i + n_shift]
    end
    ice_low = thconfig.T_lower > 0.0 ? 0.0 : 1.0
    @inbounds for i in (nz - n_shift + 1):nz
        T[i] = thconfig.T_lower
        ice_frac[i] = ice_low
    end
    return nothing
end

"""
    _column_alt(T, ice_frac, thconfig) -> Float64

Active-layer thickness (m): unfrozen thickness `(1 - ice_frac) dz` summed from the surface through
the first cell with `ice_frac ≥ 0.5`.
"""
function _column_alt(T::AbstractVector{Float64},
                     ice_frac::AbstractVector{Float64},
                     thconfig::ThermalConfig,
                     nz::Int=thconfig.nz)
    alt = 0.0
    @inbounds for i in 1:nz
        alt += (1.0 - clamp(ice_frac[i], 0.0, 1.0)) * thconfig.dz
        ice_frac[i] >= 0.5 && break
    end
    return alt
end

"""
    update_snow!(thstate, snow_config, state, config, T_air, dt, l=1;
                 prescribed_depth=NaN)

Update snow depth (`prescribed_depth` as given if it is not NaN, else degree-day up to `max_depth`) and set
`R_insulation = R_sod_base + snow_depth / k_snow`. No snow on submerged nodes; swash scales it by `1 - pwet`.
"""
function update_snow!(thstate::ThermalState, snow_config::SnowConfig,
                      state::CshoreState, config::CshoreConfig,
                      T_air::Float64, dt::Float64, l::Int=1;
                      prescribed_depth::Float64=NaN)
    jmax = state.jmax[l]
    swl = config.boundary.swlbc[max(1, state.itime)]
    dt_hours = dt / 3600.0
    k_snow = snow_config.k_snow
    use_pwet = config.user.solver.swash_zone && (state.jdry > 0) && (state.jwd > 0)

    @inbounds for j in 1:jmax
        zb_now = state.zb[j, l]

        if zb_now < swl
            thstate.snow_depth[j] = 0.0
        elseif !isnan(prescribed_depth)
            thstate.snow_depth[j] = prescribed_depth
        else
            sd = thstate.snow_depth[j]
            if T_air < 0.0
                sd += snow_config.accum_rate * dt_hours
            else
                sd -= snow_config.melt_rate * T_air * dt_hours
            end
            thstate.snow_depth[j] = clamp(sd, 0.0, snow_config.max_depth)
        end

        if use_pwet && j >= state.jwd && j <= state.jdry
            pw = clamp(state.pwet[j], 0.0, 1.0)
            thstate.snow_depth[j] *= (1.0 - pw)
        end

        thstate.R_insulation[j] = thstate.R_sod_base[j] +
                                   thstate.snow_depth[j] / k_snow
    end
    return nothing
end

"""
    update_thermal!(state, config, thconfig, thstate, T_air, T_water, dt, l=1)

One thermal step of `dt` s per BC window: shift each column to follow the bed, advance the heat
equation (`T_water` submerged, `T_air` exposed, blended by `pwet` in the swash), set `ALT` and `zb_hard`.
Submerged ground is saturated: its latent heat is that of `BedComposition.porosity` of water
(`Thermal.moisture` on exposed ground, blended by `pwet` in the swash).
"""
function update_thermal!(state::CshoreState, config::CshoreConfig,
                         thconfig::ThermalConfig, thstate::ThermalState,
                         T_air::Float64, T_water::Float64, dt::Float64,
                         l::Int=1)
    jmax = state.jmax[l]
    swl = config.boundary.swlbc[max(1, state.itime)]
    dz = thconfig.dz

    use_pwet = config.user.solver.swash_zone && (state.jdry > 0) && (state.jwd > 0)
    m_sat = config.user.initial.composition.porosity

    @inbounds for j in 1:jmax
        zb_now = state.zb[j, l]
        dz_change = thstate.z_top_last[j] - zb_now
        if dz_change > 0.0
            n_shift = isfinite(dz_change) ? floor(Int, dz_change / dz) : 0
            if n_shift > 0
                nz_j = thstate.nz_node[j]
                _shift_column_up!(view(thstate.T, :, j),
                                  view(thstate.ice_frac, :, j),
                                  n_shift, thconfig, nz_j)
                thstate.z_top_last[j] -= n_shift * dz
                thstate.deposit[j] = max(thstate.deposit[j] - n_shift * dz, 0.0)
            end
        elseif dz_change < 0.0
            n_accr = isfinite(dz_change) ? floor(Int, (-dz_change) / dz) : 0
            if n_accr > 0
                nz_j = thstate.nz_node[j]
                Tc = view(thstate.T, :, j)
                _shift_column_down!(Tc, view(thstate.ice_frac, :, j),
                                    n_accr, thconfig, nz_j, Tc[1])
                thstate.z_top_last[j] += n_accr * dz
                thstate.deposit[j] += n_accr * dz
            end
        end

        if use_pwet
            if j < state.jwd
                T_surface = T_water
                moisture_eff = m_sat
            elseif j <= state.jdry
                pw = clamp(state.pwet[j], 0.0, 1.0)
                T_surface = pw * T_water + (1.0 - pw) * T_air
                moisture_eff = pw * m_sat + (1.0 - pw) * thconfig.moisture
            else
                T_surface = zb_now < swl ? T_water : T_air
                moisture_eff = zb_now < swl ? m_sat : thconfig.moisture
            end
        else
            T_surface = zb_now < swl ? T_water : T_air
            moisture_eff = zb_now < swl ? m_sat : thconfig.moisture
        end

        Tcol = view(thstate.T, :, j)
        icol = view(thstate.ice_frac, :, j)
        R_j = thstate.R_insulation[j]
        Q_j = thstate.Q_thermosyphon[j]
        nz_j = thstate.nz_node[j]
        _step_heat_column!(Tcol, icol, T_surface, thconfig, dt, moisture_eff, R_j, Q_j, nz_j)
        alt_j = _column_alt(Tcol, icol, thconfig, nz_j)
        thstate.ALT[j] = alt_j
        dep = min(thstate.deposit[j], alt_j)
        thstate.deposit[j] = dep
        alt_eff = alt_j
        if thconfig.alt_lateral_max > 1.0
            sL = j > 1    ? abs(state.zb[j, l] - state.zb[j-1, l]) / state.dxf[j-1] : 0.0
            sR = j < jmax ? abs(state.zb[j+1, l] - state.zb[j, l]) / state.dxf[j]   : 0.0
            s = max(sL, sR)
            alt_eff = dep + (alt_j - dep) * min(sqrt(1.0 + s * s), thconfig.alt_lateral_max)
        end
        thermal_hard = min(thstate.z_top_last[j] - alt_eff, zb_now)
        state.zb_hard[j, l] = max(thermal_hard, thstate.zb_hard_init[j])
    end
    return nothing
end
