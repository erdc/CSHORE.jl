# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    step_groundwater!(state, config, wave, l, dt_window)

Advance the groundwater model by `dt_window` s on line `l`, updating `state.gw_eta` and `state.theta`.
"""
function step_groundwater!(state::CshoreState, config::CshoreConfig,
                           wave::WaveParams, l::Int, dt_window::Float64)
    groundwater_model(config.user) === nothing && return nothing

    gw     = groundwater_model(config.user)
    dxf    = state.dxf
    dxc    = state.dxc
    jmax_l = state.jmax[l]
    jswl   = state.jswl[l]
    jr     = state.jr
    jwd    = state.jwd
    jdry   = state.jdry

    j_bc = max(1, min(jswl, jr))
    eta_bc = wave.swl + state.wsetup[j_bc]

    if all(iszero, view(state.gw_eta, 1:jmax_l, l))
        @inbounds for j in 1:jmax_l
            state.gw_eta[j, l] = wave.swl + state.wsetup[min(j, jr)]
        end
    end

    q_infilt_rate = if gw.infiltration_rate !== nothing
        gw.infiltration_rate
    elseif has_infiltration(config.user)
        state.wpm_derived
    else
        0.0
    end

    t_now = state.time
    q_rain = if gw.rainfall_rate === nothing
        0.0
    elseif gw.rainfall_rate isa Float64
        gw.rainfall_rate
    else
        interp1(config.user.forcing.time, gw.rainfall_rate, t_now)
    end

    theta_rain_cfg = if gw.rainfall_wet_theta === nothing
        gw.theta_sat
    elseif gw.rainfall_wet_theta isa Float64
        gw.rainfall_wet_theta
    else
        interp1(config.user.forcing.time, gw.rainfall_wet_theta, t_now)
    end

    gw_source = zeros(Float64, jmax_l)

    if q_infilt_rate > 0.0 && jdry > jr && jwd > 0
        @inbounds for j in jwd:min(jdry, jmax_l)
            gw_source[j] = q_infilt_rate * max(state.pwet[j], 0.0)
        end
    end

    if q_rain > 0.0
        j_rain_start = max(j_bc + 1, jdry + 1)
        @inbounds for j in j_rain_start:jmax_l
            gw_source[j] += q_rain
        end
    end

    eta = view(state.gw_eta, :, l)

    eta_max_domain = j_bc < jmax_l ?
        maximum(view(eta, j_bc:jmax_l)) : eta[j_bc]
    T_max    = gw.K * max(gw.D + eta_max_domain, gw.D)
    dx_min   = minimum(view(dxf, 1:max(jmax_l - 1, 1)))
    dt_cfl   = gw.ne * dx_min^2 / (2.0 * T_max)
    dt_safe  = min(gw.dt_gw, dt_cfl * 0.95)
    n_sub    = max(1, ceil(Int, dt_window / dt_safe))
    dt_sub   = dt_window / n_sub

    if gw.dt_gw > dt_cfl * 1.05
        @warn "Groundwater: dt_gw=$(gw.dt_gw) s exceeds actual Boussinesq CFL " *
              "($(round(dt_cfl, sigdigits=3)) s for K=$(gw.K), ne=$(gw.ne), " *
              "D=$(gw.D), dx=$(dx_min), max_eta=$(round(eta_max_domain,digits=2)) m). " *
              "Auto-corrected to $(round(dt_sub,sigdigits=3)) s ($(n_sub) sub-steps)." maxlog=3
    end

    for _ in 1:n_sub
        _boussinesq_step!(eta, state.zb, l, j_bc, jmax_l, eta_bc, gw_source, gw,
                          dxf, dxc, dt_sub)
    end

    j_rain_start = max(j_bc + 1, jdry + 1)
    rain_active  = q_rain > 0.0

    @inbounds for j in 1:jmax_l
        if rain_active && j >= j_rain_start
            state.theta[j, l] = theta_rain_cfg
        else
            h_to_table = state.zb[j, l] - eta[j]
            state.theta[j, l] = _van_genuchten(h_to_table, gw)
        end
    end
    @inbounds for j in (jmax_l + 1):size(state.theta, 1)
        state.theta[j, l] = 0.0
    end

    return nothing
end

"""
    _boussinesq_step!(eta, zb, l, j_bc, jmax_l, eta_bc, gw_source, gw, dxf, dxc, dt)

One explicit step `dt` of the water table on j = j_bc+1 … jmax_l. Nodes j ≤ j_bc are held at
`eta_bc`; j = jmax_l is no-flux, or fixed at `gw.gw_eta_landward`.
"""
function _boussinesq_step!(eta::AbstractVector{Float64},
                           zb::AbstractMatrix{Float64}, l::Int,
                           j_bc::Int, jmax_l::Int,
                           eta_bc::Float64,
                           gw_source::Vector{Float64},
                           gw::GroundwaterConfig,
                           dxf::Vector{Float64}, dxc::Vector{Float64},
                           dt::Float64)
    K  = gw.K
    ne = gw.ne
    D  = gw.D
    ne_inv = 1.0 / ne
    dt_ne   = dt * ne_inv

    @inbounds for j in 1:j_bc
        eta[j] = eta_bc
    end

    if isfinite(gw.gw_eta_landward)
        eta[jmax_l] = gw.gw_eta_landward
    end

    n_domain = jmax_l - j_bc
    n_domain <= 0 && return nothing

    F_right = Vector{Float64}(undef, jmax_l)

    @inbounds for j in j_bc:(jmax_l - 1)
        T_half = K * max(D + 0.5 * (eta[j] + eta[j + 1]), 0.0)
        F_right[j] = T_half * (eta[j + 1] - eta[j]) / dxf[j]
    end

    @inbounds for j in (j_bc + 1):(jmax_l - 1)
        F_left  = F_right[j - 1]
        F_right_j = F_right[j]
        src_j   = j <= length(gw_source) ? gw_source[j] : 0.0
        eta[j] += (dt_ne / dxc[j]) * (F_right_j - F_left) + dt * src_j * ne_inv
        zb_j = zb[j, l]
        if zb_j >= eta_bc
            eta[j] = min(eta[j], zb_j)
        end
    end

    if !isfinite(gw.gw_eta_landward)
        j = jmax_l
        F_left = F_right[j - 1]
        src_j  = j <= length(gw_source) ? gw_source[j] : 0.0
        dt_ne_dx = dt_ne / dxc[j]
        eta[j] += dt_ne_dx * (0.0 - F_left) + dt * src_j * ne_inv
        zb_j = zb[j, l]
        if zb_j >= eta_bc
            eta[j] = min(eta[j], zb_j)
        end
    end

    return nothing
end

"""
    _van_genuchten(h, gw) -> θ

Van Genuchten (1980) moisture at height `h` (m) above the water table:
θ = θ_res + (θ_sat − θ_res) / [1 + (α h)ⁿ]ᵐ, m = 1 − 1/n; θ_sat for h ≤ 0.
"""
@inline function _van_genuchten(h::Float64, gw::GroundwaterConfig)::Float64
    h <= 0.0 && return gw.theta_sat
    m = 1.0 - 1.0 / gw.vg_n
    denom = (1.0 + (gw.vg_alpha * h)^gw.vg_n)^m
    return gw.theta_res + (gw.theta_sat - gw.theta_res) / denom
end
