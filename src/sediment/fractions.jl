# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    fall_velocity(d, config) -> Float64

Soulsby (1997) fall velocity (m/s) of diameter `d` (m), ν = 1e-6 m²/s. The
input D50 returns the input `sediment.wf` (cshore.f parity).
"""
function fall_velocity(d::Float64, config::CshoreConfig)
    if abs(d - sediment(config.user).d50) <= 1e-9 && sediment(config.user).wf > 0.0
        return sediment(config.user).wf
    end
    s  = sediment(config.user).sg
    ν  = 1.0e-6
    sgm1 = s - 1.0
    dstar = d * (sgm1 * GRAV / ν^2)^(1/3)
    if dstar < 1.0
        return sgm1 * GRAV * d^2 / (18 * ν)
    elseif dstar < 100.0
        return ν / d * (sqrt(10.36^2 + 1.049 * dstar^3) - 10.36)
    else
        return 1.05 * sqrt(sgm1 * GRAV * d)
    end
end

"""
    critical_shields(d, config) -> Float64

Critical Shields parameter of diameter `d` (m): `sediment.shield`, or with
`TransportOptions.size_dependent_shields` the Soulsby (1997) fit
θ_cr = 0.30/(1 + 1.2 d_*) + 0.055 (1 − exp(−0.020 d_*)).
"""
function critical_shields(d::Float64, config::CshoreConfig)
    if !config.user.bed.transport.size_dependent_shields
        return sediment(config.user).shield
    end
    s = sediment(config.user).sg
    ν = 1.0e-6
    dstar = d * ((s - 1) * GRAV / ν^2)^(1/3)
    return 0.30 / (1 + 1.2 * dstar) + 0.055 * (1 - exp(-0.020 * dstar))
end

"""
    hiding_multiplier(method, d_k, θcr_k, d_m, d_sm, F_s) -> Float64

Multiplier on the critical Shields `θcr_k` of class `d_k` in a mixture of
arithmetic mean `d_m`, geometric mean `d_sm` and sand fraction `F_s`.
`:egiazaroff`: Egiazaroff (1965) with the Ashida & Michiue (1972) branch below
d_k/d_m = 0.4. `:wilcock_crowe`: Wilcock & Crowe (2003).
"""
@inline function hiding_multiplier(method::Symbol, d_k::Float64, θcr_k::Float64,
                                   d_m::Float64, d_sm::Float64, F_s::Float64)
    if method === :egiazaroff
        r = d_k / d_m
        return r < 0.4 ? 0.85 / r : (log10(19.0) / log10(19.0 * r))^2
    elseif method === :wilcock_crowe
        rr = d_k / d_sm
        τrm = 0.021 + 0.015 * exp(-20.0 * F_s)
        b = 0.67 / (1.0 + exp(1.5 - rr))
        return τrm * rr^(b - 1.0) / θcr_k
    else
        throw(ArgumentError("hiding_method must be :egiazaroff or :wilcock_crowe, got $method"))
    end
end

"""
    _availability(state, mf, j, k) -> Float64

Share of fraction `k` the kernels see at node `j`: `active_frac`, or the initial composition when the active layer is empty.
"""
@inline function _availability(state::CshoreState, mf, j::Int, k::Int)
    a = state.active_frac[j, k]
    if a <= 0.0
        s = 0.0
        @inbounds for kk in 1:size(state.active_frac, 2); s += state.active_frac[j, kk]; end
        s <= 0.0 && return mf.initial_fractions[k]
    end
    return a
end

"""
    update_hiding!(state, config, jmax_l)

Fill `state.hiding[j, k]` from the active-layer composition (`TransportOptions.hiding_exposure`).
"""
function update_hiding!(state::CshoreState, config::CshoreConfig, jmax_l::Int)
    mf = multifraction(config.user)
    gs = config.user.initial.composition.grain_sizes
    nf = length(gs)
    method = config.user.bed.transport.hiding_method
    @inbounds for j in 1:jmax_l
        d_m = 0.0; lg = 0.0; F_s = 0.0; tot = 0.0
        for k in 1:nf
            a = _availability(state, mf, j, k)
            a > 0.0 || continue
            tot += a; d_m += a * gs[k]; lg += a * log(gs[k])
            gs[k] < GRAVEL_D && (F_s += a)
        end
        if tot <= 0.0
            for k in 1:nf; state.hiding[j, k] = 1.0; end
            continue
        end
        d_m /= tot; d_sm = exp(lg / tot); F_s /= tot
        for k in 1:nf
            state.hiding[j, k] = hiding_multiplier(method, gs[k], state.theta_cr_fractions[k], d_m, d_sm, F_s)
        end
    end
    return nothing
end

"""
    grainsize_tadapt(d, h, config) -> Float64

Suspended-sediment adaptation time h / w_s(d) × `tadapt_multiplier`, clipped to [5, 500] s.
"""
function grainsize_tadapt(d::Float64, h::Float64, config::CshoreConfig)
    ws = fall_velocity(d, config)
    t = h / (ws + 1e-10)
    t *= config.user.bed.transport.tadapt_multiplier
    return clamp(t, 5.0, 500.0)
end

"""
    surface_d50(state, config, j) -> Float64

Mass-weighted mean grain diameter of the surface layer at node `j`.
"""
function surface_d50(state::CshoreState, config::CshoreConfig, j::Int)
    nf = size(state.bed_mass, 3)
    nf == 0 && return sediment(config.user).d50
    total = 0.0
    weighted = 0.0
    @inbounds for k in 1:nf
        m = state.bed_mass[j, 1, k]
        total += m
        weighted += m * config.user.initial.composition.grain_sizes[k]
    end
    return total > 0 ? weighted / total : sediment(config.user).d50
end
