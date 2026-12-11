# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    DerivedConstants

Diagnostic scalars from `compute_derived_constants!`.
"""
Base.@kwdef struct DerivedConstants
    wkpo::Float64
    sqrg1_pi::Float64
    sqrg2_pi::Float64
    alpha::Float64 = 0.0
    beta1::Float64 = 0.0
    beta2::Float64 = 0.0
    alsta::Float64 = 0.0
    besta1::Float64 = 0.0
    besta2::Float64 = 0.0
    alsta2::Float64 = 0.0
    be2::Float64 = 0.0
    be4::Float64 = 0.0
    wpm::Float64 = 0.0
    awd::Float64 = 0.0
    wdn::Float64 = 0.0
    ewd::Float64 = 0.0
    cwd::Float64 = 0.0
    aqwd::Float64 = 0.0
    bwd::Float64 = 0.0
    agwd::Float64 = 0.0
    auwd::Float64 = 0.0
end

"""
    compute_derived_constants!(state, config) -> DerivedConstants

Sets `state.rbzero` and `state.slpot`; returns the porous-flow and swash-zone
constants as a diagnostic.
"""
function compute_derived_constants!(state::CshoreState, config::CshoreConfig)
    state.rbzero = config.user.solver.roller_beta
    tp0 = first(config.user.forcing.tp)
    tp0 > 0 || throw(ArgumentError("First boundary period must be > 0, got $tp0"))
    wkpo = (2 * pif() / tp0)^2 / GRAV

    dc_kwargs = Dict{Symbol,Float64}(
        :wkpo => wkpo,
        :sqrg1_pi => sqrt(2.0 / pif()),
        :sqrg2_pi => 2.0 * sqrt(2.0 / pif()),
    )

    if has_porous(config.user) || has_infiltration(config.user)
        p = porous(config.user)
        wnu = p === nothing ? 1.0e-6 : p.wnu
        A = 1000.0
        B = 5.0
        dump_p = if has_porous(config.user)
            p === nothing ? 0.4 : p.snp
        else
            1.0 - sediment(config.user).sporo1
        end
        dumd = if has_porous(config.user)
            p === nothing ? 0.05 : p.sdp
        else
            sediment(config.user).d50
        end
        C = 1.0 - dump_p
        α  = A * wnu * C^2 / (dump_p * dumd)^2
        β1 = B * C / dump_p^3 / dumd
        β2 = 7.5 * B * C / sqrt(2.0) / dump_p^2
        alsta  = α  / GRAV
        besta1 = β1 / GRAV
        besta2 = β2 / GRAV
        alsta2 = alsta * alsta
        be2    = 2.0 * besta1
        be4    = 2.0 * be2
        wpm    = (sqrt(alsta2 + be4) - alsta) / be2
        merge!(dc_kwargs, Dict(:alpha=>α, :beta1=>β1, :beta2=>β2, :alsta=>alsta,
                                :besta1=>besta1, :besta2=>besta2, :alsta2=>alsta2,
                                :be2=>be2, :be4=>be4, :wpm=>wpm))
    end

    begin
        awd = (is_morphodynamic(config.user) && !is_dike_mode(config.user)) && !has_porous(config.user) ? 1.6 : 2.0
        ewd = has_porous(config.user) ? 0.01 : 0.015
        cwd = 0.75 * sqrt(pif())
        aqwd = cwd * awd
        agwd = awd * awd
        auwd = 0.5 * sqrt(pif()) * awd
        bwd = (2.0 - 9.0 * pif() / 16.0) * agwd + 1.0
        merge!(dc_kwargs, Dict(:awd=>awd, :ewd=>ewd, :cwd=>cwd, :aqwd=>aqwd,
                                :agwd=>agwd, :auwd=>auwd, :bwd=>bwd))
        state.slpot = sediment(config.user).slpot
    end

    return DerivedConstants(; dc_kwargs...)
end

"""
    compute_bed_slope!(state, config, l)

Set `state.bslope[j, l]`, positive where the bed rises shoreward (central
differences, one-sided at the boundaries). BOTTOM's bed before the floor clamp
(`state.bottom_zb`) sets it until the bed moves; a fixed bed keeps it (cshore.f
recomputes BSLOPE only when IPROFL >= 1).
"""
function compute_bed_slope!(state::CshoreState, config::CshoreConfig, l::Int; consume::Bool = true)
    dxf = state.dxf
    n = state.jmax[l]
    zb = @view state.zb[:, l]
    if !isempty(state.bottom_zb[l])
        zb = state.bottom_zb[l]
        consume && is_morphodynamic(config.user) && (state.bottom_zb[l] = Float64[])
    end
    @inbounds begin
        state.bslope[1, l] = (zb[2] - zb[1]) / dxf[1]
        for j in 2:n-1
            state.bslope[j, l] = (zb[j+1] - zb[j-1]) / (dxf[j-1] + dxf[j])
        end
        state.bslope[n, l] = (zb[n] - zb[n-1]) / dxf[n-1]
    end
    return state
end


"""
    mix_longshore_current!(state, config, l)

Re-solve the longshore current over nodes 1..jr with lateral mixing,
nu_t = M h (g dbsta)^(1/3) + 1e-3 (Battjes 1975); friction linearised with
`gby_from_vsigt`. Updates `state.vmean` and `state.vsta`.
"""
function mix_longshore_current!(state::CshoreState, config::CshoreConfig, l::Int)
    M = config.user.hydro.longshore_mixing_M
    M > 0.0 || return nothing
    n = state.jr
    n < 6 && return nothing
    V = [state.vmean[i] for i in 1:n]
    nu = Vector{Float64}(undef, n); r = Vector{Float64}(undef, n); hh = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        h = max(state.h[i], 1e-3); hh[i] = h
        nu[i] = M * h * cbrt(max(GRAV * state.dbsta[i], 0.0)) + 1e-3
    end
    a = zeros(n); b = zeros(n); c = zeros(n); d = zeros(n); Vn = similar(V)
    for it in 1:6
        @inbounds for i in 1:n
            sigt = state.sigsta[i] * state.cp[i]
            k = state.fb2[i, l] * (state.cp[i]^2 / GRAV) * state.sigsta[i]^2
            if sigt > 1e-6 && k > 0.0
                vs = V[i] / sigt
                gby = abs(vs) > 1e-8 ? gby_from_vsigt(state.ctheta[i], state.stheta[i], vs) : 0.0
                r[i] = abs(vs) > 1e-8 ? max(k * gby / V[i], 1e-8) : k * sqrg1() * (1.0 + state.stheta[i]^2) / sigt
            else
                r[i] = 1.0
            end
        end
        @inbounds for i in 1:n
            dxw = i > 1 ? state.dxf[i-1] : state.dxf[1]; dxe = i < n ? state.dxf[i] : state.dxf[n-1]
            dxc = 0.5 * (dxw + dxe)
            kw = i > 1 ? 0.5 * (nu[i-1] * hh[i-1] + nu[i] * hh[i]) / dxw / dxc / GRAV : 0.0
            ke = i < n ? 0.5 * (nu[i+1] * hh[i+1] + nu[i] * hh[i]) / dxe / dxc / GRAV : 0.0
            a[i] = kw; c[i] = ke; b[i] = -(kw + ke) - r[i]; d[i] = -state.tbysta[i]
        end
        b[1] += a[1]; a[1] = 0.0
        a[n] = 0.0; c[n] = 0.0; b[n] = 1.0; d[n] = 0.0
        @inbounds for i in 2:n
            w = a[i] / b[i-1]; b[i] -= w * c[i-1]; d[i] -= w * d[i-1]
        end
        Vn[n] = d[n] / b[n]
        @inbounds for i in n-1:-1:1
            Vn[i] = (d[i] - c[i] * Vn[i+1]) / b[i]
        end
        conv = maximum(abs.(Vn .- V)) < 1e-3
        V .= 0.5 .* V .+ 0.5 .* Vn
        conv && break
    end
    @inbounds for i in 1:n
        state.vmean[i] = V[i]
        sigt = state.sigsta[i] * state.cp[i]
        state.vsta[i] = sigt > 1e-6 ? V[i] / sigt : 0.0
    end
    return nothing
end
