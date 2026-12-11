# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    kroy_shear_perturbation(x::Vector, zb::Vector; alpha=3.0, beta=0.2,
                             clamp_floor=0.1) -> Vector

τ/τ₀ at each cell of an equispaced grid. `alpha`: amplitude; `beta`: weight of the local-slope
term; `clamp_floor`: minimum τ/τ₀ (DUNA defaults).
"""
function kroy_shear_perturbation(x::Vector{Float64}, zb::Vector{Float64};
                                  alpha::Float64 = 3.0,
                                  beta::Float64 = 0.2,
                                  clamp_floor::Float64 = 0.1,
                                  solver::Symbol = :direct)
    solver in (:direct, :fft) || throw(ArgumentError(
        "kroy_shear_perturbation: solver must be :direct or :fft, got :$solver"))
    n = length(x)
    n == length(zb) || throw(DimensionMismatch(
        "x and zb must have the same length (got $n vs $(length(zb)))"))
    n < 3 && return ones(Float64, n)
    dx = x[2] - x[1]
    dx > 0 || throw(ArgumentError("x must be ascending and equispaced (got dx=$dx)"))

    dzdx = Vector{Float64}(undef, n)
    @inbounds begin
        dzdx[1] = (zb[2] - zb[1]) / dx
        for i in 2:(n - 1)
            dzdx[i] = (zb[i + 1] - zb[i - 1]) / (2 * dx)
        end
        dzdx[n] = (zb[n] - zb[n - 1]) / dx
    end

    Hdz = solver == :direct ?
        _hilbert_direct(dzdx) :
        _hilbert_fft(dzdx)

    tau_ratio = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        tau_ratio[i] = max(clamp_floor, 1.0 + alpha * (Hdz[i] + beta * dzdx[i]))
    end
    return tau_ratio
end

"""
    _hilbert_direct(f) -> Vector

Discrete Hilbert transform, `H[f](x_i) ≈ (1/π) Σ_{j ≠ i} f(x_j) / (i − j)`.
"""
function _hilbert_direct(f::Vector{Float64})
    n = length(f)
    n > _HILBERT_DIRECT_MAX && return _hilbert_direct_conv(f)
    inv_pi = 1.0 / π
    out = zeros(Float64, n)
    src = Int[]
    @inbounds for j in 1:n
        f[j] != 0.0 && push!(src, j)
    end
    @inbounds for i in 1:n
        s = 0.0
        for j in src
            i == j && continue
            s += f[j] / (i - j)
        end
        out[i] = inv_pi * s
    end
    return out
end

const _HILBERT_DIRECT_MAX = 512

function _hilbert_direct_conv(f::Vector{Float64})
    n = length(f)
    N = nextpow(2, 2 * n)
    a = zeros(Float64, N); b = zeros(Float64, N)
    @inbounds for i in 1:n; a[i] = f[i]; end
    @inbounds for m in 1:(n - 1)
        b[1 + m] = 1.0 / m
        b[N + 1 - m] = -1.0 / m
    end
    c = FFTW.irfft(FFTW.rfft(a) .* FFTW.rfft(b), N)
    return c[1:n] ./ π
end

"""
    _hilbert_fft(f) -> Vector

Discrete Hilbert transform by FFT (`−i · sign(k)`) of the even-reflected field.
"""
function _hilbert_fft(f::Vector{Float64})
    n = length(f)
    n < 4 && return _hilbert_direct(f)

    g = vcat(f, reverse(f))
    N = length(g)

    F = FFTW.rfft(g)
    F[1] = 0.0 + 0.0im
    @inbounds for k in 2:length(F)
        F[k] = -im * F[k]
    end
    g_h = FFTW.irfft(F, N)
    return g_h[1:n]
end

"""
    aeolis_kroy_alpha_beta(L, z0; karman=0.4) -> (α, β)

Self-consistent `(α, β)` of Kroy et al. (2002) from a length scale `L` (m) and roughness `z0` (m).
"""
function aeolis_kroy_alpha_beta(L::Float64, z0::Float64; karman::Float64 = 0.4)
    L > 0 && z0 > 0 || throw(ArgumentError(
        "L and z0 must be > 0 (got L=$L, z0=$z0)"))
    γ_em = 0.5772156649015329
    Φ = L / z0
    log_Φ = log(Φ)
    rhs = 2 * karman * karman * Φ

    φ = max(rhs / log_Φ, 2.0)
    for _ in 1:80
        lp = log(φ)
        f  = φ - rhs / lp
        f′ = 1.0 + rhs / (φ * lp * lp)
        Δ  = f / f′
        φ_new = φ - Δ
        if !isfinite(φ_new) || φ_new <= 1.0
            φ_new = 0.5 * (φ + 1.001)
        end
        if abs(φ_new - φ) < 1e-10 * abs(φ_new)
            φ = φ_new; break
        end
        φ = φ_new
    end

    log_φ = log(φ)
    fact = 1.0 + log_φ + 2.0 * log(0.5π) + 4.0 * γ_em
    α = ( log(Φ * Φ / log_Φ) )^2 / (2 * log_φ^3) * fact
    β = π / fact
    return α, β
end

"""
    gaussian_smooth_mass_conserving(h, sigma, dx) -> Vector

Gaussian smoothing (σ = `sigma` m, truncated at ±3σ) rescaled to conserve the total. Returns a copy.
"""
function gaussian_smooth_mass_conserving(h::Vector{Float64}, sigma::Float64,
                                          dx::Float64)
    n = length(h)
    sigma > 0 || return copy(h)
    half_w = max(1, ceil(Int, 3 * sigma / dx))
    inv2sig2 = 1.0 / (2 * sigma * sigma)
    kernel = Float64[exp(-((i * dx)^2) * inv2sig2) for i in -half_w:half_w]
    kernel ./= sum(kernel)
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
    area_in  = sum(h)
    area_out = sum(out)
    if area_out > 1e-15
        out .*= area_in / area_out
    end
    return out
end

"""
    lee_separation_mask(x::Vector, zb::Vector; slope=0.4,
                        min_brink_drop=0.0) -> Vector{Bool}

Cells below a plane of slope `slope` projected downwind from each brink (local crest) whose bed
drops at least `min_brink_drop` (m) within 5 cells downwind.
"""
function lee_separation_mask(x::Vector{Float64}, zb::Vector{Float64};
                              slope::Float64 = 0.4,
                              min_brink_drop::Float64 = 0.0,
                              wind_direction::Symbol = :onshore)
    n = length(x)
    mask = falses(n)
    n < 3 && return mask
    dx = x[2] - x[1]
    look = max(1, ceil(Int, 5))
    zmin_after = similar(zb); zmin_before = similar(zb)
    zmin_after[n] = zb[n]
    @inbounds for j in (n - 1):-1:1; zmin_after[j] = min(zb[j], zmin_after[j + 1]); end
    zmin_before[1] = zb[1]
    @inbounds for j in 2:n; zmin_before[j] = min(zb[j], zmin_before[j - 1]); end

    if wind_direction == :onshore
        @inbounds for i in 2:(n - 1)
            rising_seaward = zb[i] > zb[i - 1]
            falling_landward = zb[i] > zb[min(i + 1, n)]
            if !(rising_seaward && falling_landward); continue; end
            j_end = min(n, i + look)
            if zb[i] - zb[j_end] < min_brink_drop; continue; end
            zb_brink = zb[i]
            x_brink  = x[i]
            inside = false
            for j in (i + 1):n
                z_lee = zb_brink - slope * (x[j] - x_brink)
                if zb[j] < z_lee
                    mask[j] = true; inside = true
                elseif inside
                    break
                elseif z_lee < zmin_after[j]
                    break
                end
            end
        end
    else
        @inbounds for i in 2:(n - 1)
            rising_landward = zb[i] > zb[min(i + 1, n)]
            falling_seaward = zb[i] > zb[max(i - 1, 1)]
            if !(rising_landward && falling_seaward); continue; end
            j_end = max(1, i - look)
            if zb[i] - zb[j_end] < min_brink_drop; continue; end
            zb_brink = zb[i]
            x_brink  = x[i]
            inside = false
            for j in (i - 1):-1:1
                z_lee = zb_brink - slope * (x_brink - x[j])
                if zb[j] < z_lee
                    mask[j] = true; inside = true
                elseif inside
                    break
                elseif z_lee < zmin_before[j]
                    break
                end
            end
        end
    end
    return mask
end

"""
    apply_wet_mask!(zb_eff::Vector, swl::Float64)

Raise every cell below `swl` to `swl`, in place.
"""
function apply_wet_mask!(zb_eff::Vector{Float64}, swl::Float64)
    @inbounds for i in eachindex(zb_eff)
        if zb_eff[i] < swl
            zb_eff[i] = swl
        end
    end
    return zb_eff
end

"""
    compute_wind_shear!(state, config, l, swl) -> nothing

Set `state.tau_perturbation` (τ/τ₀; 1 when wind shear is off) and `state.lee_zone` for line `l`.
"""
function compute_wind_shear!(state::CshoreState, config::CshoreConfig,
                              l::Int, swl::Float64;
                              wind_direction::Symbol = :onshore)
    jmax = state.jmax[l]

    @inbounds for j in 1:jmax
        state.tau_perturbation[j] = 1.0
        state.lee_zone[j] = false
    end

    has_windshear(config.user) || return nothing
    cfg_ws = windshear(config.user)
    cfg_ws === nothing && return nothing

    x = view(state.xb, 1:jmax)
    zb_eff = Vector{Float64}(undef, jmax)
    @inbounds for j in 1:jmax
        zb_eff[j] = state.zb[j, l]
    end
    if cfg_ws.mask_bathymetry
        apply_wet_mask!(zb_eff, swl)
    end

    α, β = if cfg_ws.shear_method == :aeolis_kroy
        nf = nfractions(multifraction(config.user))
        d50_local = if nf > 0
            d_k_sum = 0.0
            w_sum   = 0.0
            for k in 1:nf
                w = sum(view(state.active_frac, 1:jmax, k)) / max(jmax, 1)
                d_k_sum += w * config.user.initial.composition.grain_sizes[k]
                w_sum   += w
            end
            w_sum > 0 ? d_k_sum / w_sum : sediment(config.user).d50
        else
            sediment(config.user).d50
        end
        z0 = max(2.0 / 30.0 * d50_local, 1e-6)
        α_ae, β_ae = aeolis_kroy_alpha_beta(cfg_ws.aeolis_length_scale, z0)
        α_ae, β_ae
    else
        cfg_ws.kroy_alpha, cfg_ws.kroy_beta
    end

    tele = is_telescoping(config.grid)
    xs_solve, zs_solve, zr_solve = if tele
        h_aux = config.grid.dx_fine
        xa = collect(x[1]:h_aux:x[end])
        xa[end] < x[end] - 1e-9 && push!(xa, xa[end] + h_aux)
        xn = collect(x)
        zr = Vector{Float64}(undef, jmax)
        @inbounds for j in 1:jmax; zr[j] = state.zb[j, l]; end
        (xa, [interp1(xn, zb_eff, xi) for xi in xa], [interp1(xn, zr, xi) for xi in xa])
    else
        (collect(x), zb_eff, nothing)
    end

    offshore = wind_direction === :offshore
    tau = if offshore
        xr = xs_solve[1] .+ (xs_solve[end] .- reverse(xs_solve))
        reverse(kroy_shear_perturbation(xr, reverse(zs_solve);
                                        alpha = α, beta = β,
                                        clamp_floor = cfg_ws.tau_clamp_floor,
                                        solver = cfg_ws.kroy_solver))
    else
        kroy_shear_perturbation(xs_solve, zs_solve;
                                alpha = α, beta = β,
                                clamp_floor = cfg_ws.tau_clamp_floor,
                                solver = cfg_ws.kroy_solver)
    end

    if cfg_ws.tau_smooth_sigma > 0
        dx = xs_solve[2] - xs_solve[1]
        tau = gaussian_smooth_mass_conserving(tau, cfg_ws.tau_smooth_sigma, dx)
        @inbounds for j in 1:length(tau)
            tau[j] = max(tau[j], cfg_ws.tau_clamp_floor)
        end
    end

    if tele
        @inbounds for j in 1:jmax
            state.tau_perturbation[j] = interp1(xs_solve, tau, x[j])
        end
    else
        @inbounds for j in 1:jmax
            state.tau_perturbation[j] = tau[j]
        end
    end

    mask = if tele
        ma = lee_separation_mask(xs_solve, zr_solve;
                                 slope = cfg_ws.lee_slope,
                                 min_brink_drop = cfg_ws.min_brink_drop,
                                 wind_direction = wind_direction)
        h_aux = xs_solve[2] - xs_solve[1]
        [ma[clamp(round(Int, (x[j] - xs_solve[1]) / h_aux) + 1, 1, length(ma))] for j in 1:jmax]
    else
        zb_real = Vector{Float64}(undef, jmax)
        @inbounds for j in 1:jmax
            zb_real[j] = state.zb[j, l]
        end
        lee_separation_mask(collect(x), zb_real;
                            slope = cfg_ws.lee_slope,
                            min_brink_drop = cfg_ws.min_brink_drop,
                            wind_direction = wind_direction)
    end
    @inbounds for j in 1:jmax
        state.lee_zone[j] = mask[j]
        if mask[j]
            state.tau_perturbation[j] = 0.0
        end
    end
    return nothing
end
