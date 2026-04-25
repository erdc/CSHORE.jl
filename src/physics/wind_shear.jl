#==============================================================================
wind_shear.jl — Wind-flow-over-topography shear-stress perturbation.

Spatially varies the friction velocity over a non-flat bed so the aeolian
kernel sees the right local u* — bigger over the dune crest (speed-up),
smaller in the lee shadow (separation), and unchanged in the wet zone
(masked out so submerged bars don't generate spurious shear bumps).

Two pieces:

  1. **Kroy / Sauermann / Herrmann (2002) "minimal-model" perturbation**
     (used by DUNA, Roelvink): an analytical Hilbert-transform of the
     local bed slope plus a local-slope term:

         τ/τ₀(x) = 1 + α [ H[∂z/∂x](x) + β · ∂z/∂x(x) ]

     The Hilbert transform captures the upstream-asymmetric pressure
     perturbation that decelerates flow on the stoss face approach,
     accelerates over the crest, and decelerates again past the brink;
     the local-slope term tunes the magnitude of stoss-vs-lee asymmetry.
     Inputs: bed elevation z(x) on a uniform-dx grid. Output: τ/τ₀(x).

     We implement the Hilbert transform as an O(N²) discrete convolution
     `H[f](x_i) ≈ (1/π) Σ_{j ≠ i} f(x_j) · dx / (x_i - x_j)` matching the
     DUNA implementation (`kroy.m`). For typical CSHORE grids (≤ a few
     thousand nodes) this runs in milliseconds; an FFT-based version
     would be a swap of one helper if needed later.

  2. **Lee separation mask** (used by both AeoLiS and DUNA): project a
     constant-slope plane downwind of every landward-facing brink (where
     the bed transitions from rising to falling). Cells under that plane
     are inside the recirculation bubble; their τ is collapsed to 0.

The output `τ/τ₀(x)` is multiplied by the uniform u* in the aeolian
kernel, giving a per-cell `u*(x) = u*_uniform · √(τ/τ₀)`.

Reference for the Kroy perturbation:
- Kroy, K., Sauermann, G., & Herrmann, H.J. (2002). "Minimal model for
  sand dunes." Phys. Rev. Lett., 88, 054301.
- Roelvink, D. — DUNA implementation: https://github.com/danoroelvink/duna
==============================================================================#

"""
    kroy_shear_perturbation(x::Vector, zb::Vector; alpha=3.0, beta=0.2,
                             clamp_floor=0.1) -> Vector

Compute τ/τ₀(x) at each cell from the Kroy-Sauermann-Herrmann minimal
model. `x` and `zb` must be co-located, equispaced (dx = constant), and
have the same length.

- `alpha` — overall amplitude of the perturbation (DUNA default 3.0).
  Tunes how much the shear responds to bed-slope features.
- `beta` — local-slope contribution weight (DUNA default 0.2). Controls
  stoss-vs-lee asymmetry: positive β biases the perturbation onshore
  of the crest.
- `clamp_floor` — minimum allowed τ/τ₀ (DUNA default 0.1). Prevents
  unphysical negative shear in deep lee zones; the lee separation
  mask handles the actual bubble.

Returns a vector of length `length(x)` with τ/τ₀ at each cell.
"""
function kroy_shear_perturbation(x::Vector{Float64}, zb::Vector{Float64};
                                  alpha::Float64 = 3.0,
                                  beta::Float64 = 0.2,
                                  clamp_floor::Float64 = 0.1)
    n = length(x)
    n == length(zb) || throw(DimensionMismatch(
        "x and zb must have the same length (got $n vs $(length(zb)))"))
    n < 3 && return ones(Float64, n)

    dx = x[2] - x[1]
    dx > 0 || throw(ArgumentError("x must be ascending and equispaced (got dx=$dx)"))

    # Local bed slope ∂z/∂x via central differences (one-sided at boundaries)
    dzdx = Vector{Float64}(undef, n)
    @inbounds begin
        dzdx[1] = (zb[2] - zb[1]) / dx
        for i in 2:(n - 1)
            dzdx[i] = (zb[i + 1] - zb[i - 1]) / (2 * dx)
        end
        dzdx[n] = (zb[n] - zb[n - 1]) / dx
    end

    # Discrete Hilbert transform: H[f](x_i) ≈ (1/π) · Σ_{j ≠ i}  f(x_j) · dx / (x_i - x_j)
    # Direct O(N²) double loop, matching DUNA's `kroy.m`.
    inv_pi = 1.0 / π
    Hdz = zeros(Float64, n)
    @inbounds for i in 1:n
        s = 0.0
        for j in 1:n
            i == j && continue
            s += dzdx[j] / (i - j)         # dx cancels: (x_i-x_j) = (i-j)·dx, divide gives dx in numerator
        end
        Hdz[i] = inv_pi * s
    end

    # Kroy perturbation
    tau_ratio = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        tau_ratio[i] = max(clamp_floor, 1.0 + alpha * (Hdz[i] + beta * dzdx[i]))
    end
    return tau_ratio
end

"""
    lee_separation_mask(x::Vector, zb::Vector; slope=0.4,
                        min_brink_drop=0.0) -> Vector{Bool}

Identify cells inside lee-separation bubbles. For each "brink" (cell
where the bed transitions from rising landward to falling landward),
project a downwind plane `z_lee(x') = zb_brink - slope · (x' - x_brink)`
landward; cells where `zb < z_lee` are inside the bubble and have their
shear stress effectively zeroed.

- `slope` — recirculation-bubble slope (DUNA default 0.4 = ~22°). Steeper
  values produce shorter, deeper bubbles; gentler values give longer
  shadows.
- `min_brink_drop` (m) — only consider brinks where the bed drops by at
  least this much within ~5 cells downwind. Filters out tiny ripples.
"""
function lee_separation_mask(x::Vector{Float64}, zb::Vector{Float64};
                              slope::Float64 = 0.4,
                              min_brink_drop::Float64 = 0.0,
                              wind_direction::Symbol = :onshore)
    n = length(x)
    mask = falses(n)
    n < 3 && return mask
    dx = x[2] - x[1]
    look = max(1, ceil(Int, 5))     # 5-cell sniff window for "real" brinks

    # For onshore wind the brinks are landward-facing peaks: cells where
    # the bed rises seaward of and falls landward of the cell. We sweep
    # landward (j increasing) and at each candidate brink project the
    # lee plane.
    if wind_direction == :onshore
        @inbounds for i in 2:(n - 1)
            rising_seaward = zb[i] > zb[i - 1]
            falling_landward = zb[i] > zb[min(i + 1, n)]
            if !(rising_seaward && falling_landward); continue; end
            # Confirm a real drop within `look` cells
            j_end = min(n, i + look)
            if zb[i] - zb[j_end] < min_brink_drop; continue; end
            # Project the lee plane landward from the brink
            zb_brink = zb[i]
            x_brink  = x[i]
            for j in (i + 1):n
                z_lee = zb_brink - slope * (x[j] - x_brink)
                if zb[j] < z_lee
                    mask[j] = true
                else
                    break               # plane has hit the bed → bubble closed
                end
            end
        end
    else
        # Offshore wind: mirror image. Brinks are seaward-facing peaks.
        @inbounds for i in 2:(n - 1)
            rising_landward = zb[i] > zb[min(i + 1, n)]
            falling_seaward = zb[i] > zb[max(i - 1, 1)]
            if !(rising_landward && falling_seaward); continue; end
            j_end = max(1, i - look)
            if zb[i] - zb[j_end] < min_brink_drop; continue; end
            zb_brink = zb[i]
            x_brink  = x[i]
            for j in (i - 1):-1:1
                z_lee = zb_brink - slope * (x_brink - x[j])
                if zb[j] < z_lee
                    mask[j] = true
                else
                    break
                end
            end
        end
    end
    return mask
end

"""
    apply_wet_mask!(zb_eff::Vector, swl::Float64)

In-place: replace any cell where `zb_eff < swl` with `swl`. This is the
"masking out bathymetry" step: submerged bars / scour holes don't enter
the shear perturbation calculation, so the wind sees an effectively flat
water surface at the SWL elevation over wet cells.

(This is what DUNA does at `duna.m:113` — it passes `max(zb, zs)` to
`kroy.m` rather than the raw bed.)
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

Top-level wind-shear-over-topography update for cross-shore line `l`.
When `iwindshear == 1`, builds an effective topography (bathymetry
masked at SWL), runs the Kroy perturbation, applies the lee separation
mask, and stores per-cell `τ/τ₀` in `state.tau_perturbation` plus a
boolean `state.lee_zone` mask. Both are read by the aeolian kernel
when computing local `u*(x) = u*_uniform · √(τ/τ₀)`.

When `iwindshear == 0`, fills `tau_perturbation` with 1.0 and clears
`lee_zone`, so downstream code sees the FORTRAN-parity uniform u*
without needing to special-case anything.
"""
function compute_wind_shear!(state::CshoreState, config::CshoreConfig,
                              l::Int, swl::Float64;
                              wind_direction::Symbol = :onshore)
    jmax = state.jmax[l]

    # Default: no perturbation
    @inbounds for j in 1:jmax
        state.tau_perturbation[j] = 1.0
        state.lee_zone[j] = false
    end

    config.options.iwindshear == 1 || return nothing
    cfg_ws = config.windshear
    cfg_ws === nothing && return nothing

    # Build the effective topography to feed the Kroy solver
    x = view(state.xb, 1:jmax)
    zb_eff = Vector{Float64}(undef, jmax)
    @inbounds for j in 1:jmax
        zb_eff[j] = state.zb[j, l]
    end
    if cfg_ws.mask_bathymetry
        apply_wet_mask!(zb_eff, swl)
    end

    # Kroy shear perturbation
    tau = kroy_shear_perturbation(collect(x), zb_eff;
                                   alpha = cfg_ws.kroy_alpha,
                                   beta  = cfg_ws.kroy_beta,
                                   clamp_floor = cfg_ws.tau_clamp_floor)
    @inbounds for j in 1:jmax
        state.tau_perturbation[j] = tau[j]
    end

    # Lee separation mask — uses the *real* bathymetry, not the wet-masked
    # version, since the lee bubble is a feature of the actual brink shape.
    zb_real = Vector{Float64}(undef, jmax)
    @inbounds for j in 1:jmax
        zb_real[j] = state.zb[j, l]
    end
    mask = lee_separation_mask(collect(x), zb_real;
                                slope = cfg_ws.lee_slope,
                                min_brink_drop = cfg_ws.min_brink_drop,
                                wind_direction = wind_direction)
    @inbounds for j in 1:jmax
        state.lee_zone[j] = mask[j]
        if mask[j]
            state.tau_perturbation[j] = 0.0
        end
    end
    return nothing
end
