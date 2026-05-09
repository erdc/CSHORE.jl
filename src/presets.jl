# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
presets.jl — High-level helpers for common CSHORE setups.

Reduces the typical 30+ lines of build_config boilerplate to 3-5 lines.
Provides profile builders, sediment presets, vegetation/structure presets,
wave forcing builders, and a single-function `quick_run` entry point.
==============================================================================#

# ============================================================================
# Profile builders — return (x::Vector, z::Vector)
# ============================================================================

"""
    planar_beach(; offshore_depth=6.0, slope=0.02, dx=1.0) -> (x, z)

Simple planar beach from `-offshore_depth` to `0` at the given slope.
"""
function planar_beach(; offshore_depth::Float64=6.0, slope::Float64=0.02, dx::Float64=1.0)
    x_end = offshore_depth / slope
    x = collect(0.0:dx:x_end)
    z = [-offshore_depth + slope * xi for xi in x]
    return x, z
end

"""
    beach_dune_profile(; kwargs...) -> (x, z)

Beach + dune profile with offshore shelf, beach face, dune crest, and upland.

Returns `(x, z)` vectors ready for `build_config(bathymetry_x=x, bathymetry_z=z)`.

# Keywords
- `offshore_depth=8.0`: depth at seaward boundary (m, positive down)
- `offshore_dist=600.0`: distance to seaward boundary (m)
- `beach_slope=0.04`: beach face slope
- `beach_width=30.0`: beach face width (m)
- `dune_height=3.0`: dune crest elevation above beach toe (m)
- `dune_width=20.0`: dune crest width (m)
- `upland_elev=nothing`: upland elevation (defaults to dune crest)
- `upland_width=50.0`: flat upland behind dune (m)
- `dx=1.0`: grid spacing (m)
"""
function beach_dune_profile(;
    offshore_depth::Float64=8.0,
    offshore_dist::Float64=600.0,
    beach_slope::Float64=0.04,
    beach_width::Float64=30.0,
    dune_height::Float64=3.0,
    dune_width::Float64=20.0,
    upland_elev::Union{Nothing,Float64}=nothing,
    upland_width::Float64=50.0,
    dx::Float64=1.0,
)
    beach_toe_z = beach_width * beach_slope
    crest_z = beach_toe_z + dune_height
    up_z = upland_elev === nothing ? crest_z : upland_elev

    x_pts = Float64[0.0, offshore_dist]
    z_pts = Float64[-offshore_depth, 0.0]

    # Beach face
    x_beach_end = offshore_dist + beach_width
    push!(x_pts, x_beach_end); push!(z_pts, beach_toe_z)

    # Dune crest
    x_crest = x_beach_end + dune_width / 2
    push!(x_pts, x_crest); push!(z_pts, crest_z)

    # Dune back slope → upland
    x_dune_end = x_beach_end + dune_width
    push!(x_pts, x_dune_end); push!(z_pts, up_z)

    # Upland
    x_end = x_dune_end + upland_width
    push!(x_pts, x_end); push!(z_pts, up_z)

    x = collect(0.0:dx:x_end)
    z = [_preset_interp(x_pts, z_pts, xi) for xi in x]
    return x, z
end

"""
    arctic_bluff_profile(; kwargs...) -> (x, z)

Arctic permafrost bluff with offshore shelf, beach, steep bluff face, and upland tundra.

# Keywords
- `offshore_depth=10.0`: depth at seaward boundary (m)
- `shelf_slope=0.01`: offshore shelf slope
- `beach_slope=0.04`: beach face slope
- `beach_width=25.0`: beach face width (m)
- `bluff_height=5.0`: bluff height above beach (m)
- `bluff_slope=0.25`: bluff face slope (~14°)
- `upland_width=100.0`: flat upland behind bluff (m)
- `dx=1.0`: grid spacing (m)
"""
function arctic_bluff_profile(;
    offshore_depth::Float64=10.0,
    shelf_slope::Float64=0.01,
    beach_slope::Float64=0.04,
    beach_width::Float64=25.0,
    bluff_height::Float64=5.0,
    bluff_slope::Float64=0.25,
    upland_width::Float64=100.0,
    dx::Float64=1.0,
)
    offshore_dist = offshore_depth / shelf_slope
    beach_toe_z = beach_width * beach_slope
    crest_z = beach_toe_z + bluff_height
    bluff_width = bluff_height / bluff_slope

    x_pts = Float64[0.0, offshore_dist,
                     offshore_dist + beach_width,
                     offshore_dist + beach_width + bluff_width,
                     offshore_dist + beach_width + bluff_width + upland_width]
    z_pts = Float64[-offshore_depth, 0.0, beach_toe_z, crest_z, crest_z]

    x = collect(0.0:dx:x_pts[end])
    z = [_preset_interp(x_pts, z_pts, xi) for xi in x]
    return x, z
end

"""
    rocky_shore_profile(; offshore_depth=6.0, platform_width=200.0,
        platform_depth=1.0, cliff_height=8.0, dx=1.0) -> (x, z)

Rocky shore with submerged platform and cliff.
"""
function rocky_shore_profile(;
    offshore_depth::Float64=6.0,
    offshore_dist::Float64=400.0,
    platform_width::Float64=200.0,
    platform_depth::Float64=1.0,
    cliff_height::Float64=8.0,
    upland_width::Float64=50.0,
    dx::Float64=1.0,
)
    x_pts = Float64[0.0, offshore_dist, offshore_dist + platform_width,
                     offshore_dist + platform_width + 10.0,
                     offshore_dist + platform_width + 10.0 + upland_width]
    z_pts = Float64[-offshore_depth, -platform_depth, -platform_depth,
                     cliff_height, cliff_height]
    x = collect(0.0:dx:x_pts[end])
    z = [_preset_interp(x_pts, z_pts, xi) for xi in x]
    return x, z
end

function _preset_interp(xp, zp, xi)
    xi ≤ xp[1] && return zp[1]
    xi ≥ xp[end] && return zp[end]
    for k in 1:(length(xp)-1)
        if xp[k] ≤ xi ≤ xp[k+1]
            t = (xi - xp[k]) / (xp[k+1] - xp[k])
            return zp[k] + t * (zp[k+1] - zp[k])
        end
    end
    return zp[end]
end

# ============================================================================
# Sediment presets — return MultifractionConfig
# ============================================================================

"""
    sediment_fine_sand(; d50=0.2e-3) -> MultifractionConfig
Single-fraction fine sand.
"""
sediment_fine_sand(; d50=0.2e-3) = MultifractionConfig(
    grain_sizes=[d50], initial_fractions=[1.0], nlayers=3, layer_thickness=0.1, porosity=0.4)

"""
    sediment_medium_sand(; d50=0.3e-3) -> MultifractionConfig
Single-fraction medium sand (CSHORE default).
"""
sediment_medium_sand(; d50=0.3e-3) = MultifractionConfig(
    grain_sizes=[d50], initial_fractions=[1.0], nlayers=3, layer_thickness=0.1, porosity=0.4)

"""
    sediment_coarse_gravel(; d50=5.0e-3) -> MultifractionConfig
Single-fraction coarse gravel/cobble.
"""
sediment_coarse_gravel(; d50=5.0e-3) = MultifractionConfig(
    grain_sizes=[d50], initial_fractions=[1.0], nlayers=3, layer_thickness=0.1, porosity=0.4)

"""
    sediment_arctic_mix(; nf=3) -> MultifractionConfig
Arctic permafrost bluff: fine silt + medium sand + coarse gravel.
"""
function sediment_arctic_mix(; nf::Int=3)
    if nf == 2
        return MultifractionConfig(
            grain_sizes=[0.063e-3, 0.3e-3],
            initial_fractions=[0.4, 0.6],
            nlayers=3, layer_thickness=0.1, porosity=0.4)
    elseif nf == 3
        return MultifractionConfig(
            grain_sizes=[0.063e-3, 0.3e-3, 2.0e-3],
            initial_fractions=[0.3, 0.5, 0.2],
            nlayers=3, layer_thickness=0.1, porosity=0.4)
    else
        # Linear interpolation between silt and gravel
        sizes = [0.063e-3 * (2.0e-3 / 0.063e-3)^((k-1)/(nf-1)) for k in 1:nf]
        fracs = fill(1.0 / nf, nf)
        return MultifractionConfig(
            grain_sizes=sizes, initial_fractions=fracs,
            nlayers=3, layer_thickness=0.1, porosity=0.4)
    end
end

"""
    sediment_custom(; grain_sizes, fractions, nlayers=3, layer_thickness=0.1, porosity=0.4) -> MultifractionConfig
Custom multifraction sediment.
"""
function sediment_custom(; grain_sizes::Vector{Float64}, fractions::Vector{Float64},
                           nlayers::Int=3, layer_thickness::Float64=0.1, porosity::Float64=0.4)
    return MultifractionConfig(; grain_sizes, initial_fractions=fractions,
                                 nlayers, layer_thickness, porosity)
end

# ============================================================================
# Spatial grain-size distribution
# ============================================================================

"""
    spatially_varying_fractions(x, z, grain_sizes;
        offshore_fracs, beach_fracs, bluff_fracs, transition_width=50.0) -> Matrix{Float64}

Create a spatially-varying initial fraction matrix `(np, nf)` for `init_bed_mass!`.

Uses smooth tanh transitions between offshore/beach/bluff zones based on
elevation. Returns a matrix suitable for the `initial_fractions_spatial`
argument of a future extended `build_config`.

For now, users can call this and then manually set `bed_mass` after initialization.
"""
function spatially_varying_fractions(x::Vector{Float64}, z::Vector{Float64},
                                      grain_sizes::Vector{Float64};
                                      offshore_fracs::Vector{Float64}=[0.2, 0.6, 0.2],
                                      beach_fracs::Vector{Float64}=[0.1, 0.3, 0.6],
                                      bluff_fracs::Vector{Float64}=[0.7, 0.2, 0.1],
                                      transition_width::Float64=50.0)
    nf = length(grain_sizes)
    np = length(x)
    fracs = zeros(np, nf)

    # Find approximate zone boundaries from elevation
    shore_idx = findfirst(zi -> zi ≥ 0.0, z)
    beach_idx = findfirst(zi -> zi ≥ 1.0, z)

    shore_x = shore_idx !== nothing ? x[shore_idx] : x[end] * 0.7
    beach_x = beach_idx !== nothing ? x[beach_idx] : x[end] * 0.85

    tw = transition_width
    for i in 1:np
        # Smooth blend: offshore → beach → bluff
        w_beach = 0.5 * (1.0 + tanh((x[i] - shore_x) / tw))
        w_bluff = 0.5 * (1.0 + tanh((x[i] - beach_x) / tw))
        w_offshore = 1.0 - w_beach

        for k in 1:nf
            fracs[i, k] = w_offshore * offshore_fracs[k] +
                          (w_beach - w_bluff) * beach_fracs[k] +
                          w_bluff * bluff_fracs[k]
        end
        # Normalize
        s = sum(view(fracs, i, :))
        if s > 0
            fracs[i, :] ./= s
        end
    end
    return fracs
end

# ============================================================================
# Vegetation and structure presets — return VegetationInput or profile modifications
# ============================================================================

"""
    nbs_eelgrass(x, z; depth_range=(0.2, 2.0), cd=0.40, n=500.0, dia=0.003, ht=0.50) -> VegetationInput
Eelgrass (Zostera marina) meadow in the specified depth range.
"""
function nbs_eelgrass(x::Vector{Float64}, z::Vector{Float64};
                       depth_range::Tuple{Float64,Float64}=(0.2, 2.0),
                       cd::Float64=0.40, n::Float64=500.0, dia::Float64=0.003, ht::Float64=0.50)
    _make_depth_veg(x, z; depth_lo=depth_range[1], depth_hi=depth_range[2],
                    cd=cd, n=n, dia=dia, ht=ht)
end

"""
    nbs_kelp(x, z; depth_range=(2.0, 6.0), cd=0.30, n=10.0, dia=0.05, ht=2.0) -> VegetationInput
Kelp forest (Laminaria/Saccharina) in the specified depth range.
"""
function nbs_kelp(x::Vector{Float64}, z::Vector{Float64};
                   depth_range::Tuple{Float64,Float64}=(2.0, 6.0),
                   cd::Float64=0.30, n::Float64=10.0, dia::Float64=0.05, ht::Float64=2.0)
    _make_depth_veg(x, z; depth_lo=depth_range[1], depth_hi=depth_range[2],
                    cd=cd, n=n, dia=dia, ht=ht)
end

"""
    nbs_beach_grass(x, z; x_start, x_end, cd=1.0, n=100.0, dia=0.01, ht=0.25) -> VegetationInput
Beach/bluff grass vegetation over a specified cross-shore range.
"""
function nbs_beach_grass(x::Vector{Float64}, z::Vector{Float64};
                          x_start::Float64, x_end::Float64,
                          cd::Float64=1.0, n::Float64=100.0, dia::Float64=0.01, ht::Float64=0.25,
                          root_depth::Float64=0.15)
    _make_range_veg(x; x_start=x_start, x_end=x_end, cd=cd, n=n, dia=dia, ht=ht,
                    root_depth=root_depth)
end

"""
    nbs_dune_grass(x, z; x_start, x_end, cd=1.2, n=200.0, dia=0.004, ht=0.50) -> VegetationInput
Dense foredune grass (Leymus mollis) over a specified range.
"""
function nbs_dune_grass(x::Vector{Float64}, z::Vector{Float64};
                         x_start::Float64, x_end::Float64,
                         cd::Float64=1.2, n::Float64=200.0, dia::Float64=0.004, ht::Float64=0.50,
                         root_depth::Float64=0.30)
    _make_range_veg(x; x_start=x_start, x_end=x_end, cd=cd, n=n, dia=dia, ht=ht,
                    root_depth=root_depth)
end

"""
    nbs_log_jam(x, z; x_center, width=15.0, cd=0.5, n=3.0, dia=0.15, ht=0.30) -> VegetationInput
Large woody debris (LWD) jam or reef roughness elements.
Default Cd lowered to 0.5 for numerical stability; the KC-dependent
Cd correction in veg_dissipation! provides further dynamic reduction
at high wave heights (He et al. 2019, HESS 25:4825).
"""
function nbs_log_jam(x::Vector{Float64}, z::Vector{Float64};
                      x_center::Float64, width::Float64=15.0,
                      cd::Float64=0.5, n::Float64=3.0, dia::Float64=0.15, ht::Float64=0.30)
    _make_range_veg(x; x_start=x_center - width/2, x_end=x_center + width/2,
                    cd=cd, n=n, dia=dia, ht=ht)
end

"""
    nbs_breakwater(x, z; center_depth=3.0, width=30.0, crest_elev=0.5) -> (x_mod, z_mod, hardbottom_z)
Emergent or submerged breakwater. Returns modified profile + hardbottom.
"""
function nbs_breakwater(x::Vector{Float64}, z::Vector{Float64};
                         center_depth::Float64=3.0, width::Float64=30.0, crest_elev::Float64=0.5)
    # Find x position at the target depth
    center_x = 0.0
    for i in 1:length(x)-1
        if z[i] ≤ -center_depth && z[i+1] > -center_depth
            center_x = x[i] + (-center_depth - z[i]) / (z[i+1] - z[i]) * (x[i+1] - x[i])
            break
        end
    end

    x_mod = copy(x)
    z_mod = copy(z)
    zh = fill(-1e30, length(x))

    for i in eachindex(x)
        if abs(x[i] - center_x) ≤ width / 2
            z_mod[i] = max(z_mod[i], crest_elev)
            zh[i] = crest_elev  # non-erodible
        end
    end
    return x_mod, z_mod, zh
end

"""
    nbs_nourishment(x, z; width=100.0, crest_elev=1.0, ramp=20.0) -> (x_mod, z_mod)
Beach nourishment — widens the beach by adding a fill berm.
"""
function nbs_nourishment(x::Vector{Float64}, z::Vector{Float64};
                          width::Float64=100.0, crest_elev::Float64=1.0, ramp::Float64=20.0)
    # Find the shoreline (z=0)
    shore_x = x[end]
    for i in 1:length(x)-1
        if z[i] ≤ 0 && z[i+1] > 0
            shore_x = x[i]
            break
        end
    end

    z_mod = copy(z)
    fill_start = shore_x - width
    for i in eachindex(x)
        if x[i] ≥ fill_start && x[i] ≤ shore_x
            frac = (x[i] - fill_start) / width
            z_fill = crest_elev * min(frac * width / ramp, 1.0, (shore_x - x[i]) / ramp)
            z_fill = crest_elev * clamp(frac, 0.0, 1.0)
            z_mod[i] = max(z_mod[i], z_fill)
        end
    end
    return copy(x), z_mod
end

# Helpers
"""
    _taper(x, x_lo, x_hi, taper_width) -> Float64

Smooth tanh taper: 0 outside [x_lo, x_hi], 1 well inside, with smooth
transitions of width `taper_width` at each edge.  Prevents step-function
discontinuities in vegetation density that cause numerical instability
in the sediment transport.

    _taper(x, lo, hi, tw) = 0.5*(tanh((x-lo)/tw) - tanh((x-hi)/tw))

For tw → 0 this recovers a sharp box function; tw ≈ 5-10 m is typical.
"""
function _taper(xi::Float64, x_lo::Float64, x_hi::Float64, tw::Float64)
    tw = max(tw, 0.1)   # avoid division by zero
    return 0.5 * (tanh((xi - x_lo) / tw) - tanh((xi - x_hi) / tw))
end

# Default taper width: 5 m (5 grid cells at dx=1m). Can be overridden
# by passing taper_width to any preset function.
const DEFAULT_TAPER_WIDTH = 5.0

function _make_depth_veg(x, z; depth_lo, depth_hi, cd, n, dia, ht,
                          taper_width=DEFAULT_TAPER_WIDTH,
                          root_depth::Float64=0.0)
    np = length(x)
    vegn = zeros(np, 1); vegb = zeros(np, 1)
    vegd = zeros(np, 1); vegh = zeros(np, 1)
    vegrd = zeros(np, 1); vegrh = zeros(np, 1)
    for i in 1:np
        depth = -z[i]  # positive depth below MSL
        w = _taper(depth, depth_lo, depth_hi, taper_width)
        if w > 0.01
            vegn[i, 1] = n * w; vegb[i, 1] = dia
            vegd[i, 1] = ht * w; vegh[i, 1] = ht * w
            vegrd[i, 1] = root_depth * w
            vegrh[i, 1] = root_depth * w
        end
    end
    return VegetationInput(vegcd=cd, vegcdm=cd, vegn=vegn, vegb=vegb,
                           vegd=vegd, vegh=vegh, vegrd=vegrd, vegrh=vegrh)
end

function _make_range_veg(x; x_start, x_end, cd, n, dia, ht,
                          taper_width=DEFAULT_TAPER_WIDTH,
                          root_depth::Float64=0.0)
    np = length(x)
    vegn = zeros(np, 1); vegb = zeros(np, 1)
    vegd = zeros(np, 1); vegh = zeros(np, 1)
    vegrd = zeros(np, 1); vegrh = zeros(np, 1)
    for i in 1:np
        w = _taper(x[i], x_start, x_end, taper_width)
        if w > 0.01
            vegn[i, 1] = n * w; vegb[i, 1] = dia
            vegd[i, 1] = ht * w; vegh[i, 1] = ht * w
            vegrd[i, 1] = root_depth * w
            vegrh[i, 1] = root_depth * w
        end
    end
    return VegetationInput(vegcd=cd, vegcdm=cd, vegn=vegn, vegb=vegb,
                           vegd=vegd, vegh=vegh, vegrd=vegrd, vegrh=vegrh)
end

# ============================================================================
# Porous layer presets — permeable revetments and gravel beaches
# ============================================================================

"""
    nbs_gravel_revetment(x, z; thickness=1.0, Dn50=0.05, porosity=0.4,
                          x_start=nothing, x_end=nothing) -> (porous_z, PorousInput)

Gravel or cobble dynamic revetment. Returns a porous layer bottom elevation
vector and a `PorousInput` struct ready to pass to `build_config`.

The porous layer extends from the bed surface downward by `thickness` metres
within the specified cross-shore range. Outside that range, `porous_z = zb`
(zero-thickness layer, no porous effect). If `x_start`/`x_end` are not
specified, the layer is applied wherever the bed is above the offshore flat.

# Arguments
- `thickness`: porous layer depth below the bed surface (m)
- `Dn50`: nominal stone diameter (m). Typical: 0.02 gravel, 0.05 cobble, 0.10 rubble
- `porosity`: pore fraction (0–1). Typical: 0.35–0.45 for gravel
- `x_start`, `x_end`: cross-shore extent of the revetment (m)

# Example
```julia
porous_z, por = nbs_gravel_revetment(x, z; thickness=0.8, Dn50=0.04)
cfg = build_config(..., iperm=1, porous=por, hardbottom_z=porous_z)
# Or more simply:
cfg = build_config(..., iperm=1, porous_z=porous_z, stone_diameter=0.04)
```
"""
function nbs_gravel_revetment(x::Vector{Float64}, z::Vector{Float64};
                               thickness::Float64=1.0,
                               Dn50::Float64=0.05,
                               porosity::Float64=0.4,
                               x_start::Union{Nothing,Float64}=nothing,
                               x_end::Union{Nothing,Float64}=nothing)
    np = length(x)
    porous_z = copy(z)   # default: zp = zb (hp=0, no porous layer)

    # Default range: wherever bed is above the offshore flat
    z_flat = minimum(z[1:min(50, np)])
    xs = x_start === nothing ? x[findfirst(zi -> zi > z_flat + 0.01, z)] : x_start
    xe = x_end === nothing ? x[end] : x_end

    for i in 1:np
        if x[i] >= xs && x[i] <= xe
            porous_z[i] = z[i] - thickness
        end
    end

    por = PorousInput(x, porous_z; porosity=porosity, stone_diameter=Dn50)
    return porous_z, por
end

# ============================================================================
# Thermal intervention presets — permafrost management via the heat equation
# ============================================================================

"""
    nbs_thermosyphon(x; x_start, x_end, Q_peak=100.0, spacing=3.0, radius=3.0) -> Vector{Float64}

Passive thermosyphon array for permafrost protection. Returns a per-node
heat extraction rate vector `Q_thermosyphon` (W/m²) to be assigned to
`state.thermal.Q_thermosyphon` after initialization.

Pipes are placed every `spacing` metres within `[x_start, x_end]`. Each
pipe's influence decays as a Gaussian with e-folding length `radius`:

    Q(x) = Σ_pipes  Q_peak · exp(-(x - x_pipe)² / radius²)

The thermosyphon is a one-way device: extraction is active only in winter
when the air is colder than the ground surface (`T_surface < T[1]`), and
inactive in summer. This physics is enforced inside `_step_heat_column!`.

# Typical values
- `Q_peak ≈ 50–150 W/m²` (peak extraction at the pipe)
- `spacing ≈ 2–5 m` (closer = more overlap = stronger aggregate cooling)
- `radius ≈ 2–5 m` (influence radius in cross-shore direction)

# Example
```julia
Q = nbs_thermosyphon(x; x_start=3850.0, x_end=3870.0)
state.thermal.Q_thermosyphon .= Q[1:state.jmax[1]]
```
"""
function nbs_thermosyphon(x::Vector{Float64};
                           x_start::Float64, x_end::Float64,
                           Q_peak::Float64=100.0,
                           spacing::Float64=3.0,
                           radius::Float64=3.0)
    np = length(x)
    Q = zeros(Float64, np)
    # Place pipes at regular intervals within the specified range
    pipe_positions = collect(x_start:spacing:x_end)
    for x_pipe in pipe_positions
        @inbounds for i in 1:np
            dx = x[i] - x_pipe
            Q[i] += Q_peak * exp(-dx * dx / (radius * radius))
        end
    end
    return Q
end

"""
    nbs_sod_insulation(x; x_start, x_end, thickness=0.15, k_sod=0.15) -> Vector{Float64}

Sod or moss insulation layer for permafrost protection. Returns a per-node
thermal resistance vector `R_insulation` (m²·K/W) to be assigned to
`state.thermal.R_insulation` after initialization.

The organic layer sits between the atmosphere and the mineral soil surface,
adding a series thermal resistance `R = thickness / k_sod` that slows heat
flux into the ground. This reduces summer thaw depth without any moving
parts or energy input — the insulation works year-round, slowing both
warming AND cooling. In practice, the net effect is permafrost-protective
because summer thaw is the limiting process.

# Typical values
- `thickness ≈ 0.10–0.30 m` (sod/moss mat depth)
- `k_sod ≈ 0.10–0.25 W/m/K` (organic soil thermal conductivity;
  lower = more insulating; mineral soil is ~0.8–1.5 for comparison)

# Example
```julia
R = nbs_sod_insulation(x; x_start=3850.0, x_end=3870.0)
state.thermal.R_insulation .= R[1:state.jmax[1]]
```
"""
function nbs_sod_insulation(x::Vector{Float64};
                             x_start::Float64, x_end::Float64,
                             thickness::Float64=0.15,
                             k_sod::Float64=0.15)
    np = length(x)
    R = zeros(Float64, np)
    R_val = thickness / k_sod   # m²·K/W
    @inbounds for i in 1:np
        if x[i] >= x_start && x[i] <= x_end
            R[i] = R_val
        end
    end
    return R
end

# ============================================================================
# Wave forcing builders — return (timebc, hrmsbc, tpbc, swlbc [, wangbc])
# ============================================================================

"""
    constant_waves(; hrms=1.0, tp=8.0, swl=0.0, angle=0.0,
                     duration_days=1, dt_hours=1.0) -> NamedTuple

Constant wave forcing over the specified duration.
Returns a NamedTuple with `timebc`, `hrmsbc`, `tpbc`, `swlbc`, `wangbc`.
"""
function constant_waves(; hrms::Float64=1.0, tp::Float64=8.0, swl::Float64=0.0,
                          angle::Float64=0.0, duration_days::Real=1, dt_hours::Float64=1.0)
    ntimes = round(Int, duration_days * 24 / dt_hours) + 1
    timebc = collect(range(0.0, duration_days * 86400.0; length=ntimes))
    return (; timebc, hrmsbc=fill(hrms, ntimes), tpbc=fill(tp, ntimes),
              swlbc=fill(swl, ntimes), wangbc=fill(angle, ntimes))
end

"""
    storm_sequence(; hrms_peak=2.0, tp_peak=10.0, surge_peak=1.5, angle=0.0,
                     ramp_hours=6, duration_hours=24, dt_hours=0.5) -> NamedTuple

Synthetic storm: ramp-up → peak → ramp-down in wave height and surge.
"""
function storm_sequence(; hrms_peak::Float64=2.0, tp_peak::Float64=10.0,
                          surge_peak::Float64=1.5, angle::Float64=0.0,
                          ramp_hours::Real=6, duration_hours::Real=24,
                          dt_hours::Float64=0.5)
    total_s = duration_hours * 3600.0
    ntimes = round(Int, duration_hours / dt_hours) + 1
    timebc = collect(range(0.0, total_s; length=ntimes))
    ramp_s = ramp_hours * 3600.0
    mid_s = total_s / 2

    hrmsbc = [hrms_peak * _storm_envelope(t, ramp_s, total_s) for t in timebc]
    swlbc  = [surge_peak * _storm_envelope(t, ramp_s, total_s) for t in timebc]
    tpbc   = [tp_peak * (0.7 + 0.3 * _storm_envelope(t, ramp_s, total_s)) for t in timebc]
    return (; timebc, hrmsbc, tpbc, swlbc, wangbc=fill(angle, ntimes))
end

function _storm_envelope(t, ramp_s, total_s)
    mid = total_s / 2
    if t < ramp_s
        return t / ramp_s
    elseif t > total_s - ramp_s
        return (total_s - t) / ramp_s
    else
        return 1.0
    end
end

"""
    seasonal_waves(; hrms_summer=0.5, hrms_winter=2.0, tp=8.0,
                     duration_years=1, dt_hours=1.0) -> NamedTuple

Sinusoidal seasonal wave variation (min in summer, max in winter).
"""
function seasonal_waves(; hrms_summer::Float64=0.5, hrms_winter::Float64=2.0,
                          tp::Float64=8.0, duration_years::Real=1,
                          dt_hours::Float64=1.0)
    total_s = duration_years * 365.25 * 86400.0
    ntimes = round(Int, duration_years * 365.25 * 24 / dt_hours) + 1
    timebc = collect(range(0.0, total_s; length=ntimes))
    year_s = 365.25 * 86400.0

    hrms_mean = (hrms_summer + hrms_winter) / 2
    hrms_amp  = (hrms_winter - hrms_summer) / 2

    hrmsbc = [hrms_mean + hrms_amp * cos(2π * t / year_s) for t in timebc]
    return (; timebc, hrmsbc, tpbc=fill(tp, ntimes),
              swlbc=fill(0.0, ntimes), wangbc=fill(0.0, ntimes))
end

# ============================================================================
# Thermal forcing builder
# ============================================================================

"""
    seasonal_temperature(; T_summer=10.0, T_winter=-20.0,
        T_water_summer=8.0, T_water_winter=2.0,
        duration_years=1, dt_hours=1.0) -> NamedTuple

Sinusoidal air and water temperature over a seasonal cycle.
Returns `(thermal_time, T_air, T_water)` for `build_config`.
"""
function seasonal_temperature(;
    T_summer::Float64=10.0, T_winter::Float64=-20.0,
    T_water_summer::Float64=8.0, T_water_winter::Float64=2.0,
    duration_years::Real=1, dt_hours::Float64=1.0,
)
    total_s = duration_years * 365.25 * 86400.0
    ntimes = round(Int, duration_years * 365.25 * 24 / dt_hours) + 1
    thermal_time = collect(range(0.0, total_s; length=ntimes))
    year_s = 365.25 * 86400.0

    T_air_mean = (T_summer + T_winter) / 2
    T_air_amp  = (T_summer - T_winter) / 2
    T_water_mean = (T_water_summer + T_water_winter) / 2
    T_water_amp  = (T_water_summer - T_water_winter) / 2

    # Summer peak at t = year/2 (day 182)
    T_air   = [T_air_mean + T_air_amp * sin(2π * t / year_s - π/2) for t in thermal_time]
    T_water = [T_water_mean + T_water_amp * sin(2π * t / year_s - π/2) for t in thermal_time]

    return (; thermal_time, T_air, T_water)
end

"""
    seasonal_snow(; max_depth=0.3, duration_years=1, dt_hours=1.0) -> NamedTuple

Prescribed seasonal snow depth time series for Arctic conditions.
Snow builds linearly from 0 at the start of winter (day 0 / day 365) to
`max_depth` at mid-winter, then melts linearly back to 0 by summer.
Returns `(snow_time, snow_depth)` aligned to the same time grid as
`seasonal_temperature`.

# Example
```julia
sf = seasonal_snow(; max_depth=0.25, duration_years=1)
```
"""
function seasonal_snow(;
    max_depth::Float64=0.3,
    duration_years::Real=1,
    dt_hours::Float64=1.0,
)
    total_s = duration_years * 365.25 * 86400.0
    ntimes = round(Int, duration_years * 365.25 * 24 / dt_hours) + 1
    snow_time = collect(range(0.0, total_s; length=ntimes))
    year_s = 365.25 * 86400.0

    # Snow present in winter (T_air < 0), absent in summer.
    # Use a cosine that peaks at t=0 (mid-winter) and is zero at t=year/2.
    # snow_depth = max_depth * max(cos(2π t / year), 0)
    snow_depth = [max_depth * max(cos(2π * t / year_s), 0.0) for t in snow_time]

    return (; snow_time, snow_depth)
end

# ============================================================================
# Quick-run — single-function simulation entry point
# ============================================================================

"""
    quick_run(; profile=:beach_dune, sediment=:medium_sand, waves=:constant,
               nbs=Symbol[], thermal=false, duration_days=1, kwargs...) -> CshoreState

Run a complete CSHORE simulation in one function call.

# Profiles
`:planar_beach`, `:beach_dune`, `:arctic_bluff`, `:rocky_shore`

# Sediment
`:fine_sand`, `:medium_sand`, `:coarse_gravel`, `:arctic_mix`

# Waves
`:constant`, `:storm`, `:seasonal`

# Vegetation / structures (vector of symbols, combined)
`:eelgrass`, `:kelp`, `:beach_grass`, `:dune_grass`, `:log_jam`, `:breakwater`, `:nourishment`,
`:gravel_revetment`, `:cobble_revetment`, `:rubble_mound`,
`:thermosyphon`, `:sod_insulation`, `:snow`

# Example
```julia
state = quick_run(profile=:arctic_bluff, sediment=:arctic_mix,
                   waves=:storm, nbs=[:eelgrass], thermal=true, duration_days=3)
```
"""
function quick_run(;
    profile::Symbol=:beach_dune,
    sediment::Symbol=:medium_sand,
    waves::Symbol=:constant,
    nbs::Vector{Symbol}=Symbol[],
    thermal::Bool=false,
    duration_days::Real=1,
    outfile::Union{Nothing,String}=nothing,
    kwargs...,
)
    # 1. Profile
    x, z = if profile == :planar_beach
        planar_beach()
    elseif profile == :beach_dune
        beach_dune_profile()
    elseif profile == :arctic_bluff
        arctic_bluff_profile()
    elseif profile == :rocky_shore
        rocky_shore_profile()
    else
        error("Unknown profile: $profile. Use :planar_beach, :beach_dune, :arctic_bluff, :rocky_shore")
    end

    # 2. Sediment
    mf = if sediment == :fine_sand;       sediment_fine_sand()
    elseif sediment == :medium_sand;      sediment_medium_sand()
    elseif sediment == :coarse_gravel;    sediment_coarse_gravel()
    elseif sediment == :arctic_mix;       sediment_arctic_mix()
    else error("Unknown sediment: $sediment")
    end

    # 3. Waves
    wf = if waves == :constant
        constant_waves(; duration_days=duration_days)
    elseif waves == :storm
        storm_sequence(; duration_hours=duration_days * 24.0)
    elseif waves == :seasonal
        seasonal_waves(; duration_years=duration_days / 365.25)
    else error("Unknown waves: $waves")
    end

    # 4. Vegetation / structures
    veg = nothing
    hardbottom_z = nothing
    iveg = 0
    idiss = 0
    iperm = 0
    porous_cfg = nothing
    porous_z_vec = nothing
    Q_thermo_vec = Float64[]
    R_insul_vec = Float64[]
    snow_cfg = nothing
    snow_depth_bc = nothing

    for n in nbs
        if n == :eelgrass
            veg = nbs_eelgrass(x, z); iveg = 3; idiss = 1
        elseif n == :kelp
            veg = nbs_kelp(x, z); iveg = 3; idiss = 1
        elseif n == :beach_grass
            shore_x = x[findfirst(zi -> zi ≥ 0.0, z)]
            bluff_x = x[findfirst(zi -> zi ≥ 2.0, z)]
            veg = nbs_beach_grass(x, z; x_start=shore_x, x_end=bluff_x); iveg = 1
        elseif n == :dune_grass
            crest_x = x[argmax(z)]
            veg = nbs_dune_grass(x, z; x_start=crest_x - 20.0, x_end=crest_x + 10.0); iveg = 1
        elseif n == :log_jam
            shore_x = x[findfirst(zi -> zi ≥ 0.0, z)]
            veg = nbs_log_jam(x, z; x_center=shore_x + 20.0); iveg = 1
        elseif n == :breakwater
            x, z, hardbottom_z = nbs_breakwater(x, z)
        elseif n == :nourishment
            x, z = nbs_nourishment(x, z)
        elseif n == :thermosyphon
            # Applied to the bluff face (above +2 m)
            bluff_start = x[findfirst(zi -> zi ≥ 2.0, z)]
            bluff_end = x[findlast(zi -> zi ≥ 2.0, z)]
            Q_thermo_vec = nbs_thermosyphon(x; x_start=bluff_start, x_end=bluff_end)
            thermal = true  # force thermal on
        elseif n == :sod_insulation
            # Applied to the bluff face (above +2 m)
            bluff_start = x[findfirst(zi -> zi ≥ 2.0, z)]
            bluff_end = x[findlast(zi -> zi ≥ 2.0, z)]
            R_insul_vec = nbs_sod_insulation(x; x_start=bluff_start, x_end=bluff_end)
            thermal = true  # force thermal on
        elseif n == :snow
            # Degree-day snow model with default Arctic settings
            snow_cfg = SnowConfig()
            thermal = true  # force thermal on
        elseif n == :gravel_revetment
            porous_z_vec, porous_cfg = nbs_gravel_revetment(x, z)
        elseif n == :cobble_revetment
            porous_z_vec, porous_cfg = nbs_gravel_revetment(x, z; Dn50=0.05, thickness=0.8)
        elseif n == :rubble_mound
            porous_z_vec, porous_cfg = nbs_gravel_revetment(x, z; Dn50=0.10, thickness=1.5)
        else
            @warn "Unknown NbS: $n — skipping"
        end
    end

    # 5. Thermal
    thermal_cfg = nothing
    thermal_time = nothing
    T_air = nothing
    T_water = nothing
    if thermal
        thermal_cfg = ThermalConfig(R_insulation=R_insul_vec, Q_thermosyphon=Q_thermo_vec)
        tf = seasonal_temperature(; duration_years=duration_days / 365.25)
        # Align thermal time with wave time
        thermal_time = wf.timebc
        T_air = [tf.T_air[clamp(round(Int, t / (tf.thermal_time[end] / length(tf.T_air))) + 1,
                                1, length(tf.T_air))] for t in wf.timebc]
        T_water = [tf.T_water[clamp(round(Int, t / (tf.thermal_time[end] / length(tf.T_water))) + 1,
                                    1, length(tf.T_water))] for t in wf.timebc]
    end

    # 6. Build config and run
    # Auto-set iperm if a porous revetment preset was selected
    if porous_cfg !== nothing; iperm = 1; end
    opts = OptionFlags(iprofl=1, iveg=iveg, idiss=idiss, iperm=iperm,
                        isedav=(hardbottom_z !== nothing || porous_z_vec !== nothing ? 1 : 0))

    cfg = build_config(
        dx=1.0, bathymetry_x=x, bathymetry_z=z, friction=0.002,
        timebc=wf.timebc, tpbc=wf.tpbc, hrmsbc=wf.hrmsbc,
        swlbc=wf.swlbc, wangbc=wf.wangbc,
        options=opts, sediment=make_sediment(),
        multifraction=mf,
        vegetation=veg,
        hardbottom_z=hardbottom_z,
        porous=porous_cfg,
        thermal=thermal_cfg,
        snow=snow_cfg,
        thermal_time=thermal_time,
        T_air=T_air,
        T_water=T_water,
        snow_depth=snow_depth_bc,
    )

    return run_simulation!(cfg; outfile=outfile)
end
