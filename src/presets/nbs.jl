# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
presets.jl — High-level helpers for common CSHORE setups.

Reduces the typical 30+ lines of build_config boilerplate to 3-5 lines.
Provides profile builders, sediment presets, vegetation/structure presets,
wave forcing builders, and a single-function `quick_run` entry point.
==============================================================================#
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
