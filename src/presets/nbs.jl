# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    nbs_eelgrass(x, z; depth_range=(0.2, 2.0), swl=0.0, depth_taper=0.1, cd=0.40, cdm=cd,
                 n=500.0, dia=0.003, ht=0.50, root_depth=nothing) -> VegetationInput

Eelgrass meadow between `depth_range` (m below `swl`); density `n` (stems/m²) ramps over
`depth_taper` m of depth inside each end. `cd`, `cdm`: drag coefficients; `dia`, `ht`: stem
diameter and height (m); `root_depth = nothing`: no uprooting. Use with `Vegetation(mode = 3)`.
"""
function nbs_eelgrass(x::Vector{Float64}, z::Vector{Float64};
                       depth_range::Tuple{Float64,Float64}=(0.2, 2.0), swl::Float64=0.0, depth_taper::Float64=0.1,
                       cd::Float64=0.40, cdm::Float64=cd, n::Float64=500.0, dia::Float64=0.003, ht::Float64=0.50,
                       root_depth::Union{Nothing,Float64}=nothing)
    _make_depth_veg(x, z; depth_lo=depth_range[1], depth_hi=depth_range[2], swl=swl, depth_taper=depth_taper,
                    cd=cd, cdm=cdm, n=n, dia=dia, ht=ht, root_depth=root_depth)
end

"""
    nbs_kelp(x, z; depth_range=(2.0, 6.0), swl=0.0, depth_taper=0.1, cd=0.30, cdm=cd,
             n=10.0, dia=0.05, ht=2.0, root_depth=nothing) -> VegetationInput

Kelp forest between `depth_range` (m below `swl`); arguments as `nbs_eelgrass`. Use with `Vegetation(mode = 3)`.
"""
function nbs_kelp(x::Vector{Float64}, z::Vector{Float64};
                   depth_range::Tuple{Float64,Float64}=(2.0, 6.0), swl::Float64=0.0, depth_taper::Float64=0.1,
                   cd::Float64=0.30, cdm::Float64=cd, n::Float64=10.0, dia::Float64=0.05, ht::Float64=2.0,
                   root_depth::Union{Nothing,Float64}=nothing)
    _make_depth_veg(x, z; depth_lo=depth_range[1], depth_hi=depth_range[2], swl=swl, depth_taper=depth_taper,
                    cd=cd, cdm=cdm, n=n, dia=dia, ht=ht, root_depth=root_depth)
end

"""
    nbs_beach_grass(x, z; x_start, x_end, cd=1.0, n=100.0, dia=0.01, ht=0.25, root_depth=0.15) -> VegetationInput
Beach grass over `[x_start, x_end]`; density tapers over 5 m at the edges.
"""
function nbs_beach_grass(x::Vector{Float64}, z::Vector{Float64};
                          x_start::Float64, x_end::Float64,
                          cd::Float64=1.0, n::Float64=100.0, dia::Float64=0.01, ht::Float64=0.25,
                          root_depth::Float64=0.15)
    _make_range_veg(x; x_start=x_start, x_end=x_end, cd=cd, n=n, dia=dia, ht=ht,
                    root_depth=root_depth)
end

"""
    nbs_dune_grass(x, z; x_start, x_end, cd=1.2, n=200.0, dia=0.004, ht=0.50, root_depth=0.30) -> VegetationInput
Dense foredune grass over `[x_start, x_end]`; density tapers over 5 m at the edges.
"""
function nbs_dune_grass(x::Vector{Float64}, z::Vector{Float64};
                         x_start::Float64, x_end::Float64,
                         cd::Float64=1.2, n::Float64=200.0, dia::Float64=0.004, ht::Float64=0.50,
                         root_depth::Float64=0.30)
    _make_range_veg(x; x_start=x_start, x_end=x_end, cd=cd, n=n, dia=dia, ht=ht,
                    root_depth=root_depth)
end

"""
    nbs_log_jam(x, z; x_center, width=15.0, cd=0.5, n=3.0, dia=0.15, ht=0.30, root_depth=nothing) -> VegetationInput
Large woody debris jam of `width` m centred at `x_center`; no uprooting unless `root_depth` is given.
"""
function nbs_log_jam(x::Vector{Float64}, z::Vector{Float64};
                      x_center::Float64, width::Float64=15.0,
                      cd::Float64=0.5, n::Float64=3.0, dia::Float64=0.15, ht::Float64=0.30,
                      root_depth::Union{Nothing,Float64}=nothing)
    _make_range_veg(x; x_start=x_center - width/2, x_end=x_center + width/2,
                    cd=cd, n=n, dia=dia, ht=ht, root_depth=root_depth)
end

"""
    nbs_breakwater(x, z; center_depth=3.0, width=30.0, crest_elev=0.5, side_slope=0.5,
                   swl=0.0, fill_below=100.0) -> (x, z_mod, hardbottom_z)

Breakwater, sill or reef: a trapezoid with a crest `width` m wide at `crest_elev`, centred where the
profile is `center_depth` below `swl`, sides of `side_slope` (rise over run). The floor is the
structure surface on its footprint and `fill_below` m below the lowest profile point elsewhere.
"""
function nbs_breakwater(x::Vector{Float64}, z::Vector{Float64};
                         center_depth::Float64=3.0, width::Float64=30.0, crest_elev::Float64=0.5,
                         side_slope::Float64=0.5, swl::Float64=0.0, fill_below::Float64=100.0)
    side_slope > 0.0 || throw(ArgumentError("nbs_breakwater: side_slope must be > 0 (rise over run), got $side_slope"))
    zt = swl - center_depth
    center_x = NaN
    for i in 1:length(x)-1
        if z[i] ≤ zt && z[i+1] > zt
            center_x = x[i] + (zt - z[i]) / (z[i+1] - z[i]) * (x[i+1] - x[i])
            break
        end
    end
    isnan(center_x) && throw(ArgumentError(
        "nbs_breakwater: the profile never reaches $(center_depth) m below swl = $swl " *
        "(z from $(minimum(z)) to $(maximum(z))); choose a center_depth on the profile"))
    z_mod = copy(z)
    zh = fill(minimum(z) - fill_below, length(x))
    for i in eachindex(x)
        s = crest_elev - max(abs(x[i] - center_x) - width / 2, 0.0) * side_slope
        if s > z[i]
            z_mod[i] = s
            zh[i] = s
        end
    end
    return copy(x), z_mod, zh
end

"""
    nbs_nourishment(x, z; volume, x_toe=nothing, berm_elev=nothing, closure_depth=6.0,
                    swl=0.0, toe_slope=0.1) -> (x, z_mod, placed_volume)

Beach nourishment by equilibrium-profile translation (Dean 1991; CEM Eq. V-4-6): the profile
between the closure depth and the dune toe moves seaward by `W = volume / (B + closure_depth)`,
B = toe height above `swl`. `volume`: m³/m; give the dune toe as `x_toe` or `berm_elev` (exactly
one); `toe_slope`: slope closing the fill at the closure depth. Returns the placed volume (m³/m).
"""
function nbs_nourishment(x::Vector{Float64}, z::Vector{Float64};
                          volume::Real, x_toe::Union{Nothing,Real}=nothing, berm_elev::Union{Nothing,Real}=nothing,
                          closure_depth::Real=6.0, swl::Real=0.0, toe_slope::Real=0.1)
    volume > 0 || throw(ArgumentError("nbs_nourishment: volume must be > 0 m³/m"))
    (x_toe === nothing) == (berm_elev === nothing) && throw(ArgumentError(
        "nbs_nourishment: give the dune toe either as x_toe or as berm_elev (exactly one)"))
    if x_toe === nothing
        js = findfirst(>=(swl), z)
        js === nothing && throw(ArgumentError("nbs_nourishment: the profile never rises above swl = $swl"))
        k = findfirst(i -> z[i] >= berm_elev, js:length(z))
        k === nothing && throw(ArgumentError("nbs_nourishment: the profile never reaches berm_elev = $berm_elev"))
        i = js + k - 1
        x_toe = i == 1 ? x[1] : x[i-1] + (berm_elev - z[i-1]) / (z[i] - z[i-1]) * (x[i] - x[i-1])
    end
    (x[1] <= x_toe <= x[end]) || throw(ArgumentError("nbs_nourishment: x_toe = $x_toe is outside the profile"))
    B = interp1(x, z, Float64(x_toe))
    B > swl || throw(ArgumentError("nbs_nourishment: the dune toe ($B m) must be above swl = $swl"))
    zc = swl - closure_depth
    Wd = volume / (B - swl + closure_depth)
    zs = [xi + Wd <= x_toe ? interp1(x, z, xi + Wd) : B for xi in x]
    z_mod = copy(z)
    for i in eachindex(x)
        (x[i] <= x_toe && zs[i] > zc) && (z_mod[i] = max(z[i], zs[i]))
    end
    i0 = findfirst(i -> x[i] <= x_toe && zs[i] > zc && zs[i] > z[i], eachindex(x))
    if i0 !== nothing && i0 > 1
        xe = x[i0]; ze = z_mod[i0]
        for i in (i0-1):-1:1
            zt = ze - (xe - x[i]) * toe_slope
            zt > z[i] || break
            z_mod[i] = zt
        end
    end
    placed = 0.0
    for i in 1:length(x)-1
        placed += 0.5 * (max(z_mod[i] - z[i], 0.0) + max(z_mod[i+1] - z[i+1], 0.0)) * (x[i+1] - x[i])
    end
    return copy(x), z_mod, placed
end

"""
    _taper(x, x_lo, x_hi, taper_width) -> Float64

Smooth tanh taper: `0.5*(tanh((x-lo)/tw) - tanh((x-hi)/tw))`.
"""
function _taper(xi::Float64, x_lo::Float64, x_hi::Float64, tw::Float64)
    tw = max(tw, 0.1)
    return 0.5 * (tanh((xi - x_lo) / tw) - tanh((xi - x_hi) / tw))
end

function _inner_taper(v::Float64, lo::Float64, hi::Float64, tw::Float64)
    (v <= lo || v >= hi) && return 0.0
    tw = min(tw, 0.5 * (hi - lo))
    tw <= 0.0 && return 1.0
    r(a) = a >= tw ? 1.0 : 0.5 * (1.0 - cos(π * a / tw))
    return r(v - lo) * r(hi - v)
end

const DEFAULT_TAPER_WIDTH = 5.0

function _make_depth_veg(x, z; depth_lo, depth_hi, swl=0.0, depth_taper=0.1, cd, cdm=cd, n, dia, ht,
                          root_depth::Union{Nothing,Float64}=nothing)
    np = length(x)
    vegn = zeros(np, 1); vegb = zeros(np, 1)
    vegd = zeros(np, 1); vegh = zeros(np, 1)
    vegrd = zeros(np, 1); vegrh = zeros(np, 1)
    rd = root_depth === nothing ? 0.0 : root_depth
    for i in 1:np
        depth = swl - z[i]
        w = _inner_taper(depth, depth_lo, depth_hi, depth_taper)
        if w > 0.0
            vegn[i, 1] = n * w; vegb[i, 1] = dia
            vegd[i, 1] = ht; vegh[i, 1] = ht
            vegrd[i, 1] = rd; vegrh[i, 1] = rd
        end
    end
    return VegetationInput(vegcd=cd, vegcdm=cdm, vegn=vegn, vegb=vegb,
                           vegd=vegd, vegh=vegh, vegrd=vegrd, vegrh=vegrh, uproot=root_depth !== nothing)
end

function _make_range_veg(x; x_start, x_end, cd, n, dia, ht,
                          taper_width=DEFAULT_TAPER_WIDTH,
                          root_depth::Union{Nothing,Float64}=nothing)
    np = length(x)
    vegn = zeros(np, 1); vegb = zeros(np, 1)
    vegd = zeros(np, 1); vegh = zeros(np, 1)
    vegrd = zeros(np, 1); vegrh = zeros(np, 1)
    rd = root_depth === nothing ? 0.0 : root_depth
    for i in 1:np
        w = _taper(x[i], x_start, x_end, taper_width)
        if w > 0.01
            vegn[i, 1] = n * w; vegb[i, 1] = dia
            vegd[i, 1] = ht; vegh[i, 1] = ht
            vegrd[i, 1] = rd; vegrh[i, 1] = rd
        end
    end
    return VegetationInput(vegcd=cd, vegcdm=cd, vegn=vegn, vegb=vegb,
                           vegd=vegd, vegh=vegh, vegrd=vegrd, vegrh=vegrh, uproot=root_depth !== nothing)
end


"""
    nbs_gravel_revetment(x, z; thickness=1.0, Dn50=0.05, porosity=0.4,
                          x_start=nothing, x_end=nothing) -> (porous_z, PorousInput, hardbottom_z)

Immobile stone revetment: returns the layer bottom `porous_z`, the `PorousInput` (pass it as
`Structures(porous = por)`) and the erosion floor (the stone surface inside the range, `-Inf`
outside). In FORTRAN mode, with `Structures(stone_on_sand)`, a wire mesh or clay, pass
`hardbottom_z = porous_z` instead.
- `thickness`: stone layer thickness (m)
- `Dn50`: nominal stone diameter (m)
- `porosity`: pore fraction (0–1)
- `x_start`, `x_end`: cross-shore extent (m); default: the whole bed above the offshore flat
"""
function nbs_gravel_revetment(x::Vector{Float64}, z::Vector{Float64};
                               thickness::Float64=1.0,
                               Dn50::Float64=0.05,
                               porosity::Float64=0.4,
                               x_start::Union{Nothing,Float64}=nothing,
                               x_end::Union{Nothing,Float64}=nothing)
    np = length(x)
    porous_z = copy(z)
    hardbottom_z = fill(-Inf, np)

    z_flat = minimum(z[1:min(50, np)])
    xs = x_start === nothing ? x[findfirst(zi -> zi > z_flat + 0.01, z)] : x_start
    xe = x_end === nothing ? x[end] : x_end

    for i in 1:np
        if x[i] >= xs && x[i] <= xe
            porous_z[i] = z[i] - thickness
            hardbottom_z[i] = z[i]
        end
    end

    por = PorousInput(x, porous_z; porosity=porosity, stone_diameter=Dn50, ztop=copy(z))
    return porous_z, por, hardbottom_z
end


"""
    nbs_thermosyphon(x; x_start, x_end, Q_peak=100.0, spacing=3.0, radius=3.0) -> Vector{Float64}

Passive thermosyphon array: heat extraction rate (W/m²) at the profile points `x`, for
`Thermal(Q_thermosyphon = Q)`. Q(x) = Σ_pipes Q_peak · exp(-(x - x_pipe)² / radius²).
- `Q_peak`: peak extraction at a pipe (W/m²)
- `spacing`: pipe spacing within `[x_start, x_end]` (m)
- `radius`: cross-shore influence radius (m)
"""
function nbs_thermosyphon(x::Vector{Float64};
                           x_start::Float64, x_end::Float64,
                           Q_peak::Float64=100.0,
                           spacing::Float64=3.0,
                           radius::Float64=3.0)
    np = length(x)
    Q = zeros(Float64, np)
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

Sod or moss insulation: thermal resistance `thickness / k_sod` (m²·K/W) at the profile points `x`
inside `[x_start, x_end]`, for `Thermal(R_insulation = R)`.
- `thickness`: mat thickness (m)
- `k_sod`: thermal conductivity (W/m/K)
"""
function nbs_sod_insulation(x::Vector{Float64};
                             x_start::Float64, x_end::Float64,
                             thickness::Float64=0.15,
                             k_sod::Float64=0.15)
    np = length(x)
    R = zeros(Float64, np)
    R_val = thickness / k_sod
    @inbounds for i in 1:np
        if x[i] >= x_start && x[i] <= x_end
            R[i] = R_val
        end
    end
    return R
end
