# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

import BasicModelInterface as BMI

"""
    CshoreBMI

BMI wrapper around a `CshoreConfig` and `CshoreState`. `itime`: the BC window just advanced
(0 before the first `BMI.update`); `writer`: optional NetCDF output.
"""
mutable struct CshoreBMI
    config::CshoreConfig
    state::CshoreState
    itime::Int
    writer::Union{Nothing,NetcdfWriter}
end

"""
    CshoreBMI(config::CshoreConfig; outfile=nothing, output_interval_s=0.0)

Build the BMI model; `outfile` opens a NetCDF writer, written every `output_interval_s` seconds.
"""
function CshoreBMI(config::CshoreConfig;
                   outfile::Union{Nothing,AbstractString}=nothing,
                   output_interval_s::Real=0.0,
                   outdir::AbstractString=".")
    state = initialize_state(config)
    outfile === nothing && return CshoreBMI(config, state, 0, nothing)
    writer = lock(NETCDF_IO_LOCK) do
        w = open_netcdf(joinpath(outdir, outfile), config, state; output_interval_s=output_interval_s)
        try
            write_step!(w, state, state.time)
        catch
            close_netcdf!(w)
            rethrow()
        end
        w
    end
    return CshoreBMI(config, state, 0, writer)
end

const _BMI_VAR_GETTERS = Dict{String, Function}()
const _BMI_VAR_UNITS   = Dict{String, String}()
const _BMI_VAR_CFNAMES = Dict{String, String}()
const _BMI_VAR_GRIDS   = Dict{String, Int}()

"""
BMI grids: 0 = the profile nodes (rank 1); 1 = node x grain size (rank 2, shape `[nf, nodes]`, the node index
varying fastest), for the per-fraction fields; 2 = the boundary-condition windows (rank 1, a `vector` grid of
`ntime` values), for the boundary series `wangbc`, `hrmsbc`, `swlbc`.
"""
const _BMI_GRIDS = (0, 1, 2)

function _register_bmi_var!(name::AbstractString, getter::Function,
                             units::AbstractString, cfname::AbstractString; grid::Int = 0)
    _BMI_VAR_GETTERS[name] = getter
    _BMI_VAR_UNITS[name]   = units
    _BMI_VAR_CFNAMES[name] = cfname
    _BMI_VAR_GRIDS[name]   = grid
    return nothing
end

function _register_bmi_vars!()
    empty!(_BMI_VAR_GETTERS); empty!(_BMI_VAR_UNITS); empty!(_BMI_VAR_CFNAMES); empty!(_BMI_VAR_GRIDS)

    _register_bmi_var!("zb",       m -> view(m.state.zb,     1:m.state.jmax[1], 1),
                       "m",       "")
    _register_bmi_var!("hrms",     m -> view(m.state.hrms,   1:m.state.jmax[1]),
                       "m",       "sea_surface_wave_rms_height")
    _register_bmi_var!("h",        m -> view(m.state.h,      1:m.state.jmax[1]),
                       "m",       "sea_water_depth")
    _register_bmi_var!("wsetup",   m -> view(m.state.wsetup, 1:m.state.jmax[1]),
                       "m",       "sea_surface_wave_setup")
    _register_bmi_var!("sigma",    m -> view(m.state.sigma,  1:m.state.jmax[1]),
                       "m",       "")
    _register_bmi_var!("umean",    m -> view(m.state.umean,  1:m.state.jmax[1]),
                       "m s-1",   "sea_water_x_velocity")
    _register_bmi_var!("ustd",     m -> view(m.state.ustd,   1:m.state.jmax[1]),
                       "m s-1",   "")
    _register_bmi_var!("qbreak",   m -> view(m.state.qbreak, 1:m.state.jmax[1]),
                       "1",       "")

    _register_bmi_var!("vmean",    m -> view(m.state.vmean,  1:m.state.jmax[1]),
                       "m s-1",   "sea_water_y_velocity")
    _register_bmi_var!("vstd",     m -> view(m.state.vstd,   1:m.state.jmax[1]),
                       "m s-1",   "")

    _register_bmi_var!("qbx",      m -> view(m.state.qbx,    1:m.state.jmax[1], :),
                       "m2 s-1",  ""; grid = 1)
    _register_bmi_var!("qsx",      m -> view(m.state.qsx,    1:m.state.jmax[1], :),
                       "m2 s-1",  ""; grid = 1)
    _register_bmi_var!("q_total",  m -> view(m.state.q_total, 1:m.state.jmax[1]),
                       "m2 s-1",  "")

    _register_bmi_var!("qby",      m -> view(m.state.qby,    1:m.state.jmax[1], :),
                       "m2 s-1",  ""; grid = 1)
    _register_bmi_var!("qsy",      m -> view(m.state.qsy,    1:m.state.jmax[1], :),
                       "m2 s-1",  ""; grid = 1)
    _register_bmi_var!("qby_total", m -> view(m.state.qby_total, 1:m.state.jmax[1]),
                       "m2 s-1",  "")

    _register_bmi_var!("bed_mass", m -> view(m.state.bed_mass, 1:m.state.jmax[1], 1, :),
                       "kg m-2",  ""; grid = 1)

    _register_bmi_var!("wangbc",   m -> m.config.boundary.wangbc,
                       "degree",  ""; grid = 2)
    _register_bmi_var!("swlbc",    m -> m.config.boundary.swlbc,
                       "m",       "sea_surface_height_above_mean_sea_level"; grid = 2)
    _register_bmi_var!("hrmsbc",   m -> m.config.boundary.hrmsbc,
                       "m",       "sea_surface_wave_rms_height"; grid = 2)

    return nothing
end


"""
    bmi_inject_dzb!(m, dzb)

Add `dzb[j]` (m, positive = deposition) to `state.zb` and rescale `state.bed_mass` proportionally.
"""
function bmi_inject_dzb!(m::CshoreBMI, dzb::AbstractVector{Float64})
    l      = 1
    nn     = m.state.jmax[l]
    sed    = sediment(m.config.user)
    sporo  = sed.sporo1
    nf     = nfractions(multifraction(m.config.user))
    nlyr   = m.config.user.initial.composition.nlayers

    length(dzb) >= nn || error("dzb length $(length(dzb)) < jmax=$nn")

    @inbounds for j in 1:nn
        Δz = dzb[j]
        iszero(Δz) && continue

        m.state.zb[j, l] += Δz

        total_mass = 0.0
        @inbounds for k in 1:nf, lyr in 1:nlyr
            total_mass += m.state.bed_mass[j, lyr, k]
        end

        if total_mass > 1e-10
            delta_mass = Δz * sed.sg * 1000.0 * sporo
            scale      = (total_mass + delta_mass) / total_mass
            @inbounds for k in 1:nf, lyr in 1:nlyr
                m.state.bed_mass[j, lyr, k] = max(0.0, m.state.bed_mass[j, lyr, k] * scale)
            end
        end
    end
    return nothing
end

"""
    bmi_inject_dmass!(m, dmass)

Add a per-fraction mass change `dmass[j,k]` (kg/m², positive = deposit; `(nn, nf)`) to the bed and
move `zb` by `Σ_k dmass[j,k] / (ρ_s · sporo)`.
"""
function bmi_inject_dmass!(m::CshoreBMI, dmass::AbstractMatrix{Float64})
    l      = 1
    nn     = m.state.jmax[l]
    sed    = sediment(m.config.user)
    sporo  = sed.sporo1
    rho_s  = sed.sg * 1000.0
    nf     = nfractions(multifraction(m.config.user))

    size(dmass, 1) >= nn ||
        error("dmass first dim $(size(dmass,1)) < jmax=$nn")
    size(dmass, 2) == nf ||
        error("dmass second dim $(size(dmass,2)) ≠ nfractions=$nf")

    nl =size(m.state.bed_mass, 2)
    @inbounds for j in 1:nn
        sum_dm = 0.0
        for k in 1:nf
            dm = dmass[j, k]
            iszero(dm) && continue
            if dm > 0.0
                m.state.bed_mass[j, nl, k] += dm
                sum_dm += dm
            else
                need = -dm; taken = 0.0
                for il in nl:-1:1
                    avail = m.state.bed_mass[j, il, k]
                    avail <= 0.0 && continue
                    take = min(avail, need - taken)
                    m.state.bed_mass[j, il, k] = avail - take
                    taken += take
                    taken >= need && break
                end
                sum_dm += dm
            end
        end
        if sum_dm != 0.0
            m.state.zb[j, l] += sum_dm / (rho_s * sporo)
        end
    end
    return nothing
end

"""
    bmi_compute_qby_total!(m)

Set `state.qby_total[j] = Σ_k (qby[j,k] + qsy[j,k]) / sporo`. Call before reading "qby_total".
"""
function bmi_compute_qby_total!(m::CshoreBMI)
    sporo = sediment(m.config.user).sporo1
    nn    = m.state.jmax[1]
    nf    = nfractions(multifraction(m.config.user))
    @inbounds for j in 1:nn
        s = 0.0
        for k in 1:nf
            s += m.state.qby[j, k] + m.state.qsy[j, k]
        end
        m.state.qby_total[j] = s / sporo
    end
    return nothing
end

_register_bmi_vars!()

BMI.get_component_name(::CshoreBMI) = "CSHORE.jl"
"""
    BMI.initialize(::Type{CshoreBMI}, config_file) -> CshoreBMI

Not implemented: use `CshoreBMI(cfg)` with a programmatic config.
"""
function BMI.initialize(::Type{CshoreBMI}, config_file::AbstractString)
    error("BMI.initialize(CshoreBMI, \"$config_file\"): file-based initialization " *
          "not yet implemented. Use `CshoreBMI(cfg)` with a programmatic config.")
end

function BMI.update(m::CshoreBMI)
    nw = _n_windows(m.config)
    next_itime = m.itime + 1
    if next_itime > nw
        error("BMI.update: cannot advance past the last boundary window " *
              "(itime=$(m.itime), windows=$nw). Use get_end_time to check.")
    end
    step_bc_window!(m.state, m.config, next_itime)
    m.itime = next_itime
    check_mass_budget!(m.state, m.config, next_itime)
    m.writer !== nothing && lock(NETCDF_IO_LOCK) do
        maybe_write_step!(m.writer, m.state, m.state.time)
    end
    return nothing
end

function BMI.update_until(m::CshoreBMI, t::Real)
    while m.state.time < t - 1e-9 && m.itime < _n_windows(m.config)
        BMI.update(m)
    end
    return nothing
end

"""
    BMI.finalize(m)

Write the last state if the output interval skipped it (as `run_simulation!`) and close the NetCDF file.
"""
function BMI.finalize(m::CshoreBMI)
    w = m.writer
    w === nothing && return nothing
    m.writer = nothing
    lock(NETCDF_IO_LOCK) do
        try
            m.state.time > w.last_write_time + 1e-9 && write_step!(w, m.state, m.state.time)
        finally
            close_netcdf!(w)
        end
    end
    return nothing
end


BMI.get_input_var_names(::CshoreBMI)  = collect(keys(_BMI_VAR_GETTERS))
BMI.get_output_var_names(::CshoreBMI) = collect(keys(_BMI_VAR_GETTERS))
BMI.get_input_item_count(::CshoreBMI)  = length(_BMI_VAR_GETTERS)
BMI.get_output_item_count(::CshoreBMI) = length(_BMI_VAR_GETTERS)

function BMI.get_var_grid(m::CshoreBMI, name::AbstractString)
    haskey(_BMI_VAR_GETTERS, name) || _unknown_var(name)
    return _BMI_VAR_GRIDS[name]
end

function BMI.get_var_type(m::CshoreBMI, name::AbstractString)
    haskey(_BMI_VAR_GETTERS, name) || _unknown_var(name)
    return "float64"
end

function BMI.get_var_units(m::CshoreBMI, name::AbstractString)
    haskey(_BMI_VAR_UNITS, name) || _unknown_var(name)
    return _BMI_VAR_UNITS[name]
end

BMI.get_var_itemsize(m::CshoreBMI, name::AbstractString) = 8

function BMI.get_var_nbytes(m::CshoreBMI, name::AbstractString)
    haskey(_BMI_VAR_GETTERS, name) || _unknown_var(name)
    arr = _BMI_VAR_GETTERS[name](m)
    return length(arr) * 8
end

function BMI.get_var_location(m::CshoreBMI, name::AbstractString)
    haskey(_BMI_VAR_GETTERS, name) || _unknown_var(name)
    return _BMI_VAR_GRIDS[name] == 2 ? "none" : "node"
end


BMI.get_current_time(m::CshoreBMI) = m.state.time
BMI.get_start_time(m::CshoreBMI)   = first(m.config.user.forcing.time)
BMI.get_end_time(m::CshoreBMI)     = _run_end_time(m.config)
BMI.get_time_units(m::CshoreBMI)   = "s"

"""
    BMI.get_time_step(m)

The last adaptive morphological sub-step (`state.delt`); the coupling interval is the BC window.
"""
BMI.get_time_step(m::CshoreBMI) = m.state.delt


function BMI.get_value(m::CshoreBMI, name::AbstractString, dest::AbstractArray)
    haskey(_BMI_VAR_GETTERS, name) || _unknown_var(name)
    arr = _BMI_VAR_GETTERS[name](m)
    copyto!(dest, vec(arr))
    return dest
end

"""
    BMI.get_value_ptr(m, name) -> AbstractArray

A `view` into the state array (no copy).
"""
function BMI.get_value_ptr(m::CshoreBMI, name::AbstractString)
    haskey(_BMI_VAR_GETTERS, name) || _unknown_var(name)
    return _BMI_VAR_GETTERS[name](m)
end

function BMI.get_value_at_indices(m::CshoreBMI, name::AbstractString,
                                   dest::AbstractArray, inds::AbstractArray)
    haskey(_BMI_VAR_GETTERS, name) || _unknown_var(name)
    arr = vec(_BMI_VAR_GETTERS[name](m))
    for (k, i) in enumerate(inds)
        dest[k] = arr[i]
    end
    return dest
end

function BMI.set_value(m::CshoreBMI, name::AbstractString, src::AbstractArray)
    haskey(_BMI_VAR_GETTERS, name) || _unknown_var(name)
    arr = _BMI_VAR_GETTERS[name](m)
    vec(arr) .= vec(src)
    return nothing
end

function BMI.set_value_at_indices(m::CshoreBMI, name::AbstractString,
                                    inds::AbstractArray, src::AbstractArray)
    haskey(_BMI_VAR_GETTERS, name) || _unknown_var(name)
    arr = vec(_BMI_VAR_GETTERS[name](m))
    for (k, i) in enumerate(inds)
        arr[i] = src[k]
    end
    return nothing
end


function _check_grid(grid::Int)
    grid in _BMI_GRIDS || error("CshoreBMI grids are 0 (profile nodes), 1 (node x grain size) and 2 (boundary windows); got $grid")
end

_bmi_nf(m::CshoreBMI) = size(m.state.qbx, 2)

BMI.get_grid_rank(m::CshoreBMI, grid::Int) = (_check_grid(grid); grid == 1 ? 2 : 1)
BMI.get_grid_size(m::CshoreBMI, grid::Int) =
    (_check_grid(grid); grid == 0 ? m.state.jmax[1] : grid == 1 ? m.state.jmax[1] * _bmi_nf(m) : length(m.config.boundary.timebc))
BMI.get_grid_type(m::CshoreBMI, grid::Int) =
    (_check_grid(grid); grid == 2 ? "vector" : grid == 1 || is_telescoping(m.config.grid) ? "rectilinear" : "uniform_rectilinear")

function BMI.get_grid_shape(m::CshoreBMI, grid::Int, shape::AbstractArray)
    _check_grid(grid)
    if grid == 1
        shape[1] = _bmi_nf(m); shape[2] = m.state.jmax[1]
    else
        shape[1] = BMI.get_grid_size(m, grid)
    end
    return shape
end

function BMI.get_grid_spacing(m::CshoreBMI, grid::Int, spacing::AbstractArray)
    _check_grid(grid)
    grid == 0 || error("get_grid_spacing: grid $grid is not uniform_rectilinear")
    is_telescoping(m.config.grid) && throw(ArgumentError(
        "get_grid_spacing: grid is telescoping (dx_fine > 0) and has no " *
        "uniform spacing — use BMI.get_grid_x for node coordinates"))
    spacing[1] = m.config.grid.dx
    return spacing
end

function BMI.get_grid_origin(m::CshoreBMI, grid::Int, origin::AbstractArray)
    _check_grid(grid)
    grid == 0 || error("get_grid_origin: grid $grid is not uniform_rectilinear")
    origin[1] = m.state.xb[1]
    return origin
end

function BMI.get_grid_x(m::CshoreBMI, grid::Int, x::AbstractArray)
    _check_grid(grid)
    grid == 2 && error("get_grid_x: grid 2 holds the boundary windows, which have no x (their start times are " *
                       "the forcing times)")
    nn = m.state.jmax[1]
    copyto!(x, view(m.state.xb, 1:nn))
    return x
end

"""
    BMI.get_grid_y(m, grid, y)

Grid 1: the grain sizes (m), its second axis. Grids 0 and 2 have no y (`y` is returned unchanged).
"""
function BMI.get_grid_y(m::CshoreBMI, grid::Int, y::AbstractArray)
    _check_grid(grid)
    grid == 1 && copyto!(y, m.config.user.initial.composition.grain_sizes)
    return y
end
function BMI.get_grid_z(m::CshoreBMI, grid::Int, z::AbstractArray)
    _check_grid(grid); return z
end

const _UNSTRUCT_ERR = "CshoreBMI uses a uniform_rectilinear grid; " *
                     "unstructured topology methods are not implemented."
BMI.get_grid_node_count(m::CshoreBMI, grid::Int)     = error(_UNSTRUCT_ERR)
BMI.get_grid_edge_count(m::CshoreBMI, grid::Int)     = error(_UNSTRUCT_ERR)
BMI.get_grid_face_count(m::CshoreBMI, grid::Int)     = error(_UNSTRUCT_ERR)
BMI.get_grid_edge_nodes(m::CshoreBMI, grid, edges)   = error(_UNSTRUCT_ERR)
BMI.get_grid_face_edges(m::CshoreBMI, grid, edges)   = error(_UNSTRUCT_ERR)
BMI.get_grid_face_nodes(m::CshoreBMI, grid, nodes)   = error(_UNSTRUCT_ERR)
BMI.get_grid_nodes_per_face(m::CshoreBMI, grid, nf)  = error(_UNSTRUCT_ERR)


function _unknown_var(name::AbstractString)
    known = join(sort!(collect(keys(_BMI_VAR_GETTERS))), ", ")
    error("Unknown BMI variable \"$name\". Known variables: $known")
end
