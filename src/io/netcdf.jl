# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    NetcdfWriter

The open NCDataset `ds`, the time-slice index `it`, `last_write_time` (s), `output_interval_s`, the flags
selecting the optional variables, the number of lines `nl` and the buffer `buf` of a single-line run.
"""
mutable struct NetcdfWriter
    ds::NCDataset
    it::Int
    last_write_time::Float64
    output_interval_s::Float64
    has_multifraction::Bool
    has_thermal::Bool
    write_composition::Bool
    write_T_profile::Bool
    write_transport::Bool
    write_runup_stats::Bool
    has_provenance::Bool
    nl::Int
    transmission::Bool
    buf::LineOutput
end

const _LINE_NODE_VARS = ("hrms", "h", "wsetup", "sigma", "umean", "ustd", "vmean", "qbreak", "q_total")

"""
    _line_output!(o, state, l, transmission) -> o

Copy line `l`'s output fields from the shared arrays into `o`. As cshore.f OUTPUT, the wave fields
(`qbreak`) end at JR and the mean flow (`h`, `wsetup`, `sigma`, `hrms`, `umean`, `ustd`, `vmean`) at
JDRY (`jmax` with transmission past the crest); landward of that, and of `jmax`, NaN.
"""
function _line_output!(o::LineOutput, state::CshoreState, l::Int, transmission::Bool)
    nx = size(o.v, 1)
    jm = min(state.jmax[l], nx)
    jr = clamp(state.jr, 0, jm)
    jd = transmission && state.jsl < state.jmax[l] ? jm : clamp(max(state.jr, state.jdry), 0, jm)
    arrs = (state.hrms, state.h, state.wsetup, state.sigma, state.umean, state.ustd, state.vmean,
            state.qbreak, state.q_total)
    for (c, a) in enumerate(arrs)
        jl = c == 8 ? jr : c == 9 ? jm : jd
        @inbounds for j in 1:nx
            o.v[j, c] = j <= jl ? a[j] : NaN
        end
    end
    @inbounds for k in 1:size(o.qbx, 2), j in 1:nx
        o.qbx[j, k] = j <= jm ? state.qbx[j, k] : NaN
        o.qsx[j, k] = j <= jm ? state.qsx[j, k] : NaN
    end
    j_run = state.jdry > 0 ? state.jdry : state.jswl[l]
    ok = 0 < j_run <= jm
    o.s[1] = ok ? state.xb[j_run] : NaN
    o.s[2] = ok ? state.zb[j_run, l] : NaN
    o.s[3] = state.qotf
    o.s[4] = state.r2p; o.s[5] = state.r1p; o.s[6] = state.r13
    o.s[7] = state.rkappa; o.s[8] = state.potf; o.s[9] = state.runup_swl
    return o
end

function _attrs(units::String, longname::String, standard::String="")
    a = Pair{String,Any}[
        "units"     => units,
        "long_name" => longname,
    ]
    isempty(standard) || push!(a, "standard_name" => standard)
    return a
end

const NETCDF_IO_LOCK = ReentrantLock()

const _H5ESET_AUTO = Ref{Ptr{Cvoid}}(C_NULL)

"""
    _quiet_hdf5_errors()

Turn off HDF5's automatic error printing on the calling thread. netCDF-C turns it off on the thread that loads
it; on any other thread HDF5 prints a diagnostic stack when netCDF probes an output file that does not exist yet
(an `ensemble_run` member on a worker thread). Does nothing if the HDF5 library cannot be found.
"""
function _quiet_hdf5_errors()
    if _H5ESET_AUTO[] == C_NULL
        J = NCDatasets.NetCDF_jll
        isdefined(J, :HDF5_jll) || return nothing
        h = Base.Libc.Libdl.dlopen(J.HDF5_jll.libhdf5; throw_error = false)
        h === nothing && return nothing
        f = Base.Libc.Libdl.dlsym(h, :H5Eset_auto2; throw_error = false)
        f === nothing && return nothing
        _H5ESET_AUTO[] = f
    end
    ccall(_H5ESET_AUTO[], Cint, (Int64, Ptr{Cvoid}, Ptr{Cvoid}), 0, C_NULL, C_NULL)
    return nothing
end

"""
    open_netcdf(path, config, state; output_interval_s=0.0) -> NetcdfWriter

Create the NetCDF file at `path`; close it with `close_netcdf!`. `output_interval_s` is the minimum time (s)
between slices written by `maybe_write_step!` (0 = every call). `write_composition` (`bed_mass`, `d50_*`),
`write_T_profile`, `write_transport` (`qbx`, `qsx`) and `write_runup_stats` switch the optional variables.
A multi-line run adds a `line` dimension before `time` to every per-line variable; `x` spans the longest
line. Hydrodynamic fields are NaN landward of the last node the window computed (and past a line's end).
"""
function open_netcdf(path::AbstractString, config::CshoreConfig, state::CshoreState;
                     output_interval_s::Real=0.0,
                     write_composition::Bool=true,
                     write_T_profile::Bool=true,
                     write_transport::Bool=true,
                     write_runup_stats::Bool=true,
                     provenance::Union{ProvenanceConfig,Nothing}=nothing,
                     prov_state::Union{ProvenanceState,Nothing}=nothing)
    _quiet_hdf5_errors()
    ds = NCDataset(path, "c"; format=:netcdf4)
    nl = config.grid.nl
    nn = maximum(view(state.jmax, 1:nl))
    nf = nfractions(multifraction(config.user))
    nlayers = config.user.initial.composition.nlayers
    D(dims...) = nl > 1 ? (dims..., "line", "time") : (dims..., "time")
    defz(args...; kw...) = defVar(ds, args...; deflatelevel = 1, shuffle = true, kw...)

    defDim(ds, "x", nn)
    defDim(ds, "fraction", nf)
    defDim(ds, "layer", nlayers)
    nl > 1 && defDim(ds, "line", nl)
    defDim(ds, "time", Inf)

    ds.attrib["title"]       = "CSHORE.jl simulation output"
    ds.attrib["Conventions"] = "CF-1.10"
    ds.attrib["source"]      = "CSHORE.jl v$(pkgversion(@__MODULE__)) (Julia port of CSHORE USACE)"
    ds.attrib["history"]     = string("Created ",
        Dates.format(now(UTC), "yyyy-mm-ddTHH:MM:SS"), " UTC by CSHORE.jl")
    ds.attrib["institution"] = "CSHORE.jl project"
    _provenance_attribs!(ds, config)
    ds.attrib["model_dx"]            = config.grid.dx
    if is_telescoping(config.grid)
        ds.attrib["model_dx_fine"]           = config.grid.dx_fine
        ds.attrib["model_refine_x0"]         = config.grid.refine_x0
        ds.attrib["model_refine_x1"]         = config.grid.refine_x1
        ds.attrib["model_transition_length"] = config.grid.transition_length
    end
    ds.attrib["model_gamma"]         = config.user.hydro.breaking.gamma
    ds.attrib["model_iprofl"]        = profile_mode(config.user)
    ds.attrib["model_iangle"]        = Int(config.user.hydro.angle)
    ds.attrib["model_nfractions"]    = nf
    ds.attrib["model_nlayers"]       = nlayers
    if is_morphodynamic(config.user)
        ds.attrib["sediment_d50_m"]    = sediment(config.user).d50
        ds.attrib["sediment_porosity"] = 1.0 - sediment(config.user).sporo1
    end
    if nf > 1
        ds.attrib["grain_sizes_m"] = collect(config.user.initial.composition.grain_sizes)
    end
    ds.attrib["max_dzb_per_step"] = config.user.numerics.max_dzb_per_step

    xv = defVar(ds, "x", Float64, ("x",); attrib = [
        "units"         => "m",
        "long_name"     => "cross-shore distance",
        "standard_name" => "projection_x_coordinate",
        "axis"          => "X",
    ])
    xv[:] = view(state.xb, 1:nn)

    defVar(ds, "time", Float64, ("time",); attrib = [
        "units"         => "s",
        "long_name"     => "model time in seconds, on the time axis of the forcing (not a date)",
        "standard_name" => "time",
        "axis"          => "T",
    ])

    if nf > 1
        fv = defVar(ds, "fraction", Float64, ("fraction",); attrib = [
            "units"     => "m",
            "long_name" => "grain diameter per fraction",
        ])
        fv[:] = collect(config.user.initial.composition.grain_sizes)
    end

    layer_v = defVar(ds, "layer", Int32, ("layer",); attrib = [
        "long_name" => "bed layer index (1 = surface)",
    ])
    layer_v[:] = collect(Int32, 1:nlayers)
    if nl > 1
        line_v = defVar(ds, "line", Int32, ("line",); attrib = [
            "long_name" => "cross-shore line (cshore.f L; InitialConditions.lines order)",
        ])
        line_v[:] = collect(Int32, 1:nl)
    end

    defz("zb", Float64, D("x"); attrib =
        _attrs("m", "bed elevation"))
    defz("hrms", Float64, D("x"); attrib =
        _attrs("m", "RMS wave height", "sea_surface_wave_rms_height"))
    defz("h", Float64, D("x"); attrib =
        _attrs("m", "total water depth", "sea_water_depth"))
    defz("wsetup", Float64, D("x"); attrib =
        _attrs("m", "wave setup"))
    defz("sigma", Float64, D("x"); attrib =
        _attrs("m", "wave standard deviation (Hrms / √8)"))
    defz("umean", Float64, D("x"); attrib =
        _attrs("m s-1", "mean cross-shore velocity (undertow)", "sea_water_x_velocity"))
    defz("ustd", Float64, D("x"); attrib =
        _attrs("m s-1", "cross-shore velocity standard deviation (orbital)"))
    defz("vmean", Float64, D("x"); attrib =
        _attrs("m s-1", "mean alongshore velocity (longshore current)", "sea_water_y_velocity"))
    defz("qbreak", Float64, D("x"); attrib =
        _attrs("1", "fraction of breaking waves"))
    defz("q_total", Float64, D("x"); attrib =
        _attrs("m2 s-1", "total cross-shore sediment transport (summed over fractions)"))
    defz("gw_eta", Float64, D("x"); attrib = [
        "units"      => "m",
        "long_name"  => "beach groundwater water-table elevation above datum " *
                        "(GroundwaterConfig Boussinesq model); " *
                        "zero everywhere when groundwater_model(config.user) is nothing",
        "_FillValue" => NaN,
    ])
    defz("theta", Float64, D("x"); attrib = [
        "units"      => "1",
        "long_name"  => "volumetric surface moisture content (Van Genuchten retention curve); " *
                        "feeds aeolian transport threshold when GroundwaterConfig is active; " *
                        "zero everywhere when groundwater_model(config.user) is nothing",
        "_FillValue" => NaN,
    ])

    defz("runup_x", Float64, D(); attrib = [
        "units"     => "m",
        "long_name" => "cross-shore position of wave runup / swash limit " *
                       "(jdry node: landward limit of the swash zone)",
        "_FillValue" => NaN,
    ])
    defz("runup_z", Float64, D(); attrib = [
        "units"     => "m",
        "long_name" => "elevation of wave runup / swash limit = total water level (TWL) " *
                       "(bed elevation at runup position; NaN before first wave step)",
        "_FillValue" => NaN,
    ])
    defz("overtopping_flux", Float64, D(); attrib = [
        "units"     => "m2 s-1",
        "long_name" => "mean wave overtopping discharge per unit width at crest (qotf); " *
                       "0.0 when swash does not reach the crest",
    ])

    if write_runup_stats
        defz("runup_R2p", Float64, D(); attrib = [
            "units"     => "m",
            "long_name" => "2% exceedance wave runup height above still water level (R2%)",
            "_FillValue" => NaN,
        ])
        defz("runup_R1p", Float64, D(); attrib = [
            "units"     => "m",
            "long_name" => "1% exceedance wave runup height above still water level (R1%)",
            "_FillValue" => NaN,
        ])
        defz("runup_R13", Float64, D(); attrib = [
            "units"     => "m",
            "long_name" => "significant wave runup height above still water level (R1/3)",
            "_FillValue" => NaN,
        ])
        defz("twl_R2p", Float64, D(); attrib = [
            "units"     => "m",
            "long_name" => "total water level at 2% exceedance = SWL + R2% (elevation above datum)",
            "_FillValue" => NaN,
        ])
        defz("twl_R1p", Float64, D(); attrib = [
            "units"     => "m",
            "long_name" => "total water level at 1% exceedance = SWL + R1% (elevation above datum)",
            "_FillValue" => NaN,
        ])
        defz("twl_R13", Float64, D(); attrib = [
            "units"     => "m",
            "long_name" => "total water level at significant runup = SWL + R1/3 (elevation above datum)",
            "_FillValue" => NaN,
        ])
        defz("runup_kappa", Float64, D(); attrib = [
            "units"     => "1",
            "long_name" => "shape parameter of the runup exceedance distribution " *
                           "(1000 when the crest is below the mean runup elevation)",
            "_FillValue" => NaN,
        ])
        defz("overtopping_probability", Float64, D(); attrib = [
            "units"     => "1",
            "long_name" => "crest overtopping probability factor (POTF); " *
                           "0 when the swash does not reach the crest",
            "_FillValue" => NaN,
        ])
    end

    if write_transport
        defz("qbx", Float64, D("x", "fraction"); attrib =
            _attrs("m2 s-1", "per-fraction cross-shore bedload transport rate"))
        defz("qsx", Float64, D("x", "fraction"); attrib =
            _attrs("m2 s-1", "per-fraction cross-shore suspended transport rate"))
    end

    has_mf = nf > 1
    if has_mf && write_composition
        defz("bed_mass", Float64, D("x", "layer", "fraction");
               attrib = _attrs("kg m-2",
                               "bed mass per layer per fraction " *
                               "(layer 1 = active surface, higher indices = deeper)"))
        defz("d50_surface", Float64, D("x"); attrib =
            _attrs("m", "surface-layer (active) mass-weighted mean grain diameter"))
        defz("d50_bulk", Float64, D("x"); attrib =
            _attrs("m", "mass-weighted mean grain diameter over all layers"))
    end

    has_therm = thermal_config(config.user) !== nothing
    if has_therm
        nz_therm = thermal_config(config.user).nz
        dz_therm = thermal_config(config.user).dz

        defz("ALT", Float64, D("x"); attrib =
            _attrs("m", "active layer thickness (depth to permafrost)"))
        defz("zb_hard", Float64, D("x"); attrib =
            _attrs("m", "hardbottom / permafrost table elevation"))
        defz("T_surface", Float64, D("x"); attrib =
            _attrs("degC", "surface temperature (top thermal cell)"))

        if write_T_profile
            defDim(ds, "thermal_depth", nz_therm)
            tdv = defVar(ds, "thermal_depth", Float64, ("thermal_depth",); attrib = [
                "units"     => "m",
                "long_name" => "depth below local bed surface (positive downward)",
                "positive"  => "down",
            ])
            tdv[:] = collect(Float64, range(dz_therm / 2, step=dz_therm, length=nz_therm))

            defz("T_profile", Float64, D("x", "thermal_depth"); attrib =
                _attrs("degC", "subsurface temperature profile (cell-centered, " *
                       "depth below local bed surface)"))
        end

        ds.attrib["thermal_nz"]     = nz_therm
        ds.attrib["thermal_dz_m"]   = dz_therm
        ds.attrib["thermal_depth_m"] = nz_therm * dz_therm
    end

    has_prov = provenance !== nothing && prov_state !== nothing
    if has_prov
        ns = provenance.n_sources
        defDim(ds, "source", ns)
        srcv = defVar(ds, "source", String, ("source",); attrib = [
            "long_name" => "sediment source region label",
        ])
        for s in 1:ns
            srcv[s] = provenance.source_labels[s]
        end
        defz("bed_mass_source", Float64,
               D("x", "fraction", "source");
               attrib = _attrs("kg m-2",
                               "surface-layer bed mass by source region " *
                               "(layer 1 only; sum over source = bed_mass[:,1,:,it])"))
        ds.attrib["provenance_n_sources"]    = ns
        ds.attrib["provenance_source_labels"] = join(provenance.source_labels, ",")
    end

    return NetcdfWriter(ds, 0, -Inf, Float64(output_interval_s),
                        has_mf, has_therm,
                        write_composition, write_T_profile, write_transport,
                        write_runup_stats, has_prov, nl, config.user.hydro.transmission,
                        LineOutput(nn, nf))
end

"""
    maybe_write_step!(writer, state, t)

Write a slice if at least `writer.output_interval_s` has passed since the last one.
"""
function maybe_write_step!(w::NetcdfWriter, state::CshoreState, t::Float64;
                           prov_state::Union{ProvenanceState,Nothing}=nothing)
    if t - w.last_write_time >= w.output_interval_s - 1e-9
        write_step!(w, state, t; prov_state=prov_state)
    end
    return nothing
end

"""
    write_step!(writer, state, t)

Append one time slice at simulation time `t` (s).
"""
function write_step!(w::NetcdfWriter, state::CshoreState, t::Float64;
                     prov_state::Union{ProvenanceState,Nothing}=nothing)
    w.it += 1
    it = w.it
    nn = Int(w.ds.dim["x"])

    w.ds["time"][it] = t
    for l in 1:w.nl
        o = w.nl == 1 ? _line_output!(w.buf, state, 1, w.transmission) : state.line_out[l]
        jm = min(state.jmax[l], nn)
        _put!(w, "zb", l, it, _pad(view(state.zb, :, l), jm, nn))
        for (c, name) in enumerate(_LINE_NODE_VARS)
            _put!(w, name, l, it, view(o.v, :, c))
        end
        _put!(w, "gw_eta", l, it, _pad(view(state.gw_eta, :, l), jm, nn))
        _put!(w, "theta", l, it, _pad(view(state.theta, :, l), jm, nn))
        _put!(w, "runup_x", l, it, o.s[1])
        _put!(w, "runup_z", l, it, o.s[2])
        _put!(w, "overtopping_flux", l, it, o.s[3])

        if w.write_runup_stats
            swl_r = o.s[9]
            _put!(w, "runup_R2p", l, it, max(o.s[4] - swl_r, 0.0))
            _put!(w, "runup_R1p", l, it, max(o.s[5] - swl_r, 0.0))
            _put!(w, "runup_R13", l, it, max(o.s[6] - swl_r, 0.0))
            _put!(w, "twl_R2p", l, it, o.s[4])
            _put!(w, "twl_R1p", l, it, o.s[5])
            _put!(w, "twl_R13", l, it, o.s[6])
            _put!(w, "runup_kappa", l, it, o.s[7])
            _put!(w, "overtopping_probability", l, it, o.s[8])
        end

        if w.write_transport
            _put!(w, "qbx", l, it, o.qbx)
            _put!(w, "qsx", l, it, o.qsx)
        end

        if w.has_multifraction && w.write_composition
            bm = w.nl == 1 ? state.bed_mass : state.line_bed_mass[l]
            nf = size(bm, 3)
            nlayers = size(bm, 2)
            _put!(w, "bed_mass", l, it, _pad(bm, jm, nn))

            grain_sizes = w.ds["fraction"][:]
            d50_surf = fill(NaN, nn)
            d50_bulk = fill(NaN, nn)
            @inbounds for j in 1:jm
                ts = 0.0; ws = 0.0
                tb = 0.0; wb = 0.0
                for k in 1:nf
                    m_surf = max(0.0, bm[j, 1, k])
                    ts += m_surf
                    ws += m_surf * grain_sizes[k]
                    for ilay in 1:nlayers
                        m_l = max(0.0, bm[j, ilay, k])
                        tb += m_l
                        wb += m_l * grain_sizes[k]
                    end
                end
                d50_surf[j] = ts > 0 ? ws / ts : grain_sizes[1]
                d50_bulk[j] = tb > 0 ? wb / tb : grain_sizes[1]
            end
            _put!(w, "d50_surface", l, it, d50_surf)
            _put!(w, "d50_bulk", l, it, d50_bulk)
        end
        w.has_thermal && state.thermal !== nothing &&
            _put!(w, "zb_hard", l, it, _pad(view(state.zb_hard, :, l), jm, nn))
    end

    if w.has_thermal && state.thermal !== nothing
        thstate = state.thermal
        w.ds["ALT"][:, it]     = view(thstate.ALT, 1:nn)
        T_surf = Vector{Float64}(undef, nn)
        @inbounds for j in 1:nn
            T_surf[j] = thstate.T[1, j]
        end
        w.ds["T_surface"][:, it] = T_surf
        if w.write_T_profile
            nz = size(thstate.T, 1)
            w.ds["T_profile"][:, :, it] = permutedims(view(thstate.T, 1:nz, 1:nn), (2, 1))
        end
    end

    if w.has_provenance && prov_state !== nothing
        w.ds["bed_mass_source"][:, :, :, it] =
            view(prov_state.bed_mass_src, 1:nn, :, :)
    end

    w.last_write_time = t
    NCDatasets.sync(w.ds)
    return nothing
end

function _put!(w::NetcdfWriter, name::String, l::Int, it::Int, data)
    v = w.ds[name]
    if w.nl > 1
        v[ntuple(_ -> Colon(), ndims(v) - 2)..., l, it] = data
    else
        v[ntuple(_ -> Colon(), ndims(v) - 1)..., it] = data
    end
    return nothing
end

function _pad(a::AbstractArray, jm::Int, nn::Int)
    rest = ntuple(_ -> Colon(), ndims(a) - 1)
    jm >= nn && return view(a, 1:nn, rest...)
    out = fill(NaN, nn, size(a)[2:end]...)
    out[1:jm, rest...] = view(a, 1:jm, rest...)
    return out
end

"""
    close_netcdf!(writer)

Close the underlying NCDataset. Safe to call more than once.
"""
function close_netcdf!(w::NetcdfWriter)
    close(w.ds)
    return nothing
end

function _provenance_attribs!(ds, config)
    try
        root = pkgdir(@__MODULE__)
        g(args...) = strip(read(pipeline(`git -C $root $args`; stderr = devnull), String))
        sha   = g("rev-parse", "--short", "HEAD")
        br    = g("rev-parse", "--abbrev-ref", "HEAD")
        dirty = !isempty(g("status", "--porcelain"))
        ds.attrib["model_git_sha"]    = sha * (dirty ? "-dirty" : "")
        ds.attrib["model_git_branch"] = br
    catch
    end
    io = IOBuffer()
    try
        _dump_cfg!(io, config, "")
        ds.attrib["model_config"] = String(take!(io))
    catch
    end
    return nothing
end

function _dump_cfg!(io::IOBuffer, obj, prefix::String)
    for f in fieldnames(typeof(obj))
        v = getfield(obj, f)
        name = isempty(prefix) ? String(f) : string(prefix, ".", f)
        if v === nothing
            println(io, name, " = nothing")
        elseif v isa Union{Number,Bool,Symbol,AbstractString}
            println(io, name, " = ", v)
        elseif v isa AbstractVector && eltype(v) <: Number && length(v) <= 12
            println(io, name, " = ", v)
        elseif v isa AbstractArray
            println(io, name, " = <", eltype(v), " ", join(size(v), "x"), ">")
        elseif isstructtype(typeof(v)) && !(v isa Function)
            _dump_cfg!(io, v, name)
        end
    end
    return nothing
end
