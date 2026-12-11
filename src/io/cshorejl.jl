# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

using TOML

"""
    read_cshorejl(path::AbstractString; mode = nothing) -> CshoreConfig

Parse a `.cshore` TOML file and return a validated `CshoreConfig`. The root key `mode` selects the model:
`"cshore_f"` (default: the run reproduces cshore.f; a section or key cshore.f does not have is an
`ArgumentError`) or `"extended"`. The keyword `mode` (`:cshore_f` / `:extended`) overrides the file's key.
As in cshore.f, a non-zero wave angle runs oblique waves without `[options] iangle = 1`; `iangle = 0` with a
non-zero angle is an `ArgumentError`. An unknown section or key (a misspelling, or a top-level key such as
`mode` written below a `[section]` header) is an `ArgumentError` naming it and the valid keys. `porosity`
given in only one of `[sediment]` and `[multifraction]` sets both.
"""
function read_cshorejl(path::AbstractString; mode::Union{Nothing,Symbol} = nothing)
    isfile(path) || throw(ArgumentError("read_cshorejl: file not found: $path"))
    d = TOML.parsefile(path)
    base = dirname(abspath(path))
    if mode === nothing
        mk = get(d, "mode", "cshore_f")
        (mk isa AbstractString && mk in ("cshore_f", "extended")) || throw(ArgumentError(
            "read_cshorejl($path): mode must be \"cshore_f\" (default: the run reproduces cshore.f) or " *
            "\"extended\" (the Julia extensions); got $(repr(mk))"))
        mode = Symbol(mk)
    end
    _check_mode(mode)

    _retired_cshore_keys(d, path)

    _check_cshore_sections(d, path)

    opt_d = get(d, "options", Dict{String,Any}())
    _check_option_flags(opt_d)
    flag(k, def = 0) = Int(get(opt_d, k, def))
    flag("iline", 1) == 1 || throw(ArgumentError("read_cshorejl: iline > 1 is not supported in a .cshore file (use a FORTRAN infile)"))
    flag("iweibull") == 0 || throw(ArgumentError("read_cshorejl: iweibull is not implemented (cshore.f never implemented it either)"))
    morph = flag("iprofl", 1) != 0
    bc_d0 = get(d, "boundary", Dict())
    switchboard = (("itide", "tidal", haskey(d, "tidal")), ("icurrent", "current", haskey(d, "current")),
                   ("iperm", "porous", haskey(d, "porous")), ("iveg", "vegetation", haskey(d, "vegetation")),
                   ("iaeolian", "aeolian", haskey(d, "aeolian")), ("ithermal", "thermal", haskey(d, "thermal")),
                   ("igroundwater", "groundwater", haskey(d, "groundwater")),
                   ("iasym", "wave_nonlinearity", haskey(d, "wave_nonlinearity")),
                   ("iface_reflect", "face_reflect", haskey(d, "face_reflect")),
                   ("icreep", "slopes.creep", haskey(get(d, "slopes", Dict()), "creep")),
                   ("iwindshear", "windshear", haskey(d, "windshear")),
                   ("iwind", "boundary", haskey(bc_d0, "wind_file") || haskey(bc_d0, "w10")))
    on = Dict{String,Bool}()
    for (fl, sec, present) in switchboard
        stated = haskey(opt_d, fl)
        v = stated ? flag(fl) : 0
        what = fl == "iwind" ? "wind in [boundary] (wind_file, or inline w10)" : "[$sec] section"
        v != 0 && !present && throw(ArgumentError(
            "read_cshorejl: [options] $fl = $v but the file has no $what: the flag switches the process on, the section says how"))
        present && !stated && throw(ArgumentError(
            "read_cshorejl: the file has $what but [options] does not state $fl: " *
            "set $fl = 1 to run it or $fl = 0 to leave it switched off (migrate_cshore_config adds the flags)"))
        on[fl] = v != 0
    end
    on["iaeolian"] && !on["iwind"] && throw(ArgumentError(
        "read_cshorejl: [options] iaeolian = 1 needs iwind = 1: the [boundary] wind drives the sand. " *
        "iwind = 1 also applies the wind stress to the surf zone; to blow sand without that stress " *
        "give windcd = 0 (inline, one value per window, or a windcd column of the wind_file)"))
    on["iwindshear"] && !on["iaeolian"] && throw(ArgumentError(
        "read_cshorejl: [options] iwindshear = 1 needs iaeolian = 1: the topographic wind shear only " *
        "modifies the aeolian transport"))

    grid_d = get(d, "grid", Dict())
    dx = Float64(_req(grid_d, "dx", "grid.dx"))
    dx_fine           = Float64(get(grid_d, "dx_fine", NaN))
    refine_x0         = Float64(get(grid_d, "refine_x0", NaN))
    refine_x1         = Float64(get(grid_d, "refine_x1", NaN))
    refine_z0         = Float64(get(grid_d, "refine_z0", NaN))
    refine_z1         = Float64(get(grid_d, "refine_z1", NaN))
    transition_length = Float64(get(grid_d, "transition_length", 50.0))
    refine_margin_landward = Float64(get(grid_d, "refine_margin_landward", 0.0))

    haskey(d, "physics") && throw(ArgumentError(
        "read_cshorejl: the `physics` profile key was removed -- set [bathymetry].friction " *
        "and [sediment] explicitly (recipes: examples/julia/setups.jl); use allow_unbounded = true " *
        "for a run with no erosion bound"))
    allow_unbounded_arg = Bool(get(d, "allow_unbounded", false))

    bathy_d = get(d, "bathymetry", Dict())
    x_bathy, z_bathy, friction_vec = _load_bathymetry(bathy_d, base)
    friction_scalar = get(bathy_d, "friction", nothing)
    friction_model  = Symbol(get(bathy_d, "friction_model", "constant"))
    ks_factor       = Float64(get(bathy_d, "ks_factor", 2.5))
    fw_max          = Float64(get(bathy_d, "fw_max", 0.3))
    friction_scalar !== nothing && friction_vec !== nothing && throw(ArgumentError(
        "read_cshorejl: [bathymetry] gives the friction twice, as friction = $(friction_scalar) and as a per-point " *
        "column ($(haskey(bathy_d, "file") ? "the friction column of $(bathy_d["file"])" : "friction_vector")): keep one"))
    friction_arg = friction_vec !== nothing ? friction_vec :
                   friction_scalar !== nothing ? Float64(friction_scalar) : nothing

    hb_file  = get(bathy_d, "hardbottom_file", nothing)
    hb_level = get(bathy_d, "hardbottom_z", nothing)
    hardbottom_z = hb_file !== nothing ? _load_1col(joinpath(base, hb_file), "hardbottom_z") : nothing
    if hb_level !== nothing
        hardbottom_z = hardbottom_z === nothing ? Float64(hb_level) :
                       max.(hardbottom_z, [min(Float64(hb_level), zi) for zi in z_bathy])
    end

    sed_d  = get(d, "sediment", Dict())
    mf_d   = get(d, "multifraction", Dict())
    !haskey(sed_d, "porosity") && haskey(mf_d, "porosity") && (sed_d = merge(sed_d, Dict("porosity" => mf_d["porosity"])))
    sediment = haskey(d, "sediment") ? _build_sediment_config(sed_d, flag("isedav") == -1 ? 0.0 : 1.0) : nothing
    morph && sediment === nothing && throw(ArgumentError(
        "read_cshorejl: a morphodynamic run needs a [sediment] section (d50 at least; recipes in examples/julia/setups.jl). " *
        "For a fixed bed set [options] iprofl = 0."))

    multifraction, fractions_spatial = _build_multifraction(mf_d, base, length(x_bathy))
    !haskey(mf_d, "porosity") && haskey(sed_d, "porosity") &&
        (multifraction = _rebuild(multifraction; porosity = Float64(sed_d["porosity"])))

    bc_d   = get(d, "boundary", Dict())
    timebc, hrmsbc, tpbc, swlbc, wangbc, w10, wangle, windcd, wsetbc, wind_time =
        _load_boundary(bc_d, base)
    on["iwind"] || (w10 = Float64[]; wangle = Float64[]; windcd = Float64[])
    oblique = any(!iszero, wangbc)
    oblique && haskey(opt_d, "iangle") && flag("iangle") == 0 && throw(ArgumentError(
        "read_cshorejl: [options] iangle = 0 but the [boundary] wave angle is not zero (up to " *
        "$(maximum(abs, wangbc)) deg): as in cshore.f, a non-zero angle runs oblique waves. Delete iangle " *
        "(or set iangle = 1), or give zero angles for normal incidence"))
    t_end = haskey(bc_d, "t_end") ? Float64(bc_d["t_end"]) : nothing

    veg_d  = get(d, "vegetation", nothing)
    vegetation = on["iveg"] ? _load_vegetation(veg_d, base, x_bathy) : nothing

    por_d  = get(d, "porous", nothing)
    porous = on["iperm"] ? _load_porous(por_d, base, x_bathy) : nothing

    therm_d = get(d, "thermal", nothing)
    thermal, thermal_bc = nothing, nothing
    if on["ithermal"]
        thermal    = _build_thermal_config(therm_d, length(x_bathy))
        thermal_bc = _load_thermal_bc(therm_d, base, timebc)
    end

    aeol_d  = get(d, "aeolian", nothing)
    aeolian = nothing
    if on["iaeolian"]
        aeolian = _build_aeolian_config(aeol_d)
    end

    for (where, key) in (("root", "diffusion"), ("root", "avalanche_per_window"),
                         ("[sediment]", "tanphi_dry"), ("[slopes]", "instant_cadence"),
                         ("[slopes.creep]", "thermal_control"), ("[slopes.creep]", "thaw_threshold"))
        tbl = where == "root" ? d : where == "[sediment]" ? get(d, "sediment", Dict()) :
              where == "[slopes]" ? get(d, "slopes", Dict()) : get(get(d, "slopes", Dict()), "creep", Dict())
        haskey(tbl, key) && throw(ArgumentError(
            "read_cshorejl: $where `$key` was removed -- use [slopes] tanphi_dry / min_thaw and [slopes.creep]"))
    end
    slopes_d = get(d, "slopes", nothing)
    creep = on["icreep"] ? _build_diffusion_config(slopes_d["creep"]) : nothing
    slopes = SlopeRelaxationConfig(; _overlay_struct_kwargs(SlopeRelaxationConfig, something(slopes_d, Dict());
                                                            reserved = ["creep"])...,
                                   creep = creep)

    tide_d  = get(d, "tidal", nothing)
    tidal   = on["itide"] ? _load_tidal_input(tide_d, base) : nothing

    curr_d  = get(d, "current", nothing)
    current = on["icurrent"] ? _load_current_input(curr_d, base) : nothing

    ot_d  = get(d, "overtopping", Dict())
    rcrest = get(ot_d, "rcrest", NaN)
    rwh    = Float64(get(ot_d, "rwh", 0.02))

    fr_d = get(d, "face_reflect", nothing)
    face_reflect = on["iface_reflect"] ?
        FaceReflectConfig(; _overlay_struct_kwargs(FaceReflectConfig, fr_d;
                              reserved=["active", "enabled"])...) : nothing

    wnl_d = get(d, "wave_nonlinearity", nothing)
    wnl_on = on["iasym"]
    wnl_on && get(wnl_d, "coupling", "parametric") != "parametric" && throw(ArgumentError(
        "read_cshorejl: [wave_nonlinearity] coupling = \"$(wnl_d["coupling"])\" was removed: the wave shape " *
        "acts on the bedload through the skewness / asymmetry coefficients only (delete the key)"))
    wave_nonlin = wnl_on ?
        WaveNonlinearityConfig(; _overlay_struct_kwargs(WaveNonlinearityConfig, wnl_d;
                                  reserved=["active", "enabled", "coupling"])..., enabled = true) : nothing

    iszero(Float64(get(get(d, "swash", Dict()), "taper_h", 0.0))) || throw(ArgumentError(
        "read_cshorejl: [swash] taper_h was removed (delete the key)"))

    brk_d = get(d, "breaking", Dict{String,Any}())
    _brk(k, def) = get(brk_d, k, def)
    gamma_val       = Float64(_brk("gamma", 0.78))
    gamma_method    = Symbol(_brk("method", "constant"))
    gamma_a         = Float64(_brk("a", 0.76))
    gamma_b         = Float64(_brk("b", 0.29))
    gamma_min       = Float64(_brk("min", 0.35))
    gamma_max       = Float64(_brk("max", 0.90))
    gamma_sr_slope  = Float64(get(brk_d, "sr_slope", 3.9))
    lim_d           = get(d, "limiters", Dict())
    max_dzb         = Float64(get(lim_d, "dzb", 0.1))
    min_substep     = Float64(get(lim_d, "min_substep_s", 0.0))
    max_substep     = Float64(get(lim_d, "max_substep_s", Inf))
    sorting_cfl     = Float64(get(lim_d, "sorting_cfl", 4.0))
    sorting_cfl >= 0.0 || error("limiters.sorting_cfl must be >= 0, got $(sorting_cfl)")
    dzb_dt_ctrl     = if haskey(lim_d, "dzb_mode")
        m = lim_d["dzb_mode"]
        m in ("dt", "clip") || error("limiters.dzb_mode must be \"dt\" or \"clip\", got \"$(m)\"")
        m == "dt"
    else
        true
    end
    _raw(k) = get(lim_d, k, get(d, k, nothing))
    seaward_sediment = _raw("seaward_sediment") === nothing ? nothing : Symbol(String(_raw("seaward_sediment")))
    seaward_sediment in (nothing, :closed, :open, :outflow) ||
        throw(ArgumentError("seaward_sediment must be \"closed\", \"open\" or \"outflow\", got \"$(seaward_sediment)\""))
    landward_sediment = Symbol(get(lim_d, "landward_sediment", get(d, "landward_sediment", "closed")))
    landward_sediment in (:closed, :open) ||
        throw(ArgumentError("landward_sediment must be \"closed\" or \"open\", got \"$(landward_sediment)\""))
    breaker_delay   = Float64(_brk("delay", 0.0))

    mf_final = if !isempty(fractions_spatial)
        MultifractionConfig(;
            (f => getfield(multifraction, f) for f in fieldnames(MultifractionConfig)
             if f != :initial_fractions_spatial)...,
            initial_fractions_spatial=fractions_spatial,
        )
    else
        multifraction
    end

    friction_arg === nothing && throw(ArgumentError(
        "read_cshorejl: [bathymetry] friction is required (a scalar, or a per-point column of the bathymetry file); " *
        "recipes in examples/julia/setups.jl"))
    th = thermal; mf = mf_final; nt = length(timebc)
    ivw = get(opt_d, "ivwall", 0)
    wall = ivw isa AbstractVector ? (!isempty(ivw) && Int(ivw[1]) == 1) : Int(ivw) == 1
    initial = InitialConditions(x = x_bathy, z = z_bathy, dx = dx, dx_fine = dx_fine,
        refine = (dx_fine != 0 && isfinite(refine_x0) && isfinite(refine_x1)) ? :manual :
                 (dx_fine != 0 && isfinite(refine_z0)) ? :elevation : :auto,
        refine_x0 = refine_x0, refine_x1 = refine_x1, refine_z0 = refine_z0, refine_z1 = refine_z1,
        transition_length = transition_length, refine_margin_landward = refine_margin_landward,
        hardbottom_z = hardbottom_z,
        hardbottom_active = flag("isedav") != 0 || hardbottom_z !== nothing || porous !== nothing,
        allow_unbounded = allow_unbounded_arg,
        composition = BedComposition(grain_sizes = mf.grain_sizes, fractions = mf.initial_fractions,
                                     spatial = mf.initial_fractions_spatial, nlayers = mf.nlayers,
                                     layer_thickness = mf.layer_thickness, porosity = mf.porosity),
        T_init = th === nothing ? -5.0 : th.T_init, T_lower = th === nothing ? -5.0 : th.T_lower,
        T_init_profile = th === nothing ? Tuple{Float64,Float64}[] : th.T_init_profile)
    forcing = Forcing(time = timebc, hrms = hrmsbc, tp = tpbc, swl = swlbc,
        wang = wangbc === nothing ? zeros(nt) : wangbc, wset = wsetbc, t_end = t_end,
        tide = tidal, current = current,
        wind = isempty(w10) ? nothing :
               WindForcing(time = wind_time, w10 = collect(w10), wangle = collect(wangle),
                           windcd = isempty(windcd) ? nothing : collect(windcd)),
        thermal = thermal_bc === nothing ? nothing :
                  ThermalForcing(time = collect(thermal_bc.time), T_air = collect(thermal_bc.T_air),
                                 T_water = collect(thermal_bc.T_water),
                                 snow_depth = isempty(thermal_bc.snow_depth) ? nothing : collect(thermal_bc.snow_depth)),
        lab_units = flag("ilab") == 1)
    bed = Bed(friction = friction_arg, sediment = sediment, morphodynamic = morph,
        friction_regime = flag("ifriction_spatial") == 1, friction_model = friction_model,
        ks_factor = ks_factor, fw_max = fw_max, washload_d = Float64(get(sed_d, "washload_d", 0.0)),
        transport = TransportOptions(formula = mf.transport_formula, svr_scale = mf.svr_scale,
            svr_wave_scale = mf.svr_wave_scale, svr_current_scale = mf.svr_current_scale,
            size_dependent_shields = mf.use_size_dependent_shields,
            hiding_exposure = mf.use_hiding_exposure, hiding_method = mf.hiding_method,
            tadapt_multiplier = mf.tadapt_multiplier, facDOD = mf.facDOD),
        slopes = slopes, seaward_sediment = seaward_sediment, landward_sediment = landward_sediment,
        alongshore_gradient = flag("iqydy") == 1, floor_transport_limit = flag("isedav") == -1)
    hydro = Hydrodynamics(breaking = Breaking(gamma = gamma_val, method = gamma_method, a = gamma_a, b = gamma_b,
                                              min = gamma_min, max = gamma_max, sr_slope = gamma_sr_slope, delay = breaker_delay),
        nonlinearity = wave_nonlin, face_reflect = face_reflect,
        roller = flag("iroll") == 1, angle = flag("iangle") == 1 || oblique, wave_current = flag("iwcint") == 1,
        alongshore = flag("iwcint_along") == 1, transmission = flag("iwtran") == 1,
        nl_dispersion = flag("inl_dispersion") == 1, v_transport = flag("iv_transport") == 1,
        dissipation = flag("idiss"), fv = haskey(opt_d, "ifv") ? flag("ifv") : nothing)
    thermal_cat = th === nothing ? nothing :
        Thermal(k_frozen = th.k_frozen, k_thawed = th.k_thawed, C_frozen = th.C_frozen, C_thawed = th.C_thawed,
                L = th.L, moisture = th.moisture, alt_lateral_max = th.alt_lateral_max, z_bottom = th.z_bottom,
                R_insulation = th.R_insulation, Q_thermosyphon = th.Q_thermosyphon)
    cover = (aeolian === nothing || (aeolian.vegetation isa ContourVegetation && isnan(aeolian.vegetation.z_contour))) ?
            nothing : aeolian.vegetation
    vegetation_cat = (vegetation === nothing && cover === nothing) ? nothing :
        Vegetation(drag = vegetation, mode = flag("iveg") == 0 ? 1 : flag("iveg"),
                   dynamics = flag("iveg_dynamics") == 1, cover = cover,
                   root_binding = veg_d isa Dict && Bool(get(veg_d, "root_binding", false)))
    aeolian_cat = aeolian === nothing ? nothing :
        Aeolian(kernel = aeolian, wave_coupling = flag("iwave_aeolian_coupling") == 1,
                threshold_extras = flag("iwind_threshold_extras") == 1)
    gw_model = on["igroundwater"] ? _build_groundwater_config(d["groundwater"]) : nothing
    groundwater_cat = (gw_model === nothing && flag("infilt") == 0 && flag("ipond") == 0) ? nothing :
        Groundwater(model = gw_model, infiltration = flag("infilt") == 1, ponding = flag("ipond") == 1)
    structures_cat = (porous === nothing && isnan(rcrest) && rwh == 0.02 && !wall) ? nothing :
        Structures(porous = porous, wall = wall, crest_height = Float64(rcrest), runup_wire_height = rwh)
    numerics = Numerics(max_dzb_per_step = max_dzb, dzb_dt_control = dzb_dt_ctrl,
        min_substep_s = min_substep, max_substep_s = max_substep, sorting_cfl = sorting_cfl,
        n_composition_smooth = mf.n_composition_smooth, n_face_flux_smooth = mf.n_face_flux_smooth,
        face_flux_smoothing_length = mf.face_flux_smoothing_length,
        composition_smoothing_length = mf.composition_smoothing_length,
        thermal_nz = th === nothing ? 30 : th.nz, thermal_dz = th === nothing ? 0.1 : th.dz)
    solver = Solver(smoothing = flag("ismooth", 1) == 1, thermal_cfl = th === nothing ? 0.4 : th.cfl_safety,
                    swash_zone = flag("iover", 1) == 1)
    u = UserConfig(; initial, forcing, bed, hydro, thermal = thermal_cat, vegetation = vegetation_cat,
                     aeolian = aeolian_cat, groundwater = groundwater_cat, structures = structures_cat, numerics, solver)
    hyd_d = get(d, "hydrodynamics", nothing); trn_d = get(d, "transport", nothing)
    num_d = get(d, "numerics", nothing);      sol_d = get(d, "solver", nothing)
    hyd_d === nothing || (u = _rebuild(u; hydro = _rebuild(u.hydro; _overlay_struct_kwargs(Hydrodynamics, hyd_d)...)))
    trn_d === nothing || get(trn_d, "gravel_model", "kobayashi") == "kobayashi" || throw(ArgumentError(
        "read_cshorejl: [transport] gravel_model = \"$(trn_d["gravel_model"])\" was removed: gravel classes " *
        "(d >= 2 mm under transport_formula = \"size_adaptive\") move by cshore.f's SEDTRA with its " *
        "stone/gravel branch (Kobayashi), the former default (delete the key)"))
    trn_d === nothing || (u = _rebuild(u; bed = _rebuild(u.bed; transport = _rebuild(u.bed.transport;
        _overlay_struct_kwargs(TransportOptions, trn_d; reserved = ["gravel_model"])...))))
    num_d === nothing || (u = _rebuild(u; numerics = _rebuild(u.numerics; _overlay_struct_kwargs(Numerics, num_d)...)))
    sol_d === nothing || (u = _rebuild(u; solver = _rebuild(u.solver; _overlay_struct_kwargs(Solver, sol_d)...)))
    on["iwindshear"] && (u = _rebuild(u; aeolian = _rebuild(u.aeolian;
        windshear = WindShearConfig(; _overlay_struct_kwargs(WindShearConfig, d["windshear"])...))))
    mode === :extended && return _build_mode(u, :extended)
    raw_bottom = flag("ismooth", 1) == 0
    uc = raw_bottom ? _rebuild(u; solver = _rebuild(u.solver; smoothing = true)) : u
    post = raw_bottom ? (v -> _rebuild(v; initial = _rebuild(v.initial; smooth_bottom = false))) : identity
    extra, covered = _noncshoref_file_keys(d)
    return _build_mode(uc, :cshore_f; post, extra, covered, file = true, who = "read_cshorejl($path)")
end

const _CSHORE_F_FILE_VALUES = (
    ("slopes", "tanphi_dry", 0.0, "SlopeRelaxationConfig.tanphi_dry"),
    ("slopes", "underwater", false, "SlopeRelaxationConfig.underwater"),
    ("slopes", "wet_face_repose", false, "SlopeRelaxationConfig.wet_face_repose"),
    ("limiters", "dzb", Inf, "Numerics.max_dzb_per_step"), ("limiters", "dzb_mode", "clip", "Numerics.dzb_dt_control"),
    ("numerics", "max_dzb_per_step", Inf, "Numerics.max_dzb_per_step"),
    ("numerics", "dzb_dt_control", false, "Numerics.dzb_dt_control"),
    ("multifraction", "use_size_dependent_shields", false, "TransportOptions.size_dependent_shields"),
    ("transport", "size_dependent_shields", false, "TransportOptions.size_dependent_shields"),
    ("solver", "exner", "fortran_change", "Solver.exner"),
    ("solver", "smoothing_operator", "fortran_boxcar", "Solver.smoothing_operator"),
    ("solver", "implicit_slope", false, "Solver.implicit_slope"),
    ("solver", "fortran_numerics", true, "Solver.fortran_numerics"))

function _noncshoref_file_keys(d::Dict)
    bad = String[]; fields = String[]
    for (sec, key, f, field) in _CSHORE_F_FILE_VALUES
        t = get(d, sec, nothing)
        (t isa AbstractDict && haskey(t, key)) || continue
        v = t[key]
        same = (v isa Real && f isa Real && !(v isa Bool) && !(f isa Bool)) ? Float64(v) == Float64(f) : isequal(v, f)
        same && continue
        push!(bad, "[$sec] $key = $(repr(v)) (cshore.f: $(repr(f)))"); push!(fields, field)
    end
    return bad, fields
end

_toml_number(v) = v isa Real && !(v isa Bool)

"""
    _try_coerce(T, v) -> value of type T, or `nothing`

A TOML value as a struct field of type `T`: numbers as `Float64` / `Int` (whole), `true` / `false` (or 1 / 0,
"true" / "false") as `Bool`, text as `Symbol`, a list of numbers as `Vector{Float64}`, a list of two-number lists
as `Vector{Tuple{Float64,Float64}}`; a `Union` takes the first member that fits. `nothing` when none does.
"""
function _try_coerce(T::Type, v)
    if T isa Union
        for S in Base.uniontypes(T)
            r = _try_coerce(S, v)
            r === nothing || return r
        end
        return nothing
    end
    T === Float64 && return _toml_number(v) ? Float64(v) : nothing
    T === Int && return (_toml_number(v) && isfinite(v) && isinteger(v)) ? Int(v) : nothing
    if T === Bool
        v isa Bool && return v
        _toml_number(v) && v in (0, 1) && return v == 1
        v isa AbstractString && v in ("true", "false", "1", "0") && return v in ("true", "1")
        return nothing
    end
    T === Symbol && return v isa AbstractString ? Symbol(v) : nothing
    T === Vector{Float64} && return (v isa AbstractVector && all(_toml_number, v)) ? Float64.(v) : nothing
    if T === Vector{Tuple{Float64,Float64}}
        ok = v isa AbstractVector && all(p -> p isa AbstractVector && length(p) == 2 && all(_toml_number, p), v)
        return ok ? [(Float64(p[1]), Float64(p[2])) for p in v] : nothing
    end
    return v isa T ? v : nothing
end

_type_words(T::Type) = T isa Union ? join([_type_words(S) for S in Base.uniontypes(T) if S !== Nothing], " or ") :
    T === Float64 ? "a number" : T === Int ? "a whole number" : T === Bool ? "true or false" :
    T === Symbol ? "a text value" : T === Vector{Float64} ? "a list of numbers" :
    T === Vector{Tuple{Float64,Float64}} ? "a list of two-number lists, e.g. [[0.0, -2.0], [1.0, -5.0]]" : string(T)

function _coerce_field(T::Type, v, key, where)
    r = _try_coerce(T, v)
    r === nothing && throw(ArgumentError("read_cshorejl [$where]: `$key = $(repr(v))` must be $(_type_words(T))"))
    return r
end

"""
    _overlay_struct_kwargs(T, d; reserved=String[]) -> Dict{Symbol,Any}

Kwargs for struct `T` from TOML section `d`, coerced to the field types; `reserved` keys are skipped, an unknown key is an `ArgumentError`.
"""
function _overlay_struct_kwargs(T::Type, d::Dict; reserved::Vector{String}=String[])
    kw = Dict{Symbol,Any}()
    fnames = fieldnames(T)
    for (k, v) in d
        k in reserved && continue
        s = Symbol(k)
        s in fnames || throw(ArgumentError("read_cshorejl [$(nameof(T))]: unknown key `$k`. Valid keys: " *
                                           join(sort!([String(f) for f in fnames]), ", ")))
        kw[s] = _coerce_field(fieldtype(T, s), v, k, nameof(T))
    end
    return kw
end

const _BINARY = (0, 1)
const CSHORE_OPTION_FLAGS = Dict{String,Tuple}(
    "iprofl" => (0, 1), "iline" => (1,), "iweibull" => (0,),
    "iveg" => (0, 1, 2, 3), "isedav" => (-1, 0, 1), "idiss" => (0, 1, 2, 3), "ifv" => (0, 1, 2, 3),
    "ivwall" => _BINARY,
    (k => _BINARY for k in ("itide", "icurrent", "iperm", "iaeolian", "ithermal", "igroundwater", "iasym", "iface_reflect",
                            "icreep", "iwind", "iwindshear", "iover", "iroll", "iangle", "iwcint", "iwcint_along",
                            "iwtran", "inl_dispersion", "iv_transport", "ilab", "ifriction_spatial", "iqydy",
                            "ismooth", "infilt", "ipond", "iwave_aeolian_coupling",
                            "iwind_threshold_extras"))...,
    "iveg_dynamics" => (0,))

function _check_option_flags(opt_d::Dict)
    for (k, v) in opt_d
        allowed = get(CSHORE_OPTION_FLAGS, k, nothing)
        allowed === nothing && throw(ArgumentError(
            "read_cshorejl: unknown flag `$k` in [options]. Flags: " * join(sort!(collect(keys(CSHORE_OPTION_FLAGS))), ", ")))
        vals = (k == "ivwall" && v isa AbstractVector) ? v : (v,)
        for x in vals
            ok = (x isa Bool || (x isa Real && isinteger(x))) && Int(x) in allowed
            ok && continue
            k == "iasym" && x == 2 && throw(ArgumentError(
                "read_cshorejl: [options] iasym = 2 (the Stokes second-order wave shape) was removed: " *
                "set iasym = 1 (Ruessink et al. 2012, closure = \"ruessink\" in [wave_nonlinearity])"))
            k == "iprofl" && x == 2 && throw(ArgumentError(
                "read_cshorejl: [options] iprofl = 2 (dike erosion) needs a DikeErosionInput, which a .cshore file " *
                "cannot give: use a FORTRAN infile or configure(structures = Structures(dike = ...))"))
            k == "iveg_dynamics" && x == 1 && _veg_dynamics_error()
            k == "isedav" && x == 2 && throw(ArgumentError(
                "read_cshorejl: [options] isedav = 2 (wire mesh) needs Structures.wire_mesh, which a .cshore file " *
                "cannot give: use a FORTRAN infile or configure()"))
            throw(ArgumentError("read_cshorejl: [options] $k = $x is not allowed (allowed: $(join(allowed, ", ")))"))
        end
    end
    return nothing
end

const CSHORE_SECTIONS = ("options", "grid", "bathymetry", "sediment", "multifraction", "boundary", "vegetation",
                         "porous", "thermal", "aeolian", "groundwater", "windshear", "slopes", "tidal", "current", "overtopping",
                         "face_reflect", "wave_nonlinearity", "swash", "breaking", "limiters", "hydrodynamics",
                         "transport", "numerics", "solver",
                         "diffusion")
const CSHORE_ROOT_KEYS = ("mode", "allow_unbounded", "seaward_sediment", "landward_sediment",
                          "physics", "avalanche_per_window")

const CSHORE_REMOVED_KEYS = Dict(
    "transport" => ("gravel_face_smoothing", "gravel_fluid_cap", "gravel_friction", "gravel_infiltration",
                    "gravel_junction", "gravel_law", "gravel_slope", "gravel_swash", "pickup_turbulence",
                    "suspended_profile", "suspension", "turb_coef"),
    "wave_nonlinearity" => ("K_as", "alpha_crest", "bailard_additive", "bailard_enabled", "bailard_eps_s",
                            "bailard_gamma_xc", "biphase_relax_length", "diss_grad_cap", "experimental",
                            "intrawave_slope", "phase_lag_L_min", "phase_lag_cap", "phase_lag_enabled", "phase_lag_tau",
                            "phase_lead", "smooth_diss_window", "spatial_weighting", "suspended_skewness",
                            "suspended_skewness_layer", "suspended_skewness_taper", "suspended_slope_diffusion",
                            "ur_reference"))

const _CSHORE_FILE_KEYS = Dict{String,Tuple}(
    "grid" => ("dx", "dx_fine", "refine_x0", "refine_x1", "refine_z0", "refine_z1", "transition_length",
               "refine_margin_landward"),
    "bathymetry" => ("file", "x", "z", "friction", "friction_vector", "friction_model", "ks_factor", "fw_max",
                     "hardbottom_file", "hardbottom_z"),
    "sediment" => ("d50", "sg", "porosity", "shield", "blp", "tanphi", "effb", "efff", "bedlm", "slp", "slpot", "wf",
                   "washload_d", "tanphi_dry"),
    "boundary" => ("bc_file", "timebc", "hrmsbc", "tpbc", "swlbc", "wangbc", "wsetbc", "t_end",
                   "wind_file", "w10", "wangle", "windcd"),
    "vegetation" => ("veg_file", "x_start", "x_end", "vegn", "vegb", "vegd", "vegh", "vegrd", "vegrh", "vegcd", "vegcdm",
                     "uproot", "root_binding"),
    "porous" => ("porous_file", "z_porous", "porosity", "stone_diameter", "cstabn"),
    "tidal" => ("file", "time", "detady", "dswldt"),
    "current" => ("file", "time", "vbc"),
    "overtopping" => ("rcrest", "rwh"),
    "swash" => ("taper_h",),
    "breaking" => ("gamma", "method", "a", "b", "min", "max", "sr_slope", "delay"),
    "limiters" => ("dzb", "dzb_mode", "min_substep_s", "max_substep_s", "sorting_cfl", "seaward_sediment",
                   "landward_sediment"))

_field_keys(T::Type; drop = ()) = Tuple(String(f) for f in fieldnames(T) if !(f in drop))

"""
    _cshore_section_keys(sec) -> Tuple of String

The keys a `.cshore` section (`"slopes.creep"` for the creep table) may hold: the settings it reads and the
removed spellings it answers with their own error.
"""
function _cshore_section_keys(sec::AbstractString)
    haskey(_CSHORE_FILE_KEYS, sec) && return _CSHORE_FILE_KEYS[sec]
    sec == "options" && return Tuple(sort!(collect(keys(CSHORE_OPTION_FLAGS))))
    sec == "multifraction" && return (_field_keys(MultifractionConfig; drop = (:initial_fractions_spatial,))...,
                                      "fractions_file", "d50", "active", "enabled")
    sec == "thermal" && return (_field_keys(ThermalConfig)..., "thermal_bc_file", "T_air", "T_water", "time")
    sec == "aeolian" && return (_field_keys(AeolianConfig; drop = (:vegetation,))..., "z_contour", "decay_length",
                                _AEOLIAN_COVER_KEYS...)
    sec == "groundwater" && return _field_keys(GroundwaterConfig)
    sec == "windshear" && return _field_keys(WindShearConfig)
    sec == "slopes" && return (_field_keys(SlopeRelaxationConfig)..., "instant_cadence")
    sec == "slopes.creep" && return (_field_keys(DiffusionConfig)..., "thermal_control", "thaw_threshold",
                                     "critical_slope", "wet_critical_slope", "active", "enabled")
    sec == "face_reflect" && return _field_keys(FaceReflectConfig)
    sec == "wave_nonlinearity" && return (_field_keys(WaveNonlinearityConfig)..., "coupling")
    sec == "hydrodynamics" && return _field_keys(Hydrodynamics; drop = (:breaking, :nonlinearity, :face_reflect))
    sec == "transport" && return (_field_keys(TransportOptions)..., "gravel_model")
    sec == "numerics" && return _field_keys(Numerics)
    sec == "solver" && return _field_keys(Solver)
    return ()
end

function _check_section_keys(sec::AbstractString, t::AbstractDict, path)
    known = _cshore_section_keys(sec)
    for (k, v) in t
        sec == "slopes" && k == "creep" && v isa AbstractDict && (_check_section_keys("slopes.creep", v, path); continue)
        k in known && continue
        k in CSHORE_ROOT_KEYS && throw(ArgumentError(
            "read_cshorejl($path): `$k = $(repr(v))` is inside [$sec]: in TOML every key after a [section] header " *
            "belongs to that section, so $k is not read there. Write it at the top of the file, before the first [section]."))
        throw(ArgumentError("read_cshorejl($path): unknown key `$k` in [$sec]. " *
            (isempty(known) ? "[$sec] takes no keys." : "Valid keys: " * join(sort!(collect(known)), ", "))))
    end
    return nothing
end

"""
    _check_cshore_sections(d, path)

Every section and key of a `.cshore` file must be one the reader knows: an unknown section, an unknown or
misspelled key, or a top-level key written inside a section is an `ArgumentError` naming it.
"""
function _check_cshore_sections(d::Dict, path)
    for (k, v) in d
        if v isa AbstractDict
            k in CSHORE_SECTIONS || throw(ArgumentError(
                "read_cshorejl($path): unknown section [$k]. Sections: " * join(sort!(collect(CSHORE_SECTIONS)), ", ")))
            bad = [r for r in get(CSHORE_REMOVED_KEYS, k, ()) if haskey(v, r)]
            isempty(bad) || throw(ArgumentError("read_cshorejl($path): [$k] " * join(bad, ", ") *
                (length(bad) == 1 ? " was" : " were") * " removed from the model (delete the key" *
                (length(bad) == 1 ? ")" : "s)")))
            k == "diffusion" || _check_section_keys(k, v, path)
        else
            k in CSHORE_ROOT_KEYS || throw(ArgumentError(
                "read_cshorejl($path): unknown top-level key `$k`. Top-level keys: mode, allow_unbounded, " *
                "seaward_sediment, landward_sediment; every other setting goes in its [section]."))
        end
    end
    return nothing
end


function _load_bathymetry(d::Dict, base::String)
    if haskey(d, "file")
        path = joinpath(base, d["file"])
        return _read_bathy_csv(path)
    elseif haskey(d, "x") && haskey(d, "z")
        x = Float64.(d["x"])
        z = Float64.(d["z"])
        fw = haskey(d, "friction_vector") ? Float64.(d["friction_vector"]) : nothing
        return x, z, fw
    else
        throw(ArgumentError("[bathymetry] requires either 'file' or 'x'+'z' arrays"))
    end
end

const _BATHY_COLUMNS = (:x => ("x",), :z => ("z", "zb", "elevation"), :friction => ("friction", "fw"))

"""
    _read_bathy_csv(path) -> (x, z, friction or nothing)

Bathymetry file columns: with a header, by name (x; z / zb / elevation; friction / fw) in any order, and any
other name is an `ArgumentError`; without a header, x, z [, friction] by position.
"""
function _read_bathy_csv(path::AbstractString)
    isfile(path) || throw(ArgumentError("bathymetry file not found: $path"))
    lines = _csv_lines(path)
    has_header = _has_header(lines[1])
    cols = _parse_csv_columns(has_header ? lines[2:end] : lines, path)
    ncols = length(cols)
    idx = Dict{Symbol,Int}()
    if has_header
        names = _header_names(lines[1])
        accepted = join((join(n, " / ") for (_, n) in _BATHY_COLUMNS), ", ")
        length(names) == ncols || throw(ArgumentError(
            "bathymetry file $path: the header names $(length(names)) columns but the rows have $ncols"))
        for (i, h) in enumerate(names)
            k = findfirst(c -> h in last(c), _BATHY_COLUMNS)
            k === nothing && throw(ArgumentError(
                "bathymetry file $path: column '$h' is not a bathymetry column; accepted names: $accepted " *
                "(a hard-bottom level goes in [bathymetry] hardbottom_z or hardbottom_file)"))
            key = first(_BATHY_COLUMNS[k])
            haskey(idx, key) && throw(ArgumentError("bathymetry file $path: two columns name $key"))
            idx[key] = i
        end
        (haskey(idx, :x) && haskey(idx, :z)) || throw(ArgumentError(
            "bathymetry file $path: the header must name an x and a z column; accepted names: $accepted"))
    else
        2 <= ncols <= 3 || throw(ArgumentError(
            "bathymetry file $path has $ncols columns and no header: give x, z [, friction], or name the columns " *
            "in a header line (x, z, friction)"))
        idx[:x] = 1; idx[:z] = 2
        ncols == 3 && (idx[:friction] = 3)
    end
    return cols[idx[:x]], cols[idx[:z]], haskey(idx, :friction) ? cols[idx[:friction]] : nothing
end

"""`[sediment]` → `SedimentConfig`; `bedlm` defaults to cshore.f's value for the ISEDAV (0 for -1, else 1)."""
function _build_sediment_config(d::Dict, bedlm::Float64)
    _f(k, def) = Float64(get(d, k, def))
    SedimentConfig(;
        d50     = _f("d50",     0.3e-3),
        sg      = _f("sg",      2.65),
        sporo1  = 1.0 - _f("porosity", 0.4),
        shield  = _f("shield",  0.05),
        blp     = _f("blp",     2e-3),
        tanphi  = _f("tanphi",  0.63),
        effb    = _f("effb",    0.005),
        efff    = _f("efff",    0.005),
        bedlm   = _f("bedlm",   bedlm),
        slp     = _f("slp",     0.2),
        slpot   = _f("slpot",   0.1),
        wf      = haskey(d, "wf") ? Float64(d["wf"]) : nothing,
    )
end

function _build_multifraction(d::Dict, base::String, n_bathy::Int)
    isempty(d) && return MultifractionConfig(), zeros(0, 0)

    _f(k, def) = Float64(get(d, k, def))
    _i(k, def) = Int(get(d, k, def))
    _b(k, def) = Bool(get(d, k, def))

    gs_raw = get(d, "grain_sizes", nothing)
    grain_sizes = gs_raw !== nothing ? Float64.(gs_raw) :
                  haskey(d, "d50") ? [_f("d50", 0.3e-3)] : Float64[]
    nf = length(grain_sizes)

    frac_raw = get(d, "initial_fractions", nothing)
    init_fracs = frac_raw !== nothing ? Float64.(frac_raw) :
                 fill(1.0/nf, nf)

    kw = Dict{Symbol,Any}(
        :nlayers => 3, :layer_thickness => 0.1, :porosity => 0.4,
        :transport_formula => :original,
        :use_size_dependent_shields => true, :use_hiding_exposure => false,
        :n_face_flux_smooth => 0,
        :n_composition_smooth => 1)
    merge!(kw, _overlay_struct_kwargs(MultifractionConfig, d;
        reserved=["active", "enabled", "grain_sizes", "initial_fractions",
                  "fractions_file", "d50"]))
    kw[:grain_sizes] = grain_sizes
    kw[:initial_fractions] = init_fracs
    mf = MultifractionConfig(; kw...)

    fracs_spatial = zeros(0, 0)
    fracs_file = get(d, "fractions_file", nothing)
    if fracs_file !== nothing
        fp = joinpath(base, fracs_file)
        isfile(fp) || throw(ArgumentError("multifraction.fractions_file not found: $fp"))
        fracs_spatial = _read_fraction_csv(fp, n_bathy, nf)
    end

    return mf, fracs_spatial
end

function _read_fraction_csv(path::AbstractString, n_bathy::Int, nf::Int)
    lines = _csv_lines(path)
    has_header = _has_header(lines[1])
    data_lines = has_header ? lines[2:end] : lines
    cols = _parse_csv_columns(data_lines, path)
    length(cols) >= nf || throw(ArgumentError(
        "fractions_file $path has $(length(cols)) columns but nf=$nf fractions expected"))
    n = length(cols[1])
    n == n_bathy || throw(DimensionMismatch(
        "fractions_file $path has $n rows but the bathymetry has $n_bathy points: one row per point"))
    mat = zeros(n, nf)
    for k in 1:nf
        mat[:, k] = Float64.(cols[k])
    end
    return mat
end

function _load_boundary(d::Dict, base::String)
    w10 = Float64[]; wangle = Float64[]; windcd = Float64[]
    wsetbc = nothing

    if haskey(d, "bc_file")
        fp = joinpath(base, d["bc_file"])
        isfile(fp) || throw(ArgumentError("boundary.bc_file not found: $fp"))
        timebc, hrmsbc, tpbc, swlbc, wangbc, wsetbc = _read_bc_csv(fp)
    elseif haskey(d, "timebc")
        timebc  = Float64.(d["timebc"])
        hrmsbc  = Float64.(d["hrmsbc"])
        tpbc    = Float64.(d["tpbc"])
        swlbc   = haskey(d, "swlbc") ? Float64.(d["swlbc"]) : zeros(length(timebc))
        wangbc  = haskey(d, "wangbc") ? Float64.(d["wangbc"]) : zeros(length(timebc))
        wsetbc  = haskey(d, "wsetbc") ? Float64.(d["wsetbc"]) : nothing
    else
        throw(ArgumentError("[boundary] requires either 'bc_file' or inline 'timebc'+'hrmsbc'+'tpbc' arrays"))
    end

    wind_time = timebc
    if haskey(d, "wind_file")
        inline = [k for k in ("w10", "wangle", "windcd") if haskey(d, k)]
        isempty(inline) || throw(ArgumentError(
            "[boundary] gives the wind both in wind_file and inline ($(join(inline, ", "))): " *
            "give it in one place (the wind_file columns are time, w10, wangle, windcd)"))
        fp = joinpath(base, d["wind_file"])
        isfile(fp) || throw(ArgumentError("boundary.wind_file not found: $fp"))
        wind_time, w10, wangle, windcd = _read_wind_csv(fp)
    elseif haskey(d, "w10")
        nt = length(timebc)
        w10     = Float64.(d["w10"])
        wangle  = haskey(d, "wangle") ? Float64.(d["wangle"]) : zeros(length(w10))
        windcd  = haskey(d, "windcd") ? Float64.(d["windcd"]) : Float64[]
        for (k, v) in (("w10", w10), ("wangle", wangle), ("windcd", windcd))
            (k == "windcd" && isempty(v)) || length(v) == nt || throw(DimensionMismatch(
                "[boundary] inline $k has $(length(v)) values but there are $nt windows (timebc): " *
                "inline wind is one value per window; wind on its own times goes in a wind_file"))
        end
    else
        for k in ("wangle", "windcd")
            haskey(d, k) && throw(ArgumentError("[boundary] $k is given without w10 or a wind_file"))
        end
    end

    return timebc, hrmsbc, tpbc, swlbc, wangbc, w10, wangle, windcd, wsetbc, wind_time
end

function _read_bc_csv(path::AbstractString)
    lines = _csv_lines(path)
    has_header = _has_header(lines[1])
    header = has_header ? _header_names(lines[1]) : nothing
    data_lines = has_header ? lines[2:end] : lines
    cols = _parse_csv_columns(data_lines, path)
    ncols = length(cols)
    ncols >= 3 || throw(ArgumentError("BC file $path must have at least 3 columns (time, hrms, tp)"))

    col_idx = _col_index(header, ncols, path)
    timebc = Float64.(cols[col_idx[:time]])
    hrmsbc = if haskey(col_idx, :hs)
        @info "read_cshorejl: bc_file $path gives column '$(header[col_idx[:hs]])', the significant wave height: Hrms = Hs/sqrt(2)"
        Float64.(cols[col_idx[:hs]]) ./ sqrt(2.0)
    else
        Float64.(cols[col_idx[:hrms]])
    end
    tpbc   = Float64.(cols[col_idx[:tp]])
    swlbc  = haskey(col_idx, :swl) ?
             Float64.(cols[col_idx[:swl]]) : zeros(length(timebc))
    wangbc = haskey(col_idx, :wangle) ?
             Float64.(cols[col_idx[:wangle]]) : zeros(length(timebc))
    wsetbc = haskey(col_idx, :wset) ? Float64.(cols[col_idx[:wset]]) : nothing
    return timebc, hrmsbc, tpbc, swlbc, wangbc, wsetbc
end

const _BC_COLUMNS = (:time => ("time", "t"), :hrms => ("hrms", "h"), :hs => ("hs", "hm0"),
                     :tp => ("tp", "period", "trep"), :swl => ("swl", "eta", "zs"),
                     :wangle => ("wangle", "wang", "angle", "dir"), :wset => ("wset", "wsetup", "wsetbc"))

"""
    _col_index(header, ncols, path) -> Dict{Symbol,Int}

Columns of a bc_file: by header name (`_BC_COLUMNS`, any order), else time, hrms, tp, swl, wangle, wset by
position. An `hs` / `hm0` column is the significant wave height (the caller converts it).
"""
function _col_index(header, ncols, path)
    d = Dict{Symbol,Int}()
    if header === nothing
        d[:time] = 1; d[:hrms] = 2; d[:tp] = 3
        ncols >= 4 && (d[:swl] = 4)
        ncols >= 5 && (d[:wangle] = 5)
        ncols >= 6 && (d[:wset] = 6)
        return d
    end
    accepted = join((join(n, "/") for (_, n) in _BC_COLUMNS), ", ")
    for (i, h) in enumerate(header)
        k = findfirst(c -> h in last(c), _BC_COLUMNS)
        k === nothing && throw(ArgumentError(
            "bc_file $path: column '$h' is not a boundary column; accepted names: $accepted " *
            "(hs / hm0 is the significant wave height, read as Hrms = Hs/sqrt(2))"))
        key = first(_BC_COLUMNS[k])
        haskey(d, key) && throw(ArgumentError("bc_file $path: two columns name $key"))
        i <= ncols || throw(ArgumentError("bc_file $path: the header names $(length(header)) columns but the rows have $ncols"))
        d[key] = i
    end
    haskey(d, :hrms) && haskey(d, :hs) && throw(ArgumentError(
        "bc_file $path: give the wave height once, as hrms or as hs / hm0"))
    (haskey(d, :time) && haskey(d, :tp) && (haskey(d, :hrms) || haskey(d, :hs))) || throw(ArgumentError(
        "bc_file $path: the header must name a time, a wave height (hrms, or hs / hm0) and a tp column; accepted names: $accepted"))
    return d
end

"""
    _read_wind_csv(path) -> (time, w10, wangle, windcd)

Wind file columns: time (s), w10 (m/s), wangle (deg) [, windcd], found by header name in any order, else in
that order. A missing windcd leaves the drag to the driver (Large & Pond 1981).
"""
function _read_wind_csv(path::AbstractString)
    lines = _csv_lines(path)
    has_header = _has_header(lines[1])
    data_lines = has_header ? lines[2:end] : lines
    cols = _parse_csv_columns(data_lines, path)
    ncols = length(cols)
    ncols >= 2 || throw(ArgumentError("wind file $path must have at least 2 columns (time, w10)"))
    idx = Dict{Symbol,Int}()
    if has_header
        for (i, h) in enumerate(_header_names(lines[1]))
            key = h in ("time", "t") ? :time :
                  h in ("w10", "u10", "wind", "speed", "wind_speed") ? :w10 :
                  h in ("wangle", "angle", "dir", "direction", "wind_dir") ? :wangle :
                  h in ("windcd", "cd") ? :windcd : nothing
            key === nothing && (@warn "wind file $path: column '$h' is not one of time, w10, wangle, windcd — ignored"; continue)
            haskey(idx, key) && throw(ArgumentError("wind file $path: two columns name $(key)"))
            i <= ncols || throw(ArgumentError("wind file $path: header names $(length(_header_names(lines[1]))) columns but the rows have $ncols"))
            idx[key] = i
        end
        (haskey(idx, :time) && haskey(idx, :w10)) || throw(ArgumentError(
            "wind file $path: the header must name a time and a w10 column (got: $(lines[1]))"))
    else
        idx[:time] = 1; idx[:w10] = 2
        ncols >= 3 && (idx[:wangle] = 3)
        ncols >= 4 && (idx[:windcd] = 4)
    end
    n = length(cols[idx[:time]])
    for (k, i) in idx
        length(cols[i]) == n || throw(DimensionMismatch("wind file $path: column $k has $(length(cols[i])) rows, time has $n"))
    end
    t      = Float64.(cols[idx[:time]])
    (issorted(t) && allunique(t)) || throw(ArgumentError("wind file $path: the time column must increase"))
    w10    = Float64.(cols[idx[:w10]])
    wangle = haskey(idx, :wangle) ? Float64.(cols[idx[:wangle]]) : zeros(n)
    windcd = haskey(idx, :windcd) ? Float64.(cols[idx[:windcd]]) : Float64[]
    return t, w10, wangle, windcd
end

function _load_vegetation(d::Dict, base::String, x_bathy::Vector{Float64})
    vegcd  = Float64(get(d, "vegcd",  1.0))
    vegcdm = Float64(get(d, "vegcdm", vegcd))
    uproot = Bool(get(d, "uproot", true))
    np = length(x_bathy)
    if haskey(d, "veg_file")
        fp = joinpath(base, d["veg_file"])
        isfile(fp) || throw(ArgumentError("vegetation.veg_file not found: $fp"))
        v = _read_vegetation_file(fp, x_bathy)
    else
        for k in ("x_start", "x_end", "vegn", "vegb", "vegd")
            haskey(d, k) || throw(ArgumentError(
                "[vegetation] without veg_file needs $k (the stand is vegn/vegb/vegd over x_start..x_end)"))
        end
        xs, xe = Float64(d["x_start"]), Float64(d["x_end"])
        xs < xe || throw(ArgumentError("[vegetation]: x_start must be < x_end"))
        inz = [xs <= xi <= xe ? 1.0 : 0.0 for xi in x_bathy]
        vd = Float64(d["vegd"])
        v = (vegn = reshape(Float64(d["vegn"]) .* inz, np, 1), vegb = reshape(Float64(d["vegb"]) .* inz, np, 1),
             vegd = reshape(vd .* inz, np, 1), vegh = reshape(Float64(get(d, "vegh", vd)) .* inz, np, 1),
             vegrd = zeros(0, 0), vegrh = zeros(0, 0))
    end
    stand = vec(v.vegn) .> 0.0
    vegrd = size(v.vegrd, 1) > 0 ? v.vegrd :
            haskey(d, "vegrd") ? reshape(Float64(d["vegrd"]) .* stand, np, 1) : zeros(0, 0)
    vegrh = size(v.vegrh, 1) > 0 ? v.vegrh :
            haskey(d, "vegrh") ? reshape(Float64(d["vegrh"]) .* stand, np, 1) : zeros(0, 0)
    return VegetationInput(; vegcd=vegcd, vegcdm=vegcdm, vegn=v.vegn, vegb=v.vegb, vegd=v.vegd, vegh=v.vegh,
                             vegrd=vegrd, vegrh=vegrh, uproot=uproot)
end

function _read_vegetation_file(path, x_ref)
    lines = _csv_lines(path)
    has_header = !all(c -> isdigit(c) || c in " \t.,-+eE", lines[1])
    data_lines = has_header ? lines[2:end] : lines
    cols = _parse_csv_columns(data_lines, path)
    ncols = length(cols)
    ncols >= 4 || throw(ArgumentError("veg_file $path must have at least 4 columns: x, vegn, vegb, vegd"))
    xf = Float64.(cols[1])
    issorted(xf) && allunique(xf) || throw(ArgumentError("veg_file $path: the x column must increase"))
    np = length(x_ref)
    on(c) = reshape([xf[1] <= xi <= xf[end] ? interp1(xf, Float64.(c), xi) : 0.0 for xi in x_ref], np, 1)
    vegd = on(cols[4])
    return (vegn = on(cols[2]), vegb = on(cols[3]), vegd = vegd, vegh = ncols >= 5 ? on(cols[5]) : copy(vegd),
            vegrd = ncols >= 6 ? on(cols[6]) : zeros(0, 0), vegrh = ncols >= 7 ? on(cols[7]) : zeros(0, 0))
end

function _load_porous(d::Dict, base::String, x_bathy::Vector{Float64})
    porosity = Float64(get(d, "porosity", 0.4))
    dn50     = Float64(get(d, "stone_diameter", 0.02))
    cstabn   = Float64(get(d, "cstabn", NaN))
    if haskey(d, "porous_file")
        fp = joinpath(base, d["porous_file"])
        isfile(fp) || throw(ArgumentError("porous.porous_file not found: $fp"))
        lines = _csv_lines(fp)
        has_hdr = _has_header(lines[1])
        cols = _parse_csv_columns(has_hdr ? lines[2:end] : lines, fp)
        length(cols) >= 2 || throw(ArgumentError("porous_file must have 2 columns: x, z_porous"))
        xp = Float64.(cols[1]); zp = Float64.(cols[2])
        return PorousInput(xp, zp; porosity=porosity, stone_diameter=dn50, cstabn=cstabn)
    else
        zp_uniform = Float64(get(d, "z_porous", -10.0))
        return PorousInput(x_bathy, fill(zp_uniform, length(x_bathy));
                           porosity=porosity, stone_diameter=dn50, cstabn=cstabn)
    end
end

const RETIRED_CSHORE_KEYS = [
    ("facSK", :root)                => "[wave_nonlinearity] skewness",
    ("facAS", :root)                => "[wave_nonlinearity] asymmetry",
    ("gamma", :root)                => "[breaking] gamma",
    ("gamma", :grid)                => "[breaking] gamma",
    ("gamma_method", :root)         => "[breaking] method",
    ("gamma_a", :root)              => "[breaking] a",
    ("gamma_b", :root)              => "[breaking] b",
    ("gamma_min", :root)            => "[breaking] min",
    ("gamma_max", :root)            => "[breaking] max",
    ("breaker_delay", :root)        => "[breaking] delay",
    ("max_dzb_per_step", :root)     => "[limiters] dzb",
    ("dzb_dt_control", :root)       => "[limiters] dzb_mode = \"dt\" (true) or \"clip\" (false)",
    ("min_substep_s", :root)        => "[limiters] min_substep_s",
    ("morph_diffusion", :root)      => "nothing (removed)",
    ("morph_diffusion", :limiters)  => "nothing (removed)",
    ("swash_taper_h", :root)        => "nothing (the swash taper was removed)",
    ("sediment_scheme", :root)      => "nothing: one exact per-fraction bookkeeping (removed 2026-11-02)",
    ("sediment_scheme", :limiters)  => "nothing: one exact per-fraction bookkeeping (removed 2026-11-02)",
    ("exact_mass", :root)           => "nothing (always exact); a closed seaward edge is seaward_sediment = \"closed\"",
    ("exact_mass", :limiters)       => "nothing (always exact); a closed seaward edge is seaward_sediment = \"closed\"",
    ("mass_adjust", :root)          => "nothing (the zero-mean ADJUST is gone)",
    ("mass_adjust", :limiters)      => "nothing (the zero-mean ADJUST is gone)",
    ("fraction_conservation", :multifraction) => "nothing (every grain size is always conserved)",
    ("pickup_smoother", :multifraction)       => "nothing (the pickup smoother was removed)",
    ("n_pickup_smooth", :multifraction)       => "nothing (the pickup smoother was removed)",
    ("pickup_smoothing_length", :multifraction) => "nothing (the pickup smoother was removed)",
    ("pickup_wetgate", :multifraction)        => "nothing (the pickup smoother was removed)",
    ("process_mixtoplayer", :multifraction)   => "nothing (transport reads the active layer)",
    ("gravel_direction", :multifraction)      => "nothing (gravel classes move by cshore.f's SEDTRA with its stone/gravel branch)",
    ("alt_min", :thermal)           => "nothing (the ALT clamps were removed 2026-11-03)",
    ("alt_max", :thermal)           => "nothing (the ALT clamps were removed 2026-11-03)",
    ("scour_floor_factor", :thermal) => "[bathymetry] hardbottom_z (an explicit floor level)",
    ("scour_floor_z", :root)        => "[bathymetry] hardbottom_z (the level the bed never erodes below; hardbottom_file for a structure)",
    ("scour_floor_z", :limiters)    => "[bathymetry] hardbottom_z",
    ("scour_floor_z", :thermal)     => "[bathymetry] hardbottom_z (thermal takes max(thaw front, hardbottom_z))",
    ("n_rep", :thermal)             => "nothing (columns are per shore node)",
    ("smoothing", :numerics)             => "[solver] smoothing",
    ("smoothing_operator", :numerics)    => "[solver] smoothing_operator",
    ("half_window_cap", :numerics)       => "[solver] half_window_cap",
    ("fv_landward_tail", :numerics)      => "[solver] fv_landward_tail",
    ("seaward_decay_padding", :numerics) => "[solver] seaward_decay_padding",
    ("bed_celerity", :numerics)          => "nothing (removed 2026-11-04: the implicit slope term made the response celerity unnecessary)",
    ("bed_celerity", :solver)            => "nothing (removed 2026-11-04: the implicit slope term made the response celerity unnecessary)",
    ("exner", :numerics)                 => "[solver] exner",
    ("min_depth_wcint", :numerics)       => "[solver] min_depth_wcint",
    ("thermal_cfl", :numerics)           => "[solver] thermal_cfl",
    ("mass_budget_atol", :numerics)      => "[solver] mass_budget_atol",
    ("mass_budget_rtol", :numerics)      => "[solver] mass_budget_rtol",
    ("maxite", :numerics)                => "[solver] maxite",
    ("eps1", :numerics)                  => "[solver] eps1",
    ("eps2", :numerics)                  => "[solver] eps2",
    ("iwcint_along_tol", :numerics)      => "[solver] iwcint_along_tol",
    ("iwcint_along_maxite", :numerics)   => "[solver] iwcint_along_maxite",
    ("wave_current_flux", :hydrodynamics) => "[solver] wave_current_flux",
    ("fortran_numerics", :hydrodynamics) => "[solver] fortran_numerics",
    ("swash_zone", :hydrodynamics)       => "[options] iover (0 = off)",
    ("swash_zone", :solver)              => "[options] iover (0 = off)",
    ("enabled", :thermal)                => "[options] ithermal = 1 / 0",
    ("active", :thermal)                 => "[options] ithermal = 1 / 0",
    ("enabled", :aeolian)                => "[options] iaeolian = 1 / 0",
    ("active", :aeolian)                 => "[options] iaeolian = 1 / 0",
    ("enabled", :face_reflect)           => "[options] iface_reflect = 1 / 0",
    ("active", :face_reflect)            => "[options] iface_reflect = 1 / 0",
    ("enabled", :wave_nonlinearity)      => "[options] iasym = 1 / 0",
    ("active", :wave_nonlinearity)       => "[options] iasym = 1 / 0",
    ("swash_hwdmin", :hydrodynamics)     => "[solver] swash_hwdmin",
    ("sismax", :hydrodynamics)           => "[solver] sismax",
    ("submerged_h_min", :hydrodynamics)  => "[solver] submerged_h_min",
    ("roller_beta", :hydrodynamics)      => "[solver] roller_beta",
    ("weibull", :hydrodynamics)  => "nothing (IWEIBULL is not implemented)",
    ("alt_slope_projection", :thermal) => "[thermal] alt_lateral_max (1.0 = off)",
    ("alt_slope_factor_max", :thermal) => "[thermal] alt_lateral_max",
    ("swash_pwet_max", Symbol("slopes.creep")) => "nothing (it was never read; removed 2026-12-11)",
]

function _retired_section(d, sec::Symbol)
    sec === :root && return d
    t = d
    for name in split(String(sec), '.')
        t = get(t, name, nothing)
        t isa AbstractDict || return Dict{String,Any}()
    end
    return t
end

function _retired_cshore_keys(d::Dict, path)
    hits = ["$(sec === :root ? "" : "[$(sec)] ")$k -> $new" for ((k, sec), new) in RETIRED_CSHORE_KEYS
            if haskey(_retired_section(d, sec), k)]
    isempty(hits) || throw(ArgumentError(
        "read_cshorejl($path): these spellings were retired (2026-11-04 unless the entry gives a date):\n  " * join(hits, "\n  ") *
        "\nRun CSHORE.migrate_cshore_config(\"$path\") to rewrite the file (it keeps a .bak copy)."))
    return nothing
end

"""
    _build_thermal_config(d, np) -> ThermalConfig

`[thermal]` → `ThermalConfig`. A single number for `R_insulation` or `Q_thermosyphon` applies at every one of
the `np` bathymetry points.
"""
function _build_thermal_config(d::Dict, np::Int)
    d = Dict{String,Any}(k => (k in ("R_insulation", "Q_thermosyphon") && _toml_number(v) ? fill(Float64(v), np) : v)
                         for (k, v) in d)
    kw = Dict{Symbol,Any}(
        :nz => 30, :dz => 0.1, :k_frozen => 1.5, :k_thawed => 0.8,
        :C_frozen => 1.8e6, :C_thawed => 3.0e6, :L => 3.34e8,
        :moisture => 0.35, :T_init => -5.0, :T_lower => -5.0,
        :z_bottom => -Inf, :cfl_safety => 0.4)
    merge!(kw, _overlay_struct_kwargs(ThermalConfig, d;
        reserved=["active", "enabled", "thermal_bc_file", "T_air", "T_water", "time",
                  "alt_slope_projection", "alt_slope_factor_max"]))
    ThermalConfig(; kw...)
end

function _load_thermal_bc(d::Dict, base::String, timebc_ref::Vector{Float64})
    if haskey(d, "thermal_bc_file")
        fp = joinpath(base, d["thermal_bc_file"])
        isfile(fp) || throw(ArgumentError("thermal.thermal_bc_file not found: $fp"))
        lines = _csv_lines(fp)
        has_hdr = _has_header(lines[1])
        cols = _parse_csv_columns(has_hdr ? lines[2:end] : lines, fp)
        length(cols) >= 3 || throw(ArgumentError("thermal_bc_file must have 3 columns: time, T_air, T_water"))
        t = Float64.(cols[1]); Ta = Float64.(cols[2]); Tw = Float64.(cols[3])
        sd = length(cols) >= 4 ? Float64.(cols[4]) : Float64[]
        return ThermalBoundaryTimeSeries(; time=t, T_air=Ta, T_water=Tw, snow_depth=sd)
    elseif haskey(d, "T_air") && haskey(d, "T_water")
        Ta = Float64.(d["T_air"]); Tw = Float64.(d["T_water"])
        t  = haskey(d, "time") ? Float64.(d["time"]) : timebc_ref
        return ThermalBoundaryTimeSeries(; time=t, T_air=Ta, T_water=Tw)
    else
        @warn "read_cshorejl: [thermal] active but no thermal_bc_file or T_air/T_water provided — using T_init everywhere"
        return nothing
    end
end

const _AEOLIAN_COVER_KEYS = ("vegetation", "vegrho", "vegrho_eq", "alpha", "dynamics_enabled", "tau_growth",
                             "k_burial", "biomass", "biomass_eq", "species")

function _build_groundwater_config(d::Dict)
    kw = Dict{Symbol,Any}()
    for (k, v) in d
        s = Symbol(k)
        s in fieldnames(GroundwaterConfig) || throw(ArgumentError(
            "read_cshorejl [groundwater]: unknown parameter '$k' (allowed: " *
            "$(join(fieldnames(GroundwaterConfig), ", ")))"))
        kw[s] = v isa AbstractVector ? Float64.(v) : Float64(v)
    end
    return GroundwaterConfig(; kw...)
end

function _build_aeolian_config(d::Dict)
    cov_keys = [k for k in _AEOLIAN_COVER_KEYS if haskey(d, k)]
    isempty(cov_keys) || throw(ArgumentError(
        "read_cshorejl [aeolian]: $(join(cov_keys, ", ")) cannot be given in a .cshore file. The file's capture " *
        "cover is the contour form (z_contour, decay_length); a DensityVegetation or MultiSpeciesVegetation cover " *
        "is set with configure(vegetation = Vegetation(cover = ...))."))
    _f(k, def) = Float64(get(d, k, def))
    vegetation = ContourVegetation(; z_contour = _f("z_contour", NaN), decay_length = _f("decay_length", 0.0))
    kw = _overlay_struct_kwargs(AeolianConfig, d; reserved = ["z_contour", "decay_length"])
    return AeolianConfig(; kw..., vegetation = vegetation)
end

function _build_diffusion_config(d::Dict)
    kw = Dict{Symbol,Any}(
        :D_base => 0.01, :critical_angle_deg => rad2deg(0.7), :slope_exponent => 2.0,
        :critical_factor => 10.0, :max_diffusivity => 1000.0)
    for (old, new) in (("critical_slope", "critical_angle_deg"), ("wet_critical_slope", "wet_critical_angle_deg"))
        haskey(d, old) && throw(ArgumentError(
            "[diffusion] `$old` (radians) was replaced by `$new` (degrees) on 2026-11-02 -- " *
            "use $new = $(round(rad2deg(Float64(d[old])), digits = 4))"))
    end
    (haskey(d, "active") || haskey(d, "enabled")) && throw(ArgumentError(
        "[slopes.creep] active / enabled were retired 2026-11-04: the switch is [options] icreep = 1 / 0"))
    merge!(kw, _overlay_struct_kwargs(DiffusionConfig, d))
    DiffusionConfig(; kw...)
end

function _load_tidal_input(d::Dict, base::String)
    if haskey(d, "file")
        fp = joinpath(base, d["file"])
        lines = _csv_lines(fp)
        has_hdr = _has_header(lines[1])
        cols = _parse_csv_columns(has_hdr ? lines[2:end] : lines, fp)
        t = Float64.(cols[1]); detady = Float64.(cols[2])
        dswldt = length(cols) >= 3 ? Float64.(cols[3]) : Float64[]
        return TidalInput(; time=t, detady=detady, dswldt=dswldt)
    else
        t      = Float64.(d["time"])
        detady = Float64.(d["detady"])
        dswldt = haskey(d, "dswldt") ? Float64.(d["dswldt"]) : Float64[]
        return TidalInput(; time=t, detady=detady, dswldt=dswldt)
    end
end

function _load_current_input(d::Dict, base::String)
    if haskey(d, "file")
        fp = joinpath(base, d["file"])
        lines = _csv_lines(fp)
        has_hdr = _has_header(lines[1])
        cols = _parse_csv_columns(has_hdr ? lines[2:end] : lines, fp)
        return CurrentInput(; time=Float64.(cols[1]), vbc=Float64.(cols[2]))
    else
        return CurrentInput(; time=Float64.(d["time"]), vbc=Float64.(d["vbc"]))
    end
end

"""A CSV's first line is a header when any of its fields is not a number."""
_has_header(line::AbstractString) =
    any(tok -> tryparse(Float64, tok) === nothing, split(strip(line), r"[,\s]+"; keepempty = false))

_header_names(line::AbstractString) = lowercase.(split(strip(line), r"[,\s]+"; keepempty = false))

"""
    _parse_csv_columns(lines, path = "") -> Vector{Vector{Float64}}

Data lines → column vectors, comma separated when any line has a comma, else whitespace separated. Every row
must give a number in every column: an empty field, a short row or a non-number is an `ArgumentError`.
"""
function _parse_csv_columns(lines::Vector{<:AbstractString}, path::AbstractString = "")
    isempty(lines) && return Vector{Float64}[]
    use_comma = any(l -> ',' in l, lines)
    splitter = use_comma ? r"\s*,\s*" : r"\s+"
    rows = [strip(l) for l in lines if !isempty(strip(l))]
    parsed = [split(r, splitter) for r in rows]
    ncols = length(parsed[1])
    at = isempty(path) ? "" : "$path: "
    cols = [Float64[] for _ in 1:ncols]
    for (r, row) in zip(rows, parsed)
        length(row) == ncols || throw(ArgumentError(
            "$(at)the row '$r' has $(length(row)) values but the first row has $ncols: every row needs a value in every column"))
        for (i, v) in enumerate(row)
            isempty(v) && throw(ArgumentError(
                "$(at)the row '$r' has an empty field (column $i): every row needs a value in every column"))
            x = tryparse(Float64, v)
            x === nothing && throw(ArgumentError("$(at)'$v' in the row '$r' is not a number"))
            push!(cols[i], x)
        end
    end
    return cols
end

function _load_1col(path::AbstractString, what::String)
    isfile(path) || throw(ArgumentError("$what file not found: $path"))
    vals = Float64[]
    for line in _text_lines(path)
        for tok in split(line)
            isempty(tok) && continue
            push!(vals, parse(Float64, tok))
        end
    end
    return vals
end

_req(d, key, label) = haskey(d, key) ? d[key] :
    throw(ArgumentError("read_cshorejl: missing required field '$label'"))
