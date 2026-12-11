# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

mutable struct InfileTokens
    header::Vector{String}
    tokens::Vector{String}
    pos::Int
    erdc::Bool
end

"""
    _tokenize_infile(path) -> InfileTokens

Split `path` into its NLINES header lines and the body's whitespace-separated tokens.
"""
function _tokenize_infile(path::AbstractString)
    raw_lines = _text_lines(path)
    isempty(raw_lines) && throw(ArgumentError("empty infile: $path"))

    first_tok = _first_numeric_token(raw_lines[1])
    nlines_f = first_tok === nothing ? nothing : tryparse(Float64, first_tok)
    nlines_f === nothing && throw(ArgumentError(
        "infile $path: expected NLINES on line 1, got: $(raw_lines[1])"))
    nlines = round(Int, nlines_f, RoundNearestTiesAway)
    nlines ≥ 0 || throw(ArgumentError("infile $path: NLINES must be non-negative, got $nlines"))

    1 + nlines ≤ length(raw_lines) || throw(ArgumentError(
        "infile $path: declared $nlines header lines but only $(length(raw_lines)-1) remain"))
    header = String[rstrip(raw_lines[1+i]) for i in 1:nlines]

    body_lines = @view raw_lines[(2+nlines):end]
    tokens = String[]
    erdc = false
    for line in body_lines
        erdc = erdc || occursin("-->", line)
        append!(tokens, _record_tokens(line))
        push!(tokens, "\n")
    end
    return InfileTokens(header, tokens, 1, erdc)
end

"""Byte index where an inline `->` / `-->` annotation starts, or `nothing`."""
function _annotation_start(line::AbstractString)
    m = findfirst("->", line)
    m === nothing && return nothing
    pos = first(m)
    while pos > 1 && line[pos-1] == '-'
        pos -= 1
    end
    return pos
end

const _FORTRAN_D_EXPONENT = r"^([+-]?(?:\d+\.?\d*|\.\d+))[dD]([+-]?\d+)$"

"""
    _record_tokens(line) -> Vector{String}

The values of one input record as FORTRAN list-directed input separates them: blanks or commas, up to an inline
`->` annotation; a `D` exponent (`0.22D+00`) is written as `E`.
"""
function _record_tokens(line::AbstractString)
    cut = _annotation_start(line)
    trimmed = cut === nothing ? line : line[1:cut-1]
    return [replace(String(t), _FORTRAN_D_EXPONENT => s"\1e\2")
            for t in split(trimmed, c -> isspace(c) || c == ','; keepempty = false)]
end

"""Return the first value on `line` (see `_record_tokens`), or `nothing` if empty."""
function _first_numeric_token(line::AbstractString)
    v = _record_tokens(line)
    return isempty(v) ? nothing : v[1]
end

function _next_token(t::InfileTokens)
    while t.pos ≤ length(t.tokens) && t.tokens[t.pos] == "\n"
        t.pos += 1
    end
    t.pos ≤ length(t.tokens) || throw(ArgumentError(
        "infile parser: unexpected end of tokens at position $(t.pos)"))
    s = t.tokens[t.pos]
    t.pos += 1
    return s
end

"""Discard the remaining tokens on the current line, as a FORTRAN READ discards the rest of its record."""
function _skip_rest_of_line(t::InfileTokens)
    while t.pos ≤ length(t.tokens)
        tok = t.tokens[t.pos]
        t.pos += 1
        tok == "\n" && return
    end
end

"""
    _next_values(t, n) -> Vector{String}

One cshore.f `READ(11,*)` of `n` values: it goes on to the next lines only while values are missing and
discards the rest of the last line it read.
"""
function _next_values(t::InfileTokens, n::Int)
    v = [_next_token(t) for _ in 1:n]
    _skip_rest_of_line(t)
    return v
end

_next_floats(t::InfileTokens, n::Int) = parse.(Float64, _next_values(t, n))
_next_float(t::InfileTokens) = _next_floats(t, 1)[1]
_next_int(t::InfileTokens) = round(Int, _next_float(t), RoundNearestTiesAway)

"""Next integer token without consuming it (a `.0` fraction is allowed), else `nothing`."""
function _peek_int(t::InfileTokens)
    p = t.pos
    while p ≤ length(t.tokens) && t.tokens[p] == "\n"
        p += 1
    end
    p > length(t.tokens) && return nothing
    s = t.tokens[p]
    val = tryparse(Int, s)
    if val === nothing
        f = tryparse(Float64, s)
        f === nothing && return nothing
        abs(f - round(f)) > 1e-9 && return nothing
        val = Int(round(f))
    end
    return val
end

"""
    _next_iprofl(t) -> (iprofl::Int, ismooth::Int)

IPROFL is read as a float: `1.1` is `iprofl=1, ismooth=0`; `1.0` is `iprofl=1, ismooth=1`.
"""
function _next_iprofl(t::InfileTokens)
    raw = _next_float(t)
    iprofl_int = floor(Int, raw + 1e-9)
    frac = raw - iprofl_int
    tmp = round(Int, 10 * frac)
    ismooth = tmp == 1 ? 0 : 1
    return iprofl_int, ismooth
end


"""
    _flat_to_categories(; dx, bathymetry_x, bathymetry_z, friction, timebc, hrmsbc, tpbc, swlbc,
                          options::OptionFlags, ...) -> UserConfig

Map a FORTRAN-style flat input (the infile's values and i-flags) onto the categories; `read_infile` and
`read_xbeach_params` build their `UserConfig` through it.
"""
function _flat_to_categories(; dx::Float64, bathymetry_x::Vector{Float64}, bathymetry_z::Vector{Float64}, dx_fine::Float64 = NaN, refine_x0::Float64 = NaN, refine_x1::Float64 = NaN, refine_z0::Float64 = NaN, refine_z1::Float64 = NaN,
        transition_length::Float64 = 50.0, refine_margin_landward::Float64 = 0.0, friction::Union{Nothing,Float64,Vector{Float64}}, timebc::Vector{Float64}, hrmsbc::Vector{Float64}, tpbc::Vector{Float64}, swlbc::Vector{Float64}, wangbc::Union{Nothing,Vector{Float64}} = nothing, wsetbc::Union{Nothing,Vector{Float64}} = nothing, t_end::Union{Nothing,Float64} = nothing, window_mean::Bool = false,
        options::OptionFlags = OptionFlags(), sediment::Union{Nothing,SedimentConfig} = nothing, multifraction::Union{Nothing,MultifractionConfig} = nothing, hardbottom_z::Union{Nothing,Vector{Float64}} = nothing,
        porous::Union{Nothing,PorousInput} = nothing, porous_z::Union{Nothing,Vector{Float64}} = nothing, porosity::Float64 = 0.4, stone_diameter::Float64 = 0.02,
        wire_mesh::Union{Nothing,Vector{Float64}} = nothing, stone_on_sand::Bool = false, cpston::Float64 = 1.0,
        floor_transport_limit::Bool = false, vegetation::Union{Nothing,VegetationInput} = nothing,
        clay::Union{Nothing,ClayInput} = nothing, dike::Union{Nothing,DikeErosionInput} = nothing, tidal::Union{Nothing,TidalInput} = nothing, current::Union{Nothing,CurrentInput} = nothing, aeolian::Union{Nothing,AeolianConfig} = nothing, windshear::Union{Nothing,WindShearConfig} = nothing,
        wave_nonlinearity::Union{Nothing,WaveNonlinearityConfig} = nothing, groundwater::Union{Nothing,GroundwaterConfig} = nothing, rcrest::Float64 = NaN,
        min_substep_s::Float64 = 0.0, max_substep_s::Float64 = Inf, sorting_cfl::Float64 = 4.0,
        seaward_sediment::Union{Nothing,Symbol} = nothing, landward_sediment::Symbol = :closed, rwh::Float64 = 0.02,
        iswlsl::Int = 0, swland::Union{Nothing,Vector{Float64}} = nothing,
        allow_unbounded::Bool = false, face_reflect::Union{Nothing,FaceReflectConfig} = nothing,
        slopes::Union{Nothing,SlopeRelaxationConfig} = nothing, thermal::Union{Nothing,ThermalConfig} = nothing, snow::Union{Nothing,SnowConfig} = nothing, thermal_time::Union{Nothing,Vector{Float64}} = nothing,
        T_air::Union{Nothing,Vector{Float64}} = nothing, T_water::Union{Nothing,Vector{Float64}} = nothing, snow_depth::Union{Nothing,Vector{Float64}} = nothing, w10::Union{Nothing,Vector{Float64}} = nothing, wangle::Union{Nothing,Vector{Float64}} = nothing, windcd::Union{Nothing,Vector{Float64}} = nothing,
        gamma::Float64 = 0.78, gamma_method::Symbol = :constant, gamma_a::Float64 = 0.76, gamma_b::Float64 = 0.29, gamma_min::Float64 = 0.35, gamma_max::Float64 = 0.90,
        gamma_sr_slope::Float64 = 3.9, max_dzb_per_step::Float64 = 0.1, dzb_dt_control::Bool = true,
        breaker_delay::Float64 = 0.0, min_depth_wcint::Float64 = 0.10, f_min::Float64 = 0.002, f_sheet::Float64 = 0.015, theta_sheet::Float64 = 1.0, f_ripple_exp::Float64 = 0.5,
        friction_model::Symbol = :constant, ks_factor::Float64 = 2.5, fw_max::Float64 = 0.3, washload_d::Float64 = 0.0,
        mass_ledger::Bool = false)
    friction === nothing && throw(ArgumentError(
        "`friction` is required: it changes every result and has no defensible default (the former 0.002 " *
        "is a smooth-bed value; a gravel beach calibrates near 0.14). Pass friction = <value>; recipes in examples/julia/setups.jl."))
    o = options
    o.iline == 1 || throw(ArgumentError("iline > 1 is handled by read_infile after this mapping"))
    morph = o.iprofl != 0
    morph && sediment === nothing && throw(ArgumentError(
        "`sediment` is required when iprofl != 0 (morphodynamics is on unless IPROFL = 0). Grain size sets " *
        "transport; the stock SedimentConfig is not a statement about any site. Pass " *
        "sediment = SedimentConfig(d50 = ...); recipes in examples/julia/setups.jl."))
    mf = multifraction === nothing ? MultifractionConfig() : multifraction
    if thermal !== nothing && (T_air === nothing || T_water === nothing)
        @warn "infile: thermal model given without T_air/T_water -- driven at 0 degC (configure() refuses this)" maxlog=1
    end
    if aeolian !== nothing && o.iaeolian == 0
        @warn "infile: an aeolian model with iaeolian=0 is ignored (configure(): presence switches it on)" maxlog=1
    end
    o.iwindshear == 1 && windshear === nothing && throw(ArgumentError(
        "iwindshear = 1 needs a WindShearConfig (windshear = WindShearConfig(...))"))
    th = thermal
    initial = InitialConditions(x = bathymetry_x, z = bathymetry_z, dx = dx, dx_fine = dx_fine,
        refine = (dx_fine != 0 && isfinite(refine_x0) && isfinite(refine_x1)) ? :manual :
                 (dx_fine != 0 && isfinite(refine_z0)) ? :elevation : :auto,
        refine_x0 = refine_x0, refine_x1 = refine_x1, refine_z0 = refine_z0, refine_z1 = refine_z1,
        transition_length = transition_length,
        refine_margin_landward = refine_margin_landward,
        hardbottom_z = hardbottom_z,
        porous_z = porous_z,
        hardbottom_active = (o.isedav != 0) || hardbottom_z !== nothing || (o.iperm == 1 && (porous !== nothing || porous_z !== nothing)),
        allow_unbounded = allow_unbounded,
        composition = BedComposition(grain_sizes = mf.grain_sizes, fractions = mf.initial_fractions,
                                     spatial = mf.initial_fractions_spatial, nlayers = mf.nlayers,
                                     layer_thickness = mf.layer_thickness, porosity = mf.porosity),
        T_init = th === nothing ? -5.0 : th.T_init, T_lower = th === nothing ? -5.0 : th.T_lower,
        T_init_profile = th === nothing ? Tuple{Float64,Float64}[] : th.T_init_profile)
    nt = length(timebc)
    tt = thermal_time === nothing ? timebc : thermal_time
    forcing = Forcing(time = timebc, hrms = hrmsbc, tp = tpbc, swl = swlbc,
        wang = wangbc === nothing ? zeros(nt) : wangbc, wset = wsetbc,
        tide = o.itide == 1 ? tidal : nothing, current = o.icurrent == 1 ? current : nothing,
        wind = (o.iwind == 1 || o.iaeolian == 1) && w10 !== nothing ?
               WindForcing(time = timebc, w10 = collect(w10), wangle = wangle === nothing ? zeros(nt) : collect(wangle),
                           windcd = windcd === nothing ? nothing : collect(windcd)) : nothing,
        thermal = th === nothing ? nothing :
                  ThermalForcing(time = collect(tt), T_air = T_air === nothing ? fill(0.0, length(tt)) : collect(T_air),
                                 T_water = T_water === nothing ? fill(0.0, length(tt)) : collect(T_water),
                                 snow_depth = snow_depth === nothing ? nothing : collect(snow_depth)),
        lab_units = o.ilab == 1, t_end = t_end, window_mean = window_mean)
    bed = Bed(friction = friction, sediment = sediment, morphodynamic = morph,
        friction_regime = o.ifriction_spatial == 1,
        friction_model = friction_model, ks_factor = ks_factor, fw_max = fw_max, washload_d = washload_d,
        transport = TransportOptions(formula = mf.transport_formula, svr_scale = mf.svr_scale,
            svr_wave_scale = mf.svr_wave_scale, svr_current_scale = mf.svr_current_scale,
            size_dependent_shields = mf.use_size_dependent_shields, hiding_exposure = mf.use_hiding_exposure,
            hiding_method = mf.hiding_method, tadapt_multiplier = mf.tadapt_multiplier, facDOD = mf.facDOD),
        clay = o.iclay == 1 ? clay : nothing,
        slopes = slopes === nothing ? SlopeRelaxationConfig() : slopes,
        seaward_sediment = seaward_sediment, landward_sediment = landward_sediment,
        alongshore_gradient = o.iqydy == 1,
        f_min = f_min, f_sheet = f_sheet, theta_sheet = theta_sheet, f_ripple_exp = f_ripple_exp,
        floor_transport_limit = floor_transport_limit)
    hydro = Hydrodynamics(breaking = Breaking(gamma = gamma, method = gamma_method, a = gamma_a, b = gamma_b,
                                              min = gamma_min, max = gamma_max, sr_slope = gamma_sr_slope, delay = breaker_delay),
        nonlinearity = wave_nonlinearity, face_reflect = face_reflect,
        roller = o.iroll == 1, angle = o.iangle == 1, wave_current = o.iwcint == 1, alongshore = o.iwcint_along == 1,
        transmission = o.iwtran == 1,
        nl_dispersion = o.inl_dispersion == 1, v_transport = o.iv_transport == 1, dissipation = o.idiss,
        fv = o.iveg == 3 ? o.ifv : nothing)
    thermal_cat = th === nothing ? nothing : Thermal(k_frozen = th.k_frozen, k_thawed = th.k_thawed,
        C_frozen = th.C_frozen, C_thawed = th.C_thawed, L = th.L, moisture = th.moisture, alt_lateral_max = th.alt_lateral_max,
        z_bottom = th.z_bottom, R_insulation = th.R_insulation, Q_thermosyphon = th.Q_thermosyphon, snow = snow)
    cover = (aeolian === nothing || (aeolian.vegetation isa ContourVegetation && isnan(aeolian.vegetation.z_contour))) ?
            nothing : aeolian.vegetation
    drag = vegetation
    o.iveg_dynamics == 1 && _veg_dynamics_error()
    vegetation_cat = (drag === nothing && cover === nothing) ? nothing :
        Vegetation(drag = drag, mode = o.iveg == 0 ? 1 : o.iveg, dynamics = o.iveg_dynamics == 1, cover = cover)
    aeolian_cat = o.iaeolian == 1 && aeolian !== nothing ? Aeolian(kernel = aeolian, windshear = o.iwindshear == 1 ? windshear : nothing,
        wave_coupling = o.iwave_aeolian_coupling == 1, threshold_extras = o.iwind_threshold_extras == 1) : nothing
    groundwater_cat = (groundwater === nothing && o.infilt == 0 && o.ipond == 0) ? nothing :
        Groundwater(model = groundwater, infiltration = o.infilt == 1, ponding = o.ipond == 1)
    structures_cat = (dike === nothing && porous === nothing && porous_z === nothing && isempty(o.ivwall) &&
                      isnan(rcrest) && rwh == 0.02 && stone_diameter == 0.02 && iswlsl == 0 && swland === nothing &&
                      wire_mesh === nothing && !stone_on_sand && cpston == 1.0) ? nothing :
        Structures(dike = o.iprofl == 2 ? dike : nothing, porous = o.iperm == 1 ? porous : nothing,
                   stone_diameter = stone_diameter, wall = !isempty(o.ivwall) && o.ivwall[1] == 1,
                   crest_height = rcrest, runup_wire_height = rwh, landward_swl_mode = iswlsl, landward_swl = swland,
                   wire_mesh = wire_mesh, stone_on_sand = stone_on_sand, cpston = cpston)
    numerics = Numerics(max_dzb_per_step = max_dzb_per_step, dzb_dt_control = dzb_dt_control,
        min_substep_s = min_substep_s, max_substep_s = max_substep_s, sorting_cfl = sorting_cfl,
        n_composition_smooth = mf.n_composition_smooth,
        n_face_flux_smooth = mf.n_face_flux_smooth,
        face_flux_smoothing_length = mf.face_flux_smoothing_length,
        composition_smoothing_length = mf.composition_smoothing_length,
        thermal_nz = th === nothing ? 30 : th.nz, thermal_dz = th === nothing ? 0.1 : th.dz,
        mass_ledger = mass_ledger)
    solver = Solver(min_depth_wcint = min_depth_wcint, thermal_cfl = th === nothing ? 0.4 : th.cfl_safety)
    return UserConfig(; initial, forcing, bed, hydro, thermal = thermal_cat, vegetation = vegetation_cat, solver,
                        aeolian = aeolian_cat, groundwater = groundwater_cat, structures = structures_cat, numerics)
end

function _read_measured_spectrum(path::AbstractString, n::Int, ilab::Int)
    if ilab == 0
        @warn "read_infile: IDISS=3 in field mode (ILAB=0): cshore.f never reads NMEASSPEC there, so the vegetation dissipation is zero" maxlog=1
        return Float64[], Float64[], Float64[]
    end
    fp = joinpath(dirname(abspath(path)), "Jadhav_Omeg_Se.txt")
    isfile(fp) || throw(ArgumentError("read_infile: IDISS=3 needs the measured spectrum $fp (cshore.f reads Jadhav_Omeg_Se.txt from the run directory)"))
    rows = [parse.(Float64, split(strip(ln))) for ln in _text_lines(fp) if !isempty(strip(ln))]
    length(rows) >= 9 || throw(ArgumentError("read_infile: $fp needs nine rows (three times omega, Se, k)"))
    pick(r) = (length(r) >= n || throw(ArgumentError("read_infile: $fp row has $(length(r)) values, NMEASSPEC = $n")); r[1:n])
    return pick(rows[7]), pick(rows[8]), pick(rows[9])
end

_input_stop(msg) = throw(ArgumentError("read_infile: cshore.f stops on this input: " * msg))

"""
    _series_at(ts, v, timebc, t_end) -> Vector{Float64}

The series `v(ts)` at the window starts `timebc`; in lab mode (`t_end`, the end of the last window, given) its mean
over each window, as cshore.f's TSINTP.
"""
function _series_at(ts, v, timebc, t_end)
    t_end === nothing && return [interp1(ts, v, tb) for tb in timebc]
    f = [interp1(ts, v, tb) for tb in vcat(timebc, t_end)]
    return [0.5 * (f[k] + f[k + 1]) for k in eachindex(timebc)]
end

"""
    read_infile(path::AbstractString; strict=true, extensions=nothing, mode=:cshore_f, meta=nothing) -> CshoreConfig

Parse a FORTRAN CSHORE `.infile` and return a validated `CshoreConfig`.

- `strict` — kept for compatibility.
- `extensions` — `Dict{Symbol,Any}` of configuration the infile cannot express: `:multifraction`, `:aeolian`,
  `:thermal`, `:slopes`, `:tidal`, `:current`, `:vegetation`, `:porous`.
- `mode` — `:cshore_f` (default): the run reproduces cshore.f; an `extensions` entry cshore.f does not have is
  an error. `:extended`: the infile's inputs on the extended Julia model.
- `fortran` — older spelling of `mode`: `true` is `:cshore_f`, `false` is `:extended`.
- `meta` — `Dict{Symbol,Any}` filled with what cshore.f echoes to ODOC beyond the settings (the configuration
  keeps the same in `cfg.fortran_meta`, which `run_simulation!(cfg; fortran_output = dir)` uses).

Deliberate deviations of the default mode from compiled cshore.f:

- INFILT with IPROFL = 0 or 2: cshore.f's INFILT read (a stray `;` after `IF(IPROFL.EQ.1) READ(11,*) DUM`) sets
  INFILT = NINT(DUM) for every run with IOVER = 1 and IPERM = 0, so a fixed-bed or dike run with IWTRAN = 1 or
  IPOND = 1 gets infiltration on with a NaN seepage rate. CSHORE.jl reads INFILT only when IPROFL = 1 and keeps it
  off otherwise.
- Calm windows (Hrms = 0 at the seaward boundary): cshore.f stops the wave march at JR = 1 and writes NaN
  velocities. CSHORE.jl raises Hrms to 1e-5 m, so the outputs stay finite; the bed agrees to about 1e-8 m.
"""
function read_infile(path::AbstractString; strict::Bool=true,
                     extensions::Union{Nothing,Dict}=nothing,
                     mode::Union{Nothing,Symbol}=nothing,
                     fortran::Union{Nothing,Bool}=nothing,
                     meta::Union{Nothing,Dict{Symbol,Any}}=nothing)
    isfile(path) || throw(ArgumentError("read_infile: file not found: $path"))
    if fortran !== nothing
        m = fortran ? :cshore_f : :extended
        (mode === nothing || mode === m) || throw(ArgumentError(
            "read_infile: fortran = $fortran and mode = $(repr(mode)) contradict each other (fortran = true is mode = :cshore_f)"))
        mode = m
    end
    mode = _check_mode(something(mode, :cshore_f))
    fortran = mode === :cshore_f
    t = _tokenize_infile(path)

    iline = _next_int(t)
    iqydy = iline > 2 ? _next_int(t) : 0

    iprofl, ismooth = _next_iprofl(t)
    iprofl == 1 || (iqydy = 0)
    isedav = iprofl == 1 ? _next_int(t) : 0

    iperm = _next_int(t)
    (isedav == 2 && iperm == 0) && _input_stop("ISEDAV=2 requires IPERM=1 (INPUT 1533)")
    iover = iprofl == 2 ? (_next_int(t); 1) : _next_int(t)
    iwtran = iover == 1 ? _next_int(t) : 0
    ipond  = (iover == 1 && iwtran == 0) ? _next_int(t) : 0
    infilt = (iover == 1 && iperm == 0 && iprofl == 1) ? _next_int(t) : 0

    iwcint = _next_int(t)
    iroll  = _next_int(t)
    iwind  = _next_int(t)
    itide  = _next_int(t)
    iveg   = _next_int(t)

    idiss = iveg == 3 ? _next_int(t) : 0
    ifv   = iveg == 3 ? _next_int(t) : 0

    iclay = (abs(isedav) == 1 && iperm == 0 && iveg == 0) ? _next_int(t) : 0

    dx    = _next_float(t)
    gamma = _next_float(t)

    d50_mm = 0.3; wf = 0.0381; sg = 2.65
    effb = 0.005; efff = 0.01; slp = 0.2; slpot = 0.1
    tanphi = 0.63; blp = 0.002
    rwh = 0.0
    if iprofl == 1
        d50_mm, wf, sg = _next_floats(t, 3)
        if iover == 1
            effb, efff, slp, slpot = _next_floats(t, 4)
        else
            effb, efff, slp = _next_floats(t, 3)
        end
        tanphi, blp = _next_floats(t, 2)
        efff < effb && _input_stop("EFFF = $efff < EFFB = $effb: the suspension efficiency due to " *
            "bottom friction must be ≥ the one due to wave breaking (INPUT 1723)")
    end
    if iover == 1
        rwh = _next_float(t)
    end
    snp_in = 0.4; sdp_in = 0.02; cstabn_in = NaN
    if iperm == 1
        snp_in, sdp_in, cstabn_in = _next_floats(t, 3)
        (iprofl == 1 && isedav == 0 && !fortran) && @warn "read_infile: IPERM=1, IPROFL=1, ISEDAV=0 is cshore.f's stone-on-sand transport (ISTSAN), available in the default mode, read_infile(...; mode = :cshore_f) (Structures.stone_on_sand); this run moves sand over a porous layer instead." maxlog=1
    end
    deeb_in = 0.005; deef_in = 0.005
    if iprofl == 2 || iclay == 1
        deeb_in, deef_in = _next_floats(t, 2)
    end

    ilab  = _next_int(t)
    nwave = _next_int(t)
    nsurg = _next_int(t)

    local timebc::Vector{Float64}
    local tpbc::Vector{Float64}
    local hrmsbc::Vector{Float64}
    local wangbc::Vector{Float64}
    local wsetbc::Vector{Float64}
    local swlbc::Vector{Float64}
    lab_t_end = nothing
    tsurg_read = Float64[]; swl_read = Float64[]
    vfmin = Float64[]; vfmax = Float64[]; vfnum = Float64[]; nmeasspec = 0

    if ilab == 1
        n = nwave
        timebc = Vector{Float64}(undef, n)
        tpbc   = Vector{Float64}(undef, n)
        hrmsbc = Vector{Float64}(undef, n)
        wsetbc = Vector{Float64}(undef, n)
        swlbc  = Vector{Float64}(undef, n)
        wangbc = Vector{Float64}(undef, n)
        for i in 1:n
            r = _next_values(t, iveg == 3 && idiss >= 2 ? 9 : 6)
            timebc[i], tpbc[i], hrmsbc[i], wsetbc[i], swlbc[i], wangbc[i] = parse.(Float64, r[1:6])
            if iveg == 3 && idiss == 2
                push!(vfmin, parse(Float64, r[7])); push!(vfmax, parse(Float64, r[8])); push!(vfnum, parse(Float64, r[9]))
            elseif iveg == 3 && idiss == 3
                push!(vfmin, parse(Float64, r[7])); push!(vfmax, parse(Float64, r[8])); nmeasspec = parse(Int, r[9])
            end
        end
        lab_t_end = timebc[n]
        timebc = vcat(0.0, timebc[1:n-1])
    else
        n = nwave + 1
        timebc = Vector{Float64}(undef, n)
        tpbc   = Vector{Float64}(undef, n)
        hrmsbc = Vector{Float64}(undef, n)
        wangbc = Vector{Float64}(undef, n)
        for i in 1:n
            r = _next_floats(t, iveg == 3 && idiss == 2 ? 7 : 4)
            timebc[i], tpbc[i], hrmsbc[i], wangbc[i] = r[1:4]
            if iveg == 3 && idiss == 2
                push!(vfmin, r[5]); push!(vfmax, r[6]); push!(vfnum, r[7])
            end
        end
        nsurg_total = nsurg + 1
        tsurg = Vector{Float64}(undef, nsurg_total)
        swlraw = Vector{Float64}(undef, nsurg_total)
        for i in 1:nsurg_total
            tsurg[i], swlraw[i] = _next_floats(t, 2)
        end
        tsurg_read = tsurg; swl_read = swlraw
        (timebc[1] != 0.0 || tsurg[1] != 0.0) &&
            _input_stop("the start time of the offshore wave conditions and water level is not zero (INPUT 1883)")
        timebc[end] != tsurg[end] &&
            _input_stop("the durations of the offshore wave conditions and water level are not the same (INPUT 1890)")
        twave = timebc
        timebc = nsurg >= nwave ? copy(tsurg) : copy(twave)
        tpbc, hrmsbc, wangbc = (interp1.(Ref(twave), Ref(v), timebc) for v in (tpbc, hrmsbc, wangbc))
        swlbc = interp1.(Ref(tsurg), Ref(swlraw), timebc)
        isempty(vfmin) || ((vfmin, vfmax, vfnum) = (interp1.(Ref(twave), Ref(v), timebc) for v in (vfmin, vfmax, vfnum)))
        wsetbc = zeros(length(timebc))
    end

    nbinp_vec = zeros(Int, iline)
    npinp_vec = zeros(Int, iline)
    yline_vec = zeros(Float64, iline)
    agline_vec = zeros(Float64, iline)

    xbinp_cols = [Float64[] for _ in 1:iline]
    zbinp_cols = [Float64[] for _ in 1:iline]
    fbinp_cols = [Float64[] for _ in 1:iline]
    wm_cols    = [Float64[] for _ in 1:iline]
    xpinp_cols = [Float64[] for _ in 1:iline]
    zpinp_cols = [Float64[] for _ in 1:iline]
    rcinp_cols = [Float64[] for _ in 1:iline]
    fcinp_cols = [Float64[] for _ in 1:iline]
    gd_cols = [Float64[] for _ in 1:iline]; gr_cols = [Float64[] for _ in 1:iline]; grd_cols = [Float64[] for _ in 1:iline]

    vegcd_val  = 1.0
    vegcdm_val = 1.0
    vegn_cols  = [Float64[] for _ in 1:iline]
    vegrd_cols = [Float64[] for _ in 1:iline]
    vegb_cols  = [Float64[] for _ in 1:iline]
    vegd_cols  = [Float64[] for _ in 1:iline]
    vegh_cols  = [Float64[] for _ in 1:iline]

    for l in 1:iline
        if iline > 1
            yline_vec[l], agline_vec[l] = _next_floats(t, 2)
        end
        nb = _next_int(t)
        nbinp_vec[l] = nb
        if iperm == 1 || abs(isedav) ≥ 1
            npinp_vec[l] = _next_int(t)
        end

        xbinp_cols[l] = Vector{Float64}(undef, nb)
        zbinp_cols[l] = Vector{Float64}(undef, nb)
        fbinp_cols[l] = Vector{Float64}(undef, nb)
        wm_cols[l] = zeros(nb)
        xbinp_cols[l][1], zbinp_cols[l][1] = 0.0, _next_floats(t, 2)[2]
        for j in 2:nb
            r = _next_floats(t, abs(isedav) > 1 ? 4 : 3)
            xbinp_cols[l][j], zbinp_cols[l][j], fbinp_cols[l][j-1] = r[1:3]
            abs(isedav) > 1 && (wm_cols[l][j-1] = r[4])
        end
        ang1 = ilab == 1 || length(wangbc) < 2 ? wangbc[1] : 0.5 * (wangbc[1] + wangbc[2])
        if ang1 != (iline > 1 ? agline_vec[l] : 0.0) || iveg == 1 || iveg == 2
            for j in 1:(nb - 1)
                fbinp_cols[l][j] <= 0.0 && _input_stop("bottom friction FBINP = $(fbinp_cols[l][j]) for segment $j, line $l: " *
                    "obliquely incident waves or a vegetated zone need positive friction (INPUT 2008)")
            end
        end
        fbinp_cols[l][nb] = fbinp_cols[l][nb-1]
        nb > 1 && (wm_cols[l][nb] = wm_cols[l][nb-1])
        if fortran
            for j in 2:nb
                zbinp_cols[l][j] == zbinp_cols[l][j-1] && (zbinp_cols[l][j-1] -= 1e-4)
            end
            r = xbinp_cols[l][nb] / dx
            r - round(r, RoundNearestTiesAway) < 1e-5 && (xbinp_cols[l][nb] += 1e-4)
        end

        if iperm == 1 || abs(isedav) ≥ 1
            np_l = npinp_vec[l]
            xpinp_cols[l] = Vector{Float64}(undef, np_l)
            zpinp_cols[l] = Vector{Float64}(undef, np_l)
            xpinp_cols[l][1] = 0.0
            zpinp_cols[l][1] = zbinp_cols[l][1]
            for j in 2:np_l
                r = _next_floats(t, iclay == 1 ? 4 : 2)
                xpinp_cols[l][j], zpinp_cols[l][j] = r[1:2]
                iclay == 1 && (push!(rcinp_cols[l], r[3]); push!(fcinp_cols[l], r[4]))
            end
            if np_l >= 1 && xpinp_cols[l][np_l] < xbinp_cols[l][nb]
                xpinp_cols[l][np_l] = xbinp_cols[l][nb]
            end
        end

        if iveg >= 1
            vegcd_val  = _next_float(t)
            if iveg == 3
                vegcdm_val = _next_float(t)
            end
            has4 = (iveg == 1 || iveg == 3)
            vegn_l = Vector{Float64}(undef, nb)
            vegb_l = Vector{Float64}(undef, nb)
            vegd_l = Vector{Float64}(undef, nb)
            vegh_l = Vector{Float64}(undef, nb)
            vegrd_l = zeros(nb)
            for j in 1:(nb-1)
                r = _next_floats(t, has4 ? 4 : 3)
                vegn_l[j], vegb_l[j], vegd_l[j] = r[1:3]
                vegrd_l[j] = has4 ? r[4] : 0.0
                vegh_l[j] = vegd_l[j]
                vegcd_val * vegn_l[j] * vegb_l[j] / fbinp_cols[l][j] < 0.0 && _input_stop(
                    "vegetation input VEGINP < 0 for segment $j, line $l: Cd, N and B must be ≥ 0 (INPUT 2071)")
            end
            vegn_l[nb] = vegn_l[nb-1]
            vegb_l[nb] = vegb_l[nb-1]
            vegd_l[nb] = vegd_l[nb-1]
            vegh_l[nb] = vegh_l[nb-1]
            vegrd_l[nb] = vegrd_l[nb-1]
            vegrd_cols[l] = vegrd_l
            vegn_cols[l] = vegn_l
            vegb_cols[l] = vegb_l
            vegd_cols[l] = vegd_l
            vegh_cols[l] = vegh_l
        end

        if iprofl == 2
            gd = zeros(nb); gr = zeros(nb); grd = zeros(nb)
            for j in 1:(nb - 1)
                gd[j], gr[j], grd[j] = _next_floats(t, 3)
                gd[j] < 0.0 && (gd[j] = 0.0)
                grd[j] <= 0.01 && (grd[j] = 0.01)
                gd[j] == 0.0 && (gr[j] = grd[j])
                (gd[j] > 0.0 && gr[j] <= grd[j]) && (gr[j] = grd[j] + 0.01)
            end
            gd[nb] = gd[nb - 1]; gr[nb] = gr[nb - 1]; grd[nb] = grd[nb - 1]
            gd_cols[l] = gd; gr_cols[l] = gr; grd_cols[l] = grd
        end
    end

    w10_arr     = Float64[]
    wangle_arr  = Float64[]
    windcd_arr  = Float64[]
    if iwind == 1
        nwind = _next_int(t)
        twind = Vector{Float64}(undef, nwind + 1)
        wr    = Vector{Float64}(undef, nwind + 1)
        wa    = Vector{Float64}(undef, nwind + 1)
        for i in 1:(nwind + 1)
            twind[i], wr[i], wa[i] = _next_floats(t, 3)
        end
        twind[1] != 0.0 && _input_stop("the start time of the wind data is not zero (INPUT 2127)")
        twind[end] != (ilab == 1 ? lab_t_end : timebc[end]) &&
            _input_stop("the end time of the wind data is not the end time of the wave data (INPUT 2133)")
        w10_arr    = _series_at(twind, wr, timebc, lab_t_end)
        wangle_arr = _series_at(twind, fortran ? wa : _unwrap_deg(wa), timebc, lab_t_end)
    end

    iswlsl = 0
    swland_e = nothing
    if iwtran == 1
        iswlsl_peek = _peek_int(t)
        if iswlsl_peek !== nothing && iswlsl_peek in (0, 1, 2)
            iswlsl = _next_int(t)
            if iswlsl == 1
                nslan = _next_int(t)
                tsland = Vector{Float64}(undef, nslan + 1); slanin = Vector{Float64}(undef, nslan + 1)
                for i in 1:(nslan + 1)
                    tsland[i], slanin[i] = _next_floats(t, 2)
                end
                tsland[1] != 0.0 && _input_stop("the start time of the landward SWL is not zero (INPUT 2194)")
                tsland[end] != (ilab == 1 ? lab_t_end : timebc[end]) &&
                    _input_stop("the end time of the landward SWL is not the end time of the wave data (INPUT 2200)")
                swland_e = _series_at(tsland, slanin, timebc, lab_t_end)
            end
        end
    end

    tidal_in = nothing
    if itide == 1
        ntide = _next_int(t)
        ttide = Vector{Float64}(undef, ntide + 1); dedy = Vector{Float64}(undef, ntide + 1)
        for i in 1:(ntide + 1)
            ttide[i], dedy[i] = _next_floats(t, 2)
        end
        ttide[1] != 0.0 && _input_stop("the start time of the tide data is not zero (INPUT 2228)")
        ttide[end] != (ilab == 1 ? lab_t_end : timebc[end]) &&
            _input_stop("the end time of the tide data is not the end time of the wave data (INPUT 2234)")
        detady_e = _series_at(ttide, dedy, timebc, lab_t_end)
        dswldt_e = if ilab == 0
            ns = length(tsurg_read) - 1
            dsdt = [i <= ns ? (swl_read[i + 1] - swl_read[i]) / (tsurg_read[i + 1] - tsurg_read[i]) : 0.0 for i in 1:(ns + 1)]
            ns >= 1 && (dsdt[ns + 1] = dsdt[ns])
            [interp1(tsurg_read, dsdt, tb) for tb in timebc]
        else
            Float64[]
        end
        tidal_in = TidalInput(time = copy(timebc), detady = detady_e, dswldt = dswldt_e)
    end

    max_nb = maximum(nbinp_vec)
    xbinp = zeros(Float64, max_nb, iline)
    zbinp = zeros(Float64, max_nb, iline)
    fbinp = zeros(Float64, max_nb, iline)
    for l in 1:iline
        nb = nbinp_vec[l]
        xbinp[1:nb, l] = xbinp_cols[l]
        zbinp[1:nb, l] = zbinp_cols[l]
        fbinp[1:nb, l] = fbinp_cols[l]
    end

    vegetation_in = if iveg >= 1
        vegn_mat = zeros(Float64, max_nb, iline)
        vegb_mat = zeros(Float64, max_nb, iline)
        vegd_mat = zeros(Float64, max_nb, iline)
        vegh_mat = zeros(Float64, max_nb, iline)
        vegrd_mat = zeros(Float64, max_nb, iline)
        vegfb_mat = zeros(Float64, max_nb, iline)
        for l in 1:iline
            nb = nbinp_vec[l]
            vegn_mat[1:nb, l] = vegn_cols[l]
            vegb_mat[1:nb, l] = vegb_cols[l]
            vegd_mat[1:nb, l] = vegd_cols[l]
            vegh_mat[1:nb, l] = vegh_cols[l]
            vegrd_mat[1:nb, l] = vegrd_cols[l]
            for j in 1:nb
                fb2 = max(fbinp[j, l], 1e-12)
                vegfb_mat[j, l] = vegcd_val * vegn_mat[j, l] * vegb_mat[j, l] / fb2
            end
        end
        so, ss, sk = (iveg == 3 && idiss == 3) ? _read_measured_spectrum(path, nmeasspec, ilab) : (Float64[], Float64[], Float64[])
        VegetationInput(; vegcd=vegcd_val, vegcdm=vegcdm_val,
                          vegn=vegn_mat, vegb=vegb_mat,
                          vegd=vegd_mat, vegh=vegh_mat, vegrd=vegrd_mat,
                          vegfb=vegfb_mat, freqmin = vfmin, freqmax = vfmax, freqnum = vfnum,
                          spec_omega = so, spec_se = ss, spec_k = sk)
    else
        nothing
    end

    zhinp_mat = zeros(0, 0)
    if (iperm == 1 || abs(isedav) >= 1) && any(!isempty, zpinp_cols)
        nb_max = maximum(nbinp_vec)
        zhinp_mat = fill(-Inf, nb_max, iline)
        for l in 1:iline
            isempty(zpinp_cols[l]) && continue
            for i in 1:nbinp_vec[l]
                zhinp_mat[i, l] = interp1(xpinp_cols[l], zpinp_cols[l], xbinp[i, l])
            end
        end
    end

    wall_line(l) = (iperm == 1 || abs(isedav) >= 1) && length(zpinp_cols[l]) >= 2 &&
        (zpinp_cols[l][end] - zpinp_cols[l][end - 1]) /
        (xpinp_cols[l][end] - xpinp_cols[l][end - 1]) > tanphi
    ivwall_rule = any(wall_line, 1:iline)
    if iline > 1 && ivwall_rule
        l = findfirst(wall_line, 1:iline)
        throw(ArgumentError("read_infile: the last segment of line $l's hard bottom is steeper than TANPHI = $tanphi, " *
            "which cshore.f treats as a vertical wall at the landward end (IVWALL); multi-line runs (ILINE > 1) do not support walls"))
    end

    bathy = BathyInput(
        xbinp=xbinp, zbinp=zbinp, fbinp=fbinp, zhinp=zhinp_mat,
        nbinp=nbinp_vec,
        xs=[xbinp[1, l] for l in 1:iline],
        yline=iline > 1 ? yline_vec : Float64[],
        dyline=Float64[],
        agline=iline > 1 ? agline_vec : zeros(iline),
    )


    iangle_derived = 0
    if !isempty(wangbc)
        agl_ref = iline > 1 ? agline_vec : zeros(iline)
        for l in 1:iline, wa in wangbc
            if abs(wa - agl_ref[l]) > 1e-10
                iangle_derived = 1
                break
            end
            iangle_derived == 1 && break
        end
    end

    bedlm_derived = isedav == -1 ? 0.0 : 1.0
    sed = SedimentConfig(
        bedlm=bedlm_derived,
        d50=d50_mm * 1e-3,
        wf=(iprofl == 1 ? wf : nothing),
        sg=sg,
        sporo1=0.6,
        shield=0.05,
        blp=blp,
        tanphi=tanphi,
        effb=effb,
        efff=efff,
        slp=slp,
        slpot=slpot,
    )
    ext = extensions === nothing ? Dict() : extensions
    multifraction = get(ext, :multifraction, MultifractionConfig(grain_sizes = [d50_mm * 1e-3]))
    aeolian       = get(ext, :aeolian,       nothing)
    thermal       = get(ext, :thermal,       nothing)
    slopes_ext    = get(ext, :slopes, SlopeRelaxationConfig())
    tidal_ext     = get(ext, :tidal,         tidal_in)
    current_ext   = get(ext, :current,       nothing)
    vegetation_ext = get(ext, :vegetation,   nothing)
    max_nb_all = maximum(nbinp_vec)
    porous_in = nothing
    if iperm == 1 && any(!isempty, xpinp_cols)
        npv = [length(c) for c in xpinp_cols]; npm = maximum(npv)
        xp = zeros(npm, iline); zp = zeros(npm, iline)
        for l in 1:iline
            xp[1:npv[l], l] = xpinp_cols[l]; zp[1:npv[l], l] = zpinp_cols[l]
            npv[l] < npm && (xp[npv[l]+1:end, l] .= xp[npv[l], l]; zp[npv[l]+1:end, l] .= zp[npv[l], l])
        end
        porous_in = PorousInput(xpinp = xp, zpinp = zp, npinp = npv, snp = snp_in, sdp = sdp_in,
                                cstabn = (iprofl == 1 && isedav != 0) ? cstabn_in : NaN)
    end
    clay_in = nothing
    if iclay == 1
        npm = maximum(length.(xpinp_cols))
        rc = zeros(npm, iline); fc = zeros(npm, iline); xpc = zeros(npm, iline)
        for l in 1:iline
            n = length(xpinp_cols[l])
            rcl = vcat(rcinp_cols[l][1], rcinp_cols[l]); fcl = vcat(fcinp_cols[l][1], fcinp_cols[l])
            rc[1:n, l] = rcl[1:n]; fc[1:n, l] = fcl[1:n]; xpc[1:n, l] = xpinp_cols[l]
            n < npm && (xpc[n+1:end, l] .= xpc[n, l]; rc[n+1:end, l] .= rc[n, l]; fc[n+1:end, l] .= fc[n, l])
        end
        clay_in = ClayInput(deeb = deeb_in, deef = deef_in, rcinp = rc, fcinp = fc, xpinp = xpc)
    end
    dike_in = nothing
    if iprofl == 2
        gdm = zeros(max_nb_all, iline); grm = zeros(max_nb_all, iline); grdm = zeros(max_nb_all, iline)
        for l in 1:iline
            n = length(gd_cols[l]); gdm[1:n, l] = gd_cols[l]; grm[1:n, l] = gr_cols[l]; grdm[1:n, l] = grd_cols[l]
        end
        dike_in = DikeErosionInput(deeb = deeb_in, deef = deef_in, gdinp = gdm, grinp = grm, grdinp = grdm)
    end
    porous_ext    = get(ext, :porous,        porous_in)
    nb = nbinp_vec[1]
    opt = OptionFlags(
        iprofl=iprofl, iangle=iangle_derived, iroll=iroll, iwind=iwind,
        iperm=(porous_ext !== nothing ? 1 : iperm),
        iover=iover, iwcint=iwcint, isedav=isedav, iwtran=iwtran,
        ivwall=(ivwall_rule ? [1] : Int[]), ilab=ilab, infilt=infilt, ipond=ipond,
        itide=(tidal_ext !== nothing ? 1 : itide),
        iline=1, iqydy=iqydy, iveg=iveg, iclay=iclay, ismooth=ismooth,
        idiss=idiss, ifv=ifv, iweibull=0,
        iaeolian=(aeolian !== nothing ? 1 : 0),
        icurrent=(current_ext !== nothing ? 1 : 0),
    )
    cfg = _construct(_flat_to_categories(;
        wire_mesh = isedav == 2 ? wm_cols[1][1:nb] : nothing,
        floor_transport_limit = isedav == -1,
        dx=dx, bathymetry_x=xbinp[1:nb, 1], bathymetry_z=zbinp[1:nb, 1],
        friction=fbinp[1:nb, 1],
        hardbottom_z=size(zhinp_mat, 1) >= nb ? zhinp_mat[1:nb, 1] : nothing,
        timebc=timebc, tpbc=tpbc, hrmsbc=hrmsbc, swlbc=swlbc, wangbc=wangbc,
        wsetbc=(ilab == 1 ? wsetbc : nothing),
        t_end=lab_t_end,
        w10=isempty(w10_arr) ? nothing : w10_arr,
        wangle=isempty(wangle_arr) ? nothing : wangle_arr,
        windcd=isempty(windcd_arr) ? nothing : windcd_arr,
        options=opt, sediment=sed, multifraction=multifraction, gamma=gamma,
        aeolian=aeolian, thermal=thermal, slopes=slopes_ext,
        tidal=tidal_ext, current=current_ext,
        vegetation=vegetation_ext !== nothing ? vegetation_ext : vegetation_in,
        porous=porous_ext, rwh=rwh, iswlsl=iswlsl, swland=swland_e,
        clay=get(ext, :clay, clay_in), dike=get(ext, :dike, dike_in),
        allow_unbounded=true,
    ); zero_friction_ok = fortran)
    if iline > 1
        hb = size(zhinp_mat, 1) > 0
        lines = [CrossShoreLine(x = xbinp[1:nbinp_vec[l], l], z = zbinp[1:nbinp_vec[l], l],
                                friction = fbinp[1:nbinp_vec[l], l],
                                hardbottom_z = hb ? zhinp_mat[1:nbinp_vec[l], l] : nothing,
                                y = yline_vec[l], angle = agline_vec[l]) for l in 1:iline]
        u = cfg.user
        cfg = _construct(_rebuild(u; initial = _rebuild(u.initial; lines = lines)); zero_friction_ok = fortran)
    end
    if iperm == 1 && iprofl == 1 && isedav != 0
        u = cfg.user
        cfg = _construct(_rebuild(u; bed = _rebuild(u.bed; transport = _rebuild(u.bed.transport; igmild = :fortran))); zero_friction_ok = fortran)
    end
    validate(cfg)
    m = Dict{Symbol,Any}(:header => copy(t.header), :xpinp => deepcopy(xpinp_cols), :zpinp => deepcopy(zpinp_cols),
                         :cstabn => cstabn_in)
    iwind == 1 && (m[:nwind] = nwind)
    meta === nothing || merge!(meta, deepcopy(m))
    fortran && _require_cshore_f(cfg.user; who = "read_infile($path)")
    u = fortran ? fortran_equivalent(cfg.user) : cfg.user
    (fortran && ismooth == 0) && (u = _rebuild(u; initial = _rebuild(u.initial; smooth_bottom = false)))
    iover == 0 && (u = _rebuild(u; solver = _rebuild(u.solver; swash_zone = false)))
    if fortran && iprofl == 1 && iperm == 1 && isedav == 0 && u.structures !== nothing
        u = _rebuild(u; structures = _rebuild(u.structures; stone_on_sand = true, cpston = 1.0))
    end
    if fortran && size(zhinp_mat, 1) > 0 && all(!isempty, zpinp_cols)
        ic = u.initial
        ls = [_rebuild(Li; hardbottom_x = xpinp_cols[l], hardbottom_z = zpinp_cols[l]) for (l, Li) in enumerate(ic.lines)]
        u = _rebuild(u; initial = _rebuild(ic; hardbottom_x = xpinp_cols[1], hardbottom_z = zpinp_cols[1], lines = ls))
    end
    return _with(u === cfg.user ? cfg : _construct(u); fortran_meta = m)
end

