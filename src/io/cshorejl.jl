# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
io/cshorejl.jl — Native CSHORE.jl TOML input format.

Reads a `.cshore` TOML file and builds a `CshoreConfig`. This format enables
all CSHORE.jl capabilities that neither the FORTRAN .infile nor XBeach
params.txt can express: spatial grain-size distributions, aeolian transport,
thermal/permafrost, current forcing, etc.

External file paths in the TOML are resolved relative to the `.cshore` file's
directory. CSV files use standard headers (column names on first row).

## Minimal example
```toml
[grid]
dx = 1.0

[bathymetry]
file = "bathy.csv"     # columns: x, z  (optionally: x, z, friction)

[boundary]
bc_file = "waves.csv"  # columns: time, hrms, tp, swl  (wangle optional)

[sediment]
d50 = 3e-4
```

## Full reference — see docs for field descriptions
==============================================================================#

using TOML

"""
    read_cshorejl(path::AbstractString) -> CshoreConfig

Parse a CSHORE.jl native `.cshore` TOML file and return a validated `CshoreConfig`.

All file references inside the TOML are resolved relative to the directory
containing `path`.

# Example
```julia
cfg = read_cshorejl("runs/storm/storm.cshore")
state = run_simulation!(cfg; outfile="storm_out.nc")
```
"""
function read_cshorejl(path::AbstractString)
    isfile(path) || throw(ArgumentError("read_cshorejl: file not found: $path"))
    d = TOML.parsefile(path)
    base = dirname(abspath(path))

    # ── [options] ──────────────────────────────────────────────────────────
    opt_d  = get(d, "options", Dict())
    options = _build_option_flags(opt_d)

    # ── [grid] ─────────────────────────────────────────────────────────────
    grid_d = get(d, "grid", Dict())
    dx = Float64(_req(grid_d, "dx", "grid.dx"))
    # Telescoping (non-uniform) grid: refinement window + transition ramp.
    # dx stays the coarse/background spacing; dx_fine = 0 keeps the uniform grid.
    dx_fine           = Float64(get(grid_d, "dx_fine", 0.0))
    refine_x0         = Float64(get(grid_d, "refine_x0", NaN))
    refine_x1         = Float64(get(grid_d, "refine_x1", NaN))
    transition_length = Float64(get(grid_d, "transition_length", 50.0))

    # ── [bathymetry] ───────────────────────────────────────────────────────
    bathy_d = get(d, "bathymetry", Dict())
    x_bathy, z_bathy, friction_vec = _load_bathymetry(bathy_d, base)
    friction_scalar = get(bathy_d, "friction", nothing)
    friction_arg = if friction_scalar !== nothing && friction_vec === nothing
        Float64(friction_scalar)
    elseif friction_vec !== nothing
        friction_vec
    else
        0.002   # CSHORE default fw
    end

    # Hardbottom / porous layer bottom
    hb_file = get(bathy_d, "hardbottom_file", nothing)
    hardbottom_z = hb_file !== nothing ? _load_1col(joinpath(base, hb_file), "hardbottom_z") : nothing

    # ── [sediment] ─────────────────────────────────────────────────────────
    sed_d  = get(d, "sediment", Dict())
    sediment = _build_sediment_config(sed_d)

    # ── [multifraction] ────────────────────────────────────────────────────
    mf_d   = get(d, "multifraction", Dict())
    multifraction, fractions_spatial = _build_multifraction(mf_d, base, length(x_bathy))

    # ── [boundary] ─────────────────────────────────────────────────────────
    bc_d   = get(d, "boundary", Dict())
    timebc, hrmsbc, tpbc, swlbc, wangbc, w10, wangle, windcd =
        _load_boundary(bc_d, base)

    # ── [vegetation] ───────────────────────────────────────────────────────
    veg_d  = get(d, "vegetation", nothing)
    vegetation = veg_d !== nothing ? _load_vegetation(veg_d, base, x_bathy) : nothing

    # ── [porous] ───────────────────────────────────────────────────────────
    por_d  = get(d, "porous", nothing)
    porous = por_d !== nothing ? _load_porous(por_d, base, x_bathy) : nothing

    # ── [thermal] ──────────────────────────────────────────────────────────
    therm_d = get(d, "thermal", nothing)
    thermal, thermal_bc = nothing, nothing
    if therm_d !== nothing && Bool(get(therm_d, "enabled", get(therm_d, "active", true)))
        thermal    = _build_thermal_config(therm_d)
        thermal_bc = _load_thermal_bc(therm_d, base, timebc)
    end

    # ── [aeolian] ──────────────────────────────────────────────────────────
    aeol_d  = get(d, "aeolian", nothing)
    aeolian = nothing
    if aeol_d !== nothing && Bool(get(aeol_d, "enabled", get(aeol_d, "active", true)))
        aeolian = _build_aeolian_config(aeol_d)
        if options.iaeolian == 0
            options = OptionFlags(; (f => getfield(options, f) for f in fieldnames(OptionFlags) if f != :iaeolian)...,
                                    iaeolian=1)
        end
    end

    # ── [diffusion] ────────────────────────────────────────────────────────
    diff_d   = get(d, "diffusion", nothing)
    diffusion = diff_d !== nothing && Bool(get(diff_d, "enabled", get(diff_d, "active", true))) ?
                _build_diffusion_config(diff_d) : nothing

    # ── [tidal] ────────────────────────────────────────────────────────────
    tide_d  = get(d, "tidal", nothing)
    tidal   = tide_d !== nothing ? _load_tidal_input(tide_d, base) : nothing

    # ── [current] ──────────────────────────────────────────────────────────
    curr_d  = get(d, "current", nothing)
    current = curr_d !== nothing ? _load_current_input(curr_d, base) : nothing

    # ── [overtopping] ──────────────────────────────────────────────────────
    ot_d  = get(d, "overtopping", Dict())
    rcrest = get(ot_d, "rcrest", NaN)

    # ── [face_reflect] — wave reflection at steep faces ────────────────────
    fr_d = get(d, "face_reflect", nothing)
    face_reflect = fr_d !== nothing && Bool(get(fr_d, "enabled", get(fr_d, "active", true))) ?
        FaceReflectConfig(; _overlay_struct_kwargs(FaceReflectConfig, fr_d;
                              reserved=["active", "enabled"])...) : nothing

    # ── [swash_patch] — dynamic nested swash patch ──────────────────────────
    sp_d = get(d, "swash_patch", nothing)
    swash_patch = sp_d !== nothing && Bool(get(sp_d, "enabled", get(sp_d, "active", true))) ?
        SwashPatchConfig(; _overlay_struct_kwargs(SwashPatchConfig, sp_d;
                              reserved=["active", "enabled"])...) : nothing

    # ── [wave_nonlinearity] — skewness/asymmetry (non-deprecated path) ──────
    wnl_d = get(d, "wave_nonlinearity", nothing)
    wave_nonlin = wnl_d !== nothing && Bool(get(wnl_d, "enabled", get(wnl_d, "active", true))) ?
        WaveNonlinearityConfig(; _overlay_struct_kwargs(WaveNonlinearityConfig, wnl_d;
                                  reserved=["active", "enabled"])...) : nothing

    # ── [swash] — swash-zone extras ─────────────────────────────────────────
    swash_d = get(d, "swash", Dict())
    swash_taper_h = Float64(get(swash_d, "taper_h", get(d, "swash_taper_h", 0.0)))

    # ── [gamma] shorthand ──────────────────────────────────────────────────
    gamma_val       = Float64(get(d, "gamma", get(grid_d, "gamma", 0.78)))
    gamma_method    = Symbol(get(d, "gamma_method", "constant"))
    gamma_a         = Float64(get(d, "gamma_a", 0.76))
    gamma_b         = Float64(get(d, "gamma_b", 0.29))
    gamma_min       = Float64(get(d, "gamma_min", 0.35))
    gamma_max       = Float64(get(d, "gamma_max", 0.90))
    facSK           = Float64(get(d, "facSK", 1.0))
    facAS           = Float64(get(d, "facAS", 0.0))
    # ── [limiters] — rate/stability governors (preferred). Root-level
    # spellings (max_dzb_per_step, dzb_dt_control, min_substep_s,
    # morph_diffusion) remain accepted as deprecated aliases.
    lim_d           = get(d, "limiters", Dict())
    max_dzb         = Float64(get(lim_d, "dzb", get(d, "max_dzb_per_step", 0.1)))
    min_substep     = Float64(get(lim_d, "min_substep_s", get(d, "min_substep_s", 0.0)))
    dzb_dt_ctrl     = if haskey(lim_d, "dzb_mode")
        m = lim_d["dzb_mode"]
        m in ("dt", "clip") || error("limiters.dzb_mode must be \"dt\" or \"clip\", got \"$(m)\"")
        m == "dt"
    else
        Bool(get(d, "dzb_dt_control", true))
    end
    if !isempty(lim_d) &&
       (haskey(d, "max_dzb_per_step") || haskey(d, "dzb_dt_control") ||
        haskey(d, "min_substep_s") || haskey(d, "morph_diffusion"))
        @warn "read_cshorejl: root-level limiter keys are deprecated when a [limiters] section is present — the section wins." maxlog=1
    end
    scour_floor_root = Float64(get(lim_d, "scour_floor_z", get(d, "scour_floor_z", -Inf)))
    morph_diff       = Float64(get(lim_d, "morph_diffusion", get(d, "morph_diffusion", 0.0)))
    aval_window     = Bool(get(d, "avalanche_per_window", false))
    # ── Sediment scheme / seaward boundary ──────────────────────────────
    # Preferred: sediment_scheme = "conservative"|"original"
    #            seaward_sediment = "closed"|"open"
    # Deprecated: exact_mass (bool), mass_adjust (bool) — translated below.
    _sym(v, name) = begin
        sv = Symbol(String(v))
        sv
    end
    has_new = haskey(d, "sediment_scheme") || haskey(d, "seaward_sediment") ||
              haskey(lim_d, "sediment_scheme") || haskey(lim_d, "seaward_sediment")
    has_old = haskey(d, "exact_mass") || haskey(d, "mass_adjust") ||
              haskey(lim_d, "mass_adjust")
    if has_old && !has_new
        @warn "read_cshorejl: `exact_mass`/`mass_adjust` are deprecated — use " *
              "`sediment_scheme` (\"conservative\"|\"legacy\") and " *
              "`seaward_sediment` (\"closed\"|\"open\")." maxlog=1
    end
    _em = Bool(get(d, "exact_mass", false))
    _ma = Bool(get(lim_d, "mass_adjust", get(d, "mass_adjust", true)))
    sediment_scheme = Symbol(get(lim_d, "sediment_scheme",
                             get(d, "sediment_scheme",
                                 _em ? "conservative" : "original")))
    seaward_sediment = Symbol(get(lim_d, "seaward_sediment",
                              get(d, "seaward_sediment",
                                  (_em || _ma) ? "closed" : "open")))
    # accept the former spelling "legacy" as a deprecated alias
    if sediment_scheme === :legacy
        @warn "read_cshorejl: sediment_scheme=\"legacy\" renamed to \"original\"." maxlog=1
        sediment_scheme = :original
    end
    sediment_scheme in (:conservative, :original) ||
        throw(ArgumentError("sediment_scheme must be \"conservative\" or \"legacy\", got \"$(sediment_scheme)\""))
    seaward_sediment in (:closed, :open) ||
        throw(ArgumentError("seaward_sediment must be \"closed\" or \"open\", got \"$(seaward_sediment)\""))
    breaker_delay   = Float64(get(d, "breaker_delay",    0.0))

    # Apply spatial fractions if loaded
    mf_final = if !isempty(fractions_spatial)
        MultifractionConfig(;
            (f => getfield(multifraction, f) for f in fieldnames(MultifractionConfig)
             if f != :initial_fractions_spatial)...,
            initial_fractions_spatial=fractions_spatial,
        )
    else
        multifraction
    end

    build_config(;
        dx=dx,
        dx_fine=dx_fine,
        refine_x0=refine_x0,
        refine_x1=refine_x1,
        transition_length=transition_length,
        bathymetry_x=x_bathy,
        bathymetry_z=z_bathy,
        friction=friction_arg,
        hardbottom_z=hardbottom_z,
        timebc=timebc, hrmsbc=hrmsbc, tpbc=tpbc,
        swlbc=swlbc, wangbc=wangbc,
        w10=isempty(w10) ? nothing : w10,
        wangle=isempty(wangle) ? nothing : wangle,
        windcd=isempty(windcd) ? nothing : windcd,
        options=options,
        sediment=sediment,
        multifraction=mf_final,
        vegetation=vegetation,
        porous=porous,
        thermal=thermal,
        aeolian=aeolian,
        diffusion=diffusion,
        tidal=tidal,
        current=current,
        rcrest=Float64(rcrest),
        face_reflect=face_reflect,
        wave_nonlinearity=wave_nonlin,
        swash_patch=swash_patch,
        swash_taper_h=swash_taper_h,
        gamma=gamma_val, gamma_method=gamma_method,
        gamma_a=gamma_a, gamma_b=gamma_b,
        gamma_min=gamma_min, gamma_max=gamma_max,
        facSK=facSK, facAS=facAS,
        max_dzb_per_step=max_dzb,
        dzb_dt_control=dzb_dt_ctrl,
        min_substep_s=min_substep,
        scour_floor_z=scour_floor_root,
        morph_diffusion=morph_diff,
        avalanche_per_window=aval_window,
        sediment_scheme=sediment_scheme,
        seaward_sediment=seaward_sediment,
        breaker_delay=breaker_delay,
        T_air=thermal_bc !== nothing ? thermal_bc.T_air : nothing,
        T_water=thermal_bc !== nothing ? thermal_bc.T_water : nothing,
        thermal_time=thermal_bc !== nothing ? thermal_bc.time : nothing,
        snow_depth=thermal_bc !== nothing && !isempty(thermal_bc.snow_depth) ?
                   thermal_bc.snow_depth : nothing,
    )
end

# ── Generic parameter mapping ────────────────────────────────────────────────
# Any field of a config struct is settable from its TOML section by its own
# field name — no per-field reader maintenance. New struct fields become
# input-file parameters automatically. Unknown keys warn (typo protection,
# XBeach-style); section-specific keys (file references, aliases, "active")
# are declared `reserved` so they don't trigger warnings.

_coerce_field(::Type{Float64}, v) = Float64(v)
_coerce_field(::Type{Int}, v) = Int(v)
_coerce_field(::Type{Bool}, v) = v isa Bool ? v : (v == 1 || v == "true" || v == "1")
_coerce_field(::Type{Symbol}, v) = Symbol(v)
_coerce_field(::Type{Vector{Float64}}, v) = Float64.(v)
_coerce_field(::Type{T}, v) where {T} = v

"""
    _overlay_struct_kwargs(T, d; reserved=String[]) -> Dict{Symbol,Any}

Collect kwargs for config struct `T` from TOML section dict `d`: every key
matching a `fieldname(T)` is coerced to the field's type and passed through.
Keys in `reserved` are skipped silently (handled elsewhere); any other
non-matching key emits a warning.
"""
function _overlay_struct_kwargs(T::Type, d::Dict; reserved::Vector{String}=String[])
    kw = Dict{Symbol,Any}()
    fnames = fieldnames(T)
    for (k, v) in d
        k in reserved && continue
        s = Symbol(k)
        if s in fnames
            kw[s] = _coerce_field(fieldtype(T, s), v)
        else
            @warn "read_cshorejl [$(nameof(T))]: unknown parameter '$k' — ignored (check spelling)"
        end
    end
    return kw
end

# ── Option flags ────────────────────────────────────────────────────────────

function _build_option_flags(d::Dict)
    # All OptionFlags fields settable by name; struct defaults except the
    # reader's historical iprofl=1 / iline=1 / ismooth=1 baseline.
    kw = Dict{Symbol,Any}(:iprofl => 1, :iline => 1, :ismooth => 1)
    merge!(kw, _overlay_struct_kwargs(OptionFlags, d))
    OptionFlags(; kw...)
end

# ── Bathymetry ──────────────────────────────────────────────────────────────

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

function _read_bathy_csv(path::AbstractString)
    isfile(path) || throw(ArgumentError("bathymetry file not found: $path"))
    lines = filter(!isempty, strip.(readlines(path)))
    # Detect header
    header_line = lines[1]
    has_header = !all(c -> isdigit(c) || c in " \t.-+eE" , header_line)
    data_lines = has_header ? lines[2:end] : lines
    cols = _parse_csv_columns(data_lines)
    ncols = length(cols)
    ncols >= 2 || throw(ArgumentError("bathymetry file $path must have at least 2 columns (x, z)"))
    x  = Float64.(cols[1])
    z  = Float64.(cols[2])
    fw = ncols >= 3 ? Float64.(cols[3]) : nothing
    return x, z, fw
end

# ── Sediment ────────────────────────────────────────────────────────────────

function _build_sediment_config(d::Dict)
    _f(k, def) = Float64(get(d, k, def))
    make_sediment(;
        d50     = _f("d50",     0.3e-3),
        sg      = _f("sg",      2.65),
        sporo   = _f("porosity", 0.4),
        shield  = _f("shield",  0.05),
        blp     = _f("blp",     2e-3),
        tanphi  = _f("tanphi",  0.63),
        tanphi_dry = _f("tanphi_dry", 0.0),
        effb    = _f("effb",    0.005),
        efff    = _f("efff",    0.005),
        # Hardbottom BRF exponent (FORTRAN BEDLM). Previously had no TOML
        # surface at all despite being a documented tunable.
        bedlm   = _f("bedlm",   1.0),
        slp     = _f("slp",     0.2),
        slpot   = _f("slpot",   0.1),
        wf      = haskey(d, "wf") ? Float64(d["wf"]) : nothing,
    )
end

# ── Multifraction ───────────────────────────────────────────────────────────

function _build_multifraction(d::Dict, base::String, n_bathy::Int)
    isempty(d) && return MultifractionConfig(), zeros(0, 0)

    _f(k, def) = Float64(get(d, k, def))
    _i(k, def) = Int(get(d, k, def))
    _b(k, def) = Bool(get(d, k, def))

    gs_raw = get(d, "grain_sizes", nothing)
    grain_sizes = gs_raw !== nothing ? Float64.(gs_raw) : [_f("d50", 0.3e-3)]
    nf = length(grain_sizes)

    frac_raw = get(d, "initial_fractions", nothing)
    init_fracs = frac_raw !== nothing ? Float64.(frac_raw) :
                 fill(1.0/nf, nf)

    # Reader's historical defaults, then EVERY MultifractionConfig field is
    # settable by name (pickup_smoother, pickup_wetgate, smoothing passes, ...).
    kw = Dict{Symbol,Any}(
        :nlayers => 3, :layer_thickness => 0.1, :porosity => 0.4,
        :transport_formula => :original,
        :use_size_dependent_shields => true, :use_hiding_exposure => false,
        :n_face_flux_smooth => 3, :n_pickup_smooth => 10,
        :n_composition_smooth => 1)
    merge!(kw, _overlay_struct_kwargs(MultifractionConfig, d;
        reserved=["active", "enabled", "grain_sizes", "initial_fractions",
                  "fractions_file", "d50"]))
    kw[:grain_sizes] = grain_sizes
    kw[:initial_fractions] = init_fracs
    mf = MultifractionConfig(; kw...)

    # Spatial fractions: fractions_file = "fracs.csv"  (n_bathy × nf)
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
    lines = filter(!isempty, strip.(readlines(path)))
    has_header = !all(c -> isdigit(c) || c in " \t.-+eE", lines[1])
    data_lines = has_header ? lines[2:end] : lines
    cols = _parse_csv_columns(data_lines)
    length(cols) >= nf || throw(ArgumentError(
        "fractions_file $path has $(length(cols)) columns but nf=$nf fractions expected"))
    n = length(cols[1])
    mat = zeros(n, nf)
    for k in 1:nf
        mat[:, k] = Float64.(cols[k])
    end
    return mat
end

# ── Boundary conditions ─────────────────────────────────────────────────────

function _load_boundary(d::Dict, base::String)
    w10 = Float64[]; wangle = Float64[]; windcd = Float64[]

    if haskey(d, "bc_file")
        fp = joinpath(base, d["bc_file"])
        isfile(fp) || throw(ArgumentError("boundary.bc_file not found: $fp"))
        timebc, hrmsbc, tpbc, swlbc, wangbc = _read_bc_csv(fp)
    elseif haskey(d, "timebc")
        timebc  = Float64.(d["timebc"])
        hrmsbc  = Float64.(d["hrmsbc"])
        tpbc    = Float64.(d["tpbc"])
        swlbc   = haskey(d, "swlbc") ? Float64.(d["swlbc"]) : zeros(length(timebc))
        wangbc  = haskey(d, "wangbc") ? Float64.(d["wangbc"]) : zeros(length(timebc))
    else
        throw(ArgumentError("[boundary] requires either 'bc_file' or inline 'timebc'+'hrmsbc'+'tpbc' arrays"))
    end

    if haskey(d, "wind_file")
        fp = joinpath(base, d["wind_file"])
        isfile(fp) || throw(ArgumentError("boundary.wind_file not found: $fp"))
        w10, wangle, windcd = _read_wind_csv(fp)
    elseif haskey(d, "w10")
        w10     = Float64.(d["w10"])
        wangle  = haskey(d, "wangle") ? Float64.(d["wangle"]) : zeros(length(w10))
        windcd  = haskey(d, "windcd") ? Float64.(d["windcd"]) : fill(0.0015, length(w10))
    end

    return timebc, hrmsbc, tpbc, swlbc, wangbc, w10, wangle, windcd
end

function _read_bc_csv(path::AbstractString)
    lines = filter(!isempty, strip.(readlines(path)))
    has_header = !all(c -> isdigit(c) || c in " \t.-+eE", lines[1])
    header = has_header ? lowercase.(split(replace(lines[1], ","=>" "))) : nothing
    data_lines = has_header ? lines[2:end] : lines
    cols = _parse_csv_columns(data_lines)
    ncols = length(cols)
    ncols >= 3 || throw(ArgumentError("BC file $path must have at least 3 columns (time, hrms, tp)"))

    # Resolve columns by header name or position
    col_idx = _col_index(header, ncols)
    timebc = Float64.(cols[col_idx[:time]])
    hrmsbc = Float64.(cols[col_idx[:hrms]])
    tpbc   = Float64.(cols[col_idx[:tp]])
    swlbc  = ncols >= 4 && haskey(col_idx, :swl) ?
             Float64.(cols[col_idx[:swl]]) : zeros(length(timebc))
    wangbc = ncols >= 5 && haskey(col_idx, :wangle) ?
             Float64.(cols[col_idx[:wangle]]) : zeros(length(timebc))
    return timebc, hrmsbc, tpbc, swlbc, wangbc
end

function _col_index(header, ncols)
    d = Dict{Symbol,Int}()
    if header === nothing
        # positional: time hrms tp swl wangle
        d[:time] = 1; d[:hrms] = 2; d[:tp] = 3
        ncols >= 4 && (d[:swl] = 4)
        ncols >= 5 && (d[:wangle] = 5)
    else
        for (i, h) in enumerate(header)
            h = replace(h, ","=>"", " "=>"")
            if h in ("time", "t")           d[:time]   = i end
            if h in ("hrms", "hm0", "hs", "h") d[:hrms] = i end
            if h in ("tp", "period", "trep")   d[:tp]   = i end
            if h in ("swl", "eta", "zs")       d[:swl]  = i end
            if h in ("wangle", "angle", "dir") d[:wangle] = i end
        end
        haskey(d, :time) || (d[:time] = 1)
        haskey(d, :hrms) || (d[:hrms] = 2)
        haskey(d, :tp)   || (d[:tp]   = 3)
    end
    return d
end

function _read_wind_csv(path::AbstractString)
    lines = filter(!isempty, strip.(readlines(path)))
    has_header = !all(c -> isdigit(c) || c in " \t.-+eE", lines[1])
    data_lines = has_header ? lines[2:end] : lines
    cols = _parse_csv_columns(data_lines)
    ncols = length(cols)
    ncols >= 2 || throw(ArgumentError("wind file $path must have at least 2 columns (time, w10)"))
    # skip time column, read w10, wangle, windcd
    w10    = Float64.(cols[2])
    wangle = ncols >= 3 ? Float64.(cols[3]) : zeros(length(w10))
    windcd = ncols >= 4 ? Float64.(cols[4]) : fill(0.0015, length(w10))
    return w10, wangle, windcd
end

# ── Vegetation ──────────────────────────────────────────────────────────────

function _load_vegetation(d::Dict, base::String, x_bathy::Vector{Float64})
    vegcd  = Float64(get(d, "vegcd",  1.0))
    vegcdm = Float64(get(d, "vegcdm", 1.0))
    if haskey(d, "veg_file")
        fp = joinpath(base, d["veg_file"])
        isfile(fp) || throw(ArgumentError("vegetation.veg_file not found: $fp"))
        return _read_vegetation_file(fp, vegcd, vegcdm, x_bathy)
    else
        # Single-value vegetation over entire profile
        vegn_val = Float64(get(d, "vegn", 100.0))
        vegb_val = Float64(get(d, "vegb", 0.01))
        vegd_val = Float64(get(d, "vegd", 0.3))
        np = length(x_bathy)
        return VegetationInput(;
            vegcd=vegcd, vegcdm=vegcdm,
            vegn=fill(vegn_val, np, 1),
            vegb=fill(vegb_val, np, 1),
            vegd=fill(vegd_val, np, 1),
            vegh=fill(vegd_val, np, 1),
        )
    end
end

function _read_vegetation_file(path, vegcd, vegcdm, x_ref)
    lines = filter(!isempty, strip.(readlines(path)))
    has_header = !all(c -> isdigit(c) || c in " \t.-+eE", lines[1])
    data_lines = has_header ? lines[2:end] : lines
    cols = _parse_csv_columns(data_lines)
    ncols = length(cols)
    ncols >= 4 || throw(ArgumentError("veg_file $path must have at least 4 columns: x, vegn, vegb, vegd"))
    np = length(cols[1])
    vegn = reshape(Float64.(cols[2]), np, 1)
    vegb = reshape(Float64.(cols[3]), np, 1)
    vegd = reshape(Float64.(cols[4]), np, 1)
    vegh = ncols >= 5 ? reshape(Float64.(cols[5]), np, 1) : copy(vegd)
    return VegetationInput(; vegcd=vegcd, vegcdm=vegcdm,
                             vegn=vegn, vegb=vegb, vegd=vegd, vegh=vegh)
end

# ── Porous layer ─────────────────────────────────────────────────────────────

function _load_porous(d::Dict, base::String, x_bathy::Vector{Float64})
    porosity = Float64(get(d, "porosity", 0.4))
    dn50     = Float64(get(d, "stone_diameter", 0.02))
    if haskey(d, "porous_file")
        fp = joinpath(base, d["porous_file"])
        isfile(fp) || throw(ArgumentError("porous.porous_file not found: $fp"))
        lines = filter(!isempty, strip.(readlines(fp)))
        has_hdr = !all(c -> isdigit(c) || c in " \t.-+eE", lines[1])
        cols = _parse_csv_columns(has_hdr ? lines[2:end] : lines)
        length(cols) >= 2 || throw(ArgumentError("porous_file must have 2 columns: x, z_porous"))
        xp = Float64.(cols[1]); zp = Float64.(cols[2])
        return PorousInput(xp, zp; porosity=porosity, stone_diameter=dn50)
    else
        zp_uniform = Float64(get(d, "z_porous", -10.0))
        return PorousInput(x_bathy, fill(zp_uniform, length(x_bathy));
                           porosity=porosity, stone_diameter=dn50)
    end
end

# ── Thermal ──────────────────────────────────────────────────────────────────

function _build_thermal_config(d::Dict)
    # Back-compat: the former alt_slope_projection(bool)+alt_slope_factor_max
    # pair is now the single alt_lateral_max (max sec-θ factor; 1.0 = off).
    # Translate old keys so existing .cshore files keep working.
    if (haskey(d, "alt_slope_projection") || haskey(d, "alt_slope_factor_max")) &&
       !haskey(d, "alt_lateral_max")
        proj = get(d, "alt_slope_projection", false)
        proj = proj isa Bool ? proj : (proj == 1 || proj == "true" || proj == "1")
        d = merge(d, Dict("alt_lateral_max" =>
            (proj ? Float64(get(d, "alt_slope_factor_max", 6.0)) : 1.0)))
        @warn "read_cshorejl [thermal]: `alt_slope_projection`/`alt_slope_factor_max` " *
              "are deprecated — use `alt_lateral_max` (1.0 = off). Translated to " *
              "alt_lateral_max=$(d["alt_lateral_max"])." maxlog=1
    end
    # Reader's historical defaults, then EVERY ThermalConfig field is settable
    # by name (alt_min, alt_max, scour_floor_factor, snow/insulation, ...).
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
        lines = filter(!isempty, strip.(readlines(fp)))
        has_hdr = !all(c -> isdigit(c) || c in " \t.-+eE", lines[1])
        cols = _parse_csv_columns(has_hdr ? lines[2:end] : lines)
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

# ── Aeolian ──────────────────────────────────────────────────────────────────

function _build_aeolian_config(d::Dict)
    _f(k, def) = Float64(get(d, k, def))
    z_contour    = _f("z_contour", NaN)
    decay_length = _f("decay_length", 0.0)
    vegetation = ContourVegetation(; z_contour=z_contour, decay_length=decay_length)
    AeolianConfig(;
        vegetation          = vegetation,
        Ck                  = _f("Ck",                 1.8),
        z_meas              = _f("z_meas",              10.0),
        karman              = _f("karman",              0.4),
        z0_factor           = _f("z0_factor",           2.0/30.0),
        rho_air             = _f("rho_air",             1.225),
        moisture            = _f("moisture",            0.0),
        runup_buffer        = _f("runup_buffer",        0.0),
        saturation_length   = _f("saturation_length",   5.0),
        dune_decay_length   = _f("dune_decay_length",   5.0),
        dt_aeolian_max      = _f("dt_aeolian_max",      Inf),
    )
end

# ── Diffusion ────────────────────────────────────────────────────────────────

function _build_diffusion_config(d::Dict)
    # Reader's historical defaults, then every DiffusionConfig field settable.
    kw = Dict{Symbol,Any}(
        :D_base => 0.01, :critical_slope => 0.7, :slope_exponent => 2.0,
        :critical_factor => 10.0, :max_diffusivity => 1000.0,
        :thermal_control => true, :thaw_threshold => 0.01)
    merge!(kw, _overlay_struct_kwargs(DiffusionConfig, d; reserved=["active", "enabled"]))
    DiffusionConfig(; kw...)
end

# ── Tidal input ──────────────────────────────────────────────────────────────

function _load_tidal_input(d::Dict, base::String)
    if haskey(d, "file")
        fp = joinpath(base, d["file"])
        lines = filter(!isempty, strip.(readlines(fp)))
        has_hdr = !all(c -> isdigit(c) || c in " \t.-+eE", lines[1])
        cols = _parse_csv_columns(has_hdr ? lines[2:end] : lines)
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

# ── Current input ────────────────────────────────────────────────────────────

function _load_current_input(d::Dict, base::String)
    if haskey(d, "file")
        fp = joinpath(base, d["file"])
        lines = filter(!isempty, strip.(readlines(fp)))
        has_hdr = !all(c -> isdigit(c) || c in " \t.-+eE", lines[1])
        cols = _parse_csv_columns(has_hdr ? lines[2:end] : lines)
        return CurrentInput(; time=Float64.(cols[1]), vbc=Float64.(cols[2]))
    else
        return CurrentInput(; time=Float64.(d["time"]), vbc=Float64.(d["vbc"]))
    end
end

# ── CSV / column parsing helpers ─────────────────────────────────────────────

"""Parse a vector of data line strings into column vectors (handles comma or whitespace separation)."""
function _parse_csv_columns(lines::Vector{<:AbstractString})
    isempty(lines) && return Vector{Float64}[]
    # Detect separator: comma present → CSV, else whitespace
    use_comma = any(l -> ',' in l, lines)
    splitter = use_comma ? r"[,\s]+" : r"\s+"
    parsed = [split(strip(l), splitter) for l in lines if !isempty(strip(l))]
    ncols = maximum(length(r) for r in parsed)
    cols = [Float64[] for _ in 1:ncols]
    for row in parsed
        for (i, v) in enumerate(row)
            isempty(v) && continue
            push!(cols[i], parse(Float64, v))
        end
    end
    return cols
end

function _load_1col(path::AbstractString, what::String)
    isfile(path) || throw(ArgumentError("$what file not found: $path"))
    vals = Float64[]
    for line in eachline(path)
        for tok in split(line)
            isempty(tok) && continue
            push!(vals, parse(Float64, tok))
        end
    end
    return vals
end

_req(d, key, label) = haskey(d, key) ? d[key] :
    throw(ArgumentError("read_cshorejl: missing required field '$label'"))
