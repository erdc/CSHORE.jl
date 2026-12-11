# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

const _RHO_WATER = 1025.0
const _GRAV_XB   = 9.81

"""
    read_xbeach_params(dir; dt_bc=nothing, strict=false) -> CshoreConfig

Read an XBeach run directory and return a `CshoreConfig`.

- `dt_bc` — resample the wave boundary series to this interval (s).
- `strict` — throw instead of warning on an XBeach setting that is not translated.
- `params_file` — the params file within `dir` (needed when there are several `params*.txt`).
- `mode` — `:cshore_f` (default): one grain size (D50). `:extended`: D50 and D90 as two grain sizes under the
  size-adaptive transport formula.

Each boundary node holds the forcing of the window it starts (a sea state for its own duration) in both modes:
the default mode takes these window values as cshore.f takes stepped forcing (ILAB = 1), not as the mean of
neighbouring nodes (its interpolated field forcing, ILAB = 0).

XBeach `gamma` becomes CSHORE's breaker ratio unchanged (0.55, XBeach's default, when params.txt has none). Both
models use it in Hmax = 0.88/k·tanh(γ·k·h/0.88) with H the rms wave height and h the local mean water depth, so
no conversion applies; but the value is calibrated for XBeach's breaker dissipation (`break`, Roelvink by
default, not translated: CSHORE uses Battjes-Janssen), and CSHORE's own default is 0.78.
"""
function read_xbeach_params(dir::AbstractString;
                             dt_bc::Union{Nothing,Float64}=nothing,
                             strict::Bool=false,
                             params_file::Union{Nothing,String}=nothing,
                             mode::Symbol=:cshore_f)
    _check_mode(mode)
    isdir(dir) || throw(ArgumentError("read_xbeach_params: directory not found: $dir"))

    pfile = if params_file !== nothing
        joinpath(dir, params_file)
    else
        candidates = filter(f -> startswith(f, "params") && endswith(f, ".txt"),
                            readdir(dir))
        if length(candidates) == 1
            joinpath(dir, candidates[1])
        elseif isempty(candidates)
            throw(ArgumentError("No params*.txt found in $dir"))
        else
            throw(ArgumentError("Multiple params*.txt in $dir: $candidates — pass params_file= to select one"))
        end
    end
    isfile(pfile) || throw(ArgumentError("params file not found: $pfile"))

    p = _parse_xbeach_params(pfile)

    ny = _xb_int(p, "ny", 0)
    if ny > 0
        _xb_warn_or_throw("XBeach ny=$ny — 2D grids not supported; only the first cross-shore transect will be used", strict)
    end

    depfile = _xb_str(p, "depfile", "bed.dep")
    xfile   = _xb_str(p, "xfile",  nothing)
    posdwn  = _xb_int(p, "posdwn", 1)

    z_raw_all = _read_xb_array_all(joinpath(dir, depfile))
    nx     = _xb_int(p, "nx", length(z_raw_all) - 1)
    ny     = _xb_int(p, "ny", 0)
    n_nodes = nx + 1
    if ny == 0 && xfile !== nothing && length(z_raw_all) > n_nodes &&
       length(_read_xb_array_all(joinpath(dir, xfile))) == length(z_raw_all)
        @warn "read_xbeach_params: nx=$(nx) but $(depfile) and $(xfile) both hold $(length(z_raw_all)) values (ny = 0) — using all of them"
        n_nodes = length(z_raw_all)
    end

    if length(z_raw_all) > n_nodes
        @warn "read_xbeach_params: $(depfile) has $(length(z_raw_all)) values but nx=$(nx) ($(n_nodes) nodes) — using first $(n_nodes) values as cross-shore transect"
        z_raw = z_raw_all[1:n_nodes]
    else
        n_nodes = length(z_raw_all)
        z_raw = z_raw_all
    end

    z_bathy = if posdwn > 0
        -z_raw
    else
        z_raw
    end

    vardx = _xb_int(p, "vardx", 0)
    x_bathy = if xfile !== nothing
        fp = joinpath(dir, xfile)
        isfile(fp) || throw(ArgumentError("XBeach xfile not found: $fp"))
        x_all = _read_xb_array_all(fp)
        if length(x_all) > n_nodes
            x_all[1:n_nodes]
        elseif length(x_all) < n_nodes
            @warn "xfile has $(length(x_all)) values but n_nodes=$n_nodes — padding with uniform spacing"
            vcat(x_all, x_all[end] .+ (1:(n_nodes - length(x_all))))
        else
            x_all
        end
    else
        xori = _xb_float(p, "xori", 0.0)
        dx_uniform = _xb_float(p, "dx", 1.0)
        xori .+ (0:(n_nodes-1)) .* dx_uniform
    end

    dx_val = if vardx == 1 || xfile !== nothing
        (x_bathy[end] - x_bathy[1]) / max(n_nodes - 1, 1)
    else
        dx_raw = _xb_float(p, "dx", nothing)
        dx_raw !== nothing ? dx_raw : (x_bathy[end] - x_bathy[1]) / max(n_nodes - 1, 1)
    end
    dx_val > 0 || (dx_val = 1.0; @warn "read_xbeach_params: computed dx ≤ 0, defaulting to 1.0 m")

    bedfriction = lowercase(get(p, "bedfriction", "chezy"))
    bedfriccoef = _xb_float(p, "bedfriccoef",
        bedfriction == "chezy" ? _xb_float(p, "c", 55.0) : bedfriction == "manning" ? 0.02 : 0.003)
    fw = _xbeach_friction_to_fw(bedfriction, bedfriccoef, strict)

    d50 = _xb_float(p, "d50", 2.5e-4)
    d90 = _xb_float(p, "d90", nothing)

    multifrac = if mode === :extended && d90 !== nothing && d90 > d50 * 1.05
        f_fine = 0.8; f_coarse = 0.2
        MultifractionConfig(
            grain_sizes=[d50, d90],
            nlayers=3,
            initial_fractions=[f_fine, f_coarse],
            transport_formula=:size_adaptive,
        )
    else
        MultifractionConfig(grain_sizes=[d50], initial_fractions=[1.0])
    end

    sed = SedimentConfig(d50=d50)

    zs0   = _xb_float(p, "zs0",   0.0)
    tstop = _xb_float(p, "tstop", nothing)
    tstop !== nothing || throw(ArgumentError("XBeach params: 'tstop' is required"))

    gamma_val = _xb_float(p, "gamma", 0.55)

    sedtrans  = _xb_int(p, "sedtrans",  1)
    morphology = _xb_int(p, "morphology", 1)
    iprofl = (sedtrans == 1 && morphology == 1) ? 1 : 0

    morfac = _xb_float(p, "morfac", 1.0)
    if morfac != 1.0
        _xb_warn_or_throw("XBeach morfac=$morfac — morphological acceleration not supported in CSHORE (morfac will be ignored; run time is tstop=$tstop s)", strict)
    end

    timebc, hrmsbc, tpbc, swlbc, wangbc = _xbeach_build_bc(p, dir, tstop, zs0, strict)

    if dt_bc !== nothing && length(timebc) > 2
        timebc, hrmsbc, tpbc, swlbc, wangbc =
            _resample_bc(timebc, hrmsbc, tpbc, swlbc, wangbc, dt_bc)
    end

    _xb_float(p, "struct", 0.0) == 0.0 || throw(ArgumentError(
        "XBeach struct = 1 (non-erodible layer) is not translated; build the config with hardbottom_z instead"))
    opts = OptionFlags(; iprofl=iprofl, iangle = any(!iszero, wangbc) ? 1 : 0)
    stepped(u) = _rebuild(u; forcing = _rebuild(u.forcing; window_mean = false))
    _build_mode(_flat_to_categories(;
        dx=dx_val,
        bathymetry_x=collect(Float64, x_bathy),
        bathymetry_z=collect(Float64, z_bathy),
        friction=fw,
        timebc=timebc, hrmsbc=hrmsbc, tpbc=tpbc, swlbc=swlbc, wangbc=wangbc,
        options=opts,
        sediment=sed,
        multifraction=multifrac,
        gamma=gamma_val,
        allow_unbounded=true,
    ), mode; post = stepped, who = "read_xbeach_params")
end

_xb_angle_off(mainang::Real, normal::Real) = mod(mainang - normal + 180.0, 360.0) - 180.0

"""Parse an XBeach params.txt file into a Dict{String,String}."""
function _parse_xbeach_params(path::AbstractString)
    params = Dict{String,String}()
    for line in _text_lines(path)
        idx = findfirst('%', line)
        content = idx === nothing ? line : line[1:idx-1]
        content = strip(content)
        isempty(content) && continue
        m = match(r"^(\w+)\s*=\s*(.+)$", content)
        if m !== nothing
            params[lowercase(strip(m[1]))] = strip(m[2])
        else
            parts = split(content, limit=2)
            if length(parts) == 2
                params[lowercase(strip(parts[1]))] = strip(parts[2])
            end
        end
    end
    return params
end

_xb_str(p, key, default) = get(p, key, default === nothing ? nothing : string(default))
_xb_int(p, key, default) = haskey(p, key) ? parse(Int, p[key]) : default
_xb_float(p, key, default) = haskey(p, key) ? parse(Float64, p[key]) : default

function _xb_warn_or_throw(msg, strict)
    if strict
        throw(ArgumentError(msg))
    else
        @warn "read_xbeach_params: $msg"
    end
end

"""Read all whitespace/newline-separated numeric tokens from an XBeach data file."""
function _read_xb_array_all(path::AbstractString)
    isfile(path) || throw(ArgumentError("XBeach data file not found: $path"))
    vals = Float64[]
    for line in _text_lines(path)
        for tok in split(line)
            isempty(tok) && continue
            v = tryparse(Float64, tok)
            v !== nothing && push!(vals, v)
        end
    end
    return vals
end

"""Convert XBeach bedfriction type + coefficient to CSHORE fw (bottom friction factor)."""
function _xbeach_friction_to_fw(frtype::AbstractString, coef::Float64, strict::Bool)
    if frtype == "manning"
        h_rep = 2.0
        return 2.0 * _GRAV_XB * coef^2 / h_rep^(1/3)
    elseif frtype == "chezy"
        return 2.0 * _GRAV_XB / coef^2
    elseif frtype == "cf"
        return 2.0 * coef
    elseif frtype in ("white-colebrook", "white-colebrook-grainsize")
        _xb_warn_or_throw("XBeach bedfriction = $frtype (a roughness height) is not translated: using the Chezy default C = 55", strict)
        return 2.0 * _GRAV_XB / 55.0^2
    else
        @warn "read_xbeach_params: unknown bedfriction='$frtype', using coef=$coef directly as fw"
        return coef
    end
end

"""
Boundary series (timebc, hrmsbc, tpbc, swlbc, wangbc), `wangbc` in degrees from the shore normal. `wbctype` (or
`instat`): `stat` / `params` (one sea state from params.txt); `jons` / `parametric` (`bcfile` is a JONSWAP file or
a `FILELIST`); `jonstable` / `jons_table` / `stat_table` (a sea-state table); `ts_1` / `ts_2` (gen.ezs energy
series, averaged over about 100 windows). Water level: `zs0`, or `zs0file` when `tideloc` > 0 (the window
mean). Each node holds the value of the window it starts; the last node closes the series.
"""
function _xbeach_build_bc(p::Dict, dir::AbstractString,
                           tstop::Float64, zs0::Float64, strict::Bool)
    bc_type = lowercase(something(get(p, "wbctype", nothing), get(p, "instat", nothing), "stat"))
    bc_type = get(Dict("0" => "stat", "2" => "ts_1", "3" => "ts_2", "4" => "jons", "40" => "stat_table",
                       "41" => "jons_table"), bc_type, bc_type)
    bcfile = _xb_str(p, "bcfile", nothing)
    rt     = _xb_float(p, "rt", min(3600.0, tstop))
    normal = 270.0 - _xb_float(p, "alfa", 0.0)
    dir_default = _xb_float(p, "mainang", _xb_float(p, "dir0", 270.0))
    tp_default = haskey(p, "tp") ? _xb_float(p, "tp", 8.0) : haskey(p, "fp") ? 1.0 / _xb_float(p, "fp", 0.125) :
                 _xb_float(p, "trep", 8.0)
    hrms_default = haskey(p, "hm0") ? _xb_float(p, "hm0", 1.0) / sqrt(2.0) : haskey(p, "hs") ? _xb_float(p, "hs", 1.0) / sqrt(2.0) : _xb_float(p, "hrms", 1.0)
    one_state() = ([0.0, tstop], fill(hrms_default, 2), fill(tp_default, 2), fill(dir_default, 2))

    t, hrms, tp, mainang = if bc_type in ("stat", "stationary", "params")
        one_state()
    elseif bc_type in ("jons", "parametric", "jonstable", "jons_table", "stat_table")
        if bcfile === nothing
            _xb_warn_or_throw("XBeach wbctype = $bc_type without bcfile: one sea state from params.txt", strict)
            one_state()
        else
            fp = joinpath(dir, bcfile)
            if isdir(fp)
                jfiles = sort(filter(f -> !startswith(f, "."), readdir(fp)))
                isempty(jfiles) && throw(ArgumentError("bcfile directory $fp is empty"))
                fp = joinpath(fp, jfiles[1])
                @info "read_xbeach_params: reading the first JONSWAP file: $fp"
            end
            isfile(fp) || throw(ArgumentError("XBeach bcfile not found: $fp"))
            _xb_sea_states(fp, rt, tstop, dir_default, tp_default, strict)
        end
    elseif bc_type in ("ts_1", "ts_2")
        cands = [joinpath(dir, "bc", "gen.ezs"), joinpath(dir, "gen.ezs"), bcfile !== nothing ? joinpath(dir, bcfile) : ""]
        k = findfirst(c -> !isempty(c) && isfile(c), cands)
        if k === nothing
            _xb_warn_or_throw("XBeach $bc_type energy file not found (tried $cands): one sea state from params.txt", strict)
            one_state()
        else
            te, he, _, _, _ = _parse_gen_ezs_bc(cands[k], tp_default, zs0, strict)
            t_last = min(te[end], tstop)
            edges = te[te .< t_last]
            isempty(edges) && throw(ArgumentError("XBeach $(cands[k]): no energy samples before tstop = $tstop"))
            edges = vcat(edges[1:max(1, div(length(edges) - 1, 99)):end], t_last)
            (edges, _xb_window_mean(te, he, edges; energy = true), fill(tp_default, length(edges)),
             fill(dir_default, length(edges)))
        end
    else
        _xb_warn_or_throw("XBeach wave boundary type '$bc_type' is not translated: one sea state from params.txt", strict)
        one_state()
    end

    wang = _xb_wave_angles!(hrms, mainang, normal, strict)

    tide = _xb_tide(p, dir, strict)
    if tide === nothing
        return t, hrms, tp, fill(zs0, length(t)), wang
    end
    tt, zt = tide
    tg = sort(unique(vcat(t, filter(v -> t[1] < v < t[end], tt))))
    level(v) = v <= tt[1] ? zt[1] : v >= tt[end] ? zt[end] : interp1(tt, zt, v)
    held(s) = [time_series_interp(t, s, v) for v in tg]
    return tg, held(hrms), held(tp), [i < length(tg) ? 0.5 * (level(tg[i]) + level(tg[i + 1])) : level(tg[i])
                                      for i in eachindex(tg)], held(wang)
end

"""
Means of the stepped series `v` (`v[k]` from `t[k]` to `t[k+1]`, held beyond the ends) over the windows between
`edges`, by energy (`v²`) when `energy`; the last entry repeats the last window's.
"""
function _xb_window_mean(t, v, edges; energy::Bool = false)
    f = energy ? v .^ 2 : v
    F = vcat(0.0, cumsum(f[1:end-1] .* diff(t)))
    at(x) = (k = clamp(searchsortedlast(t, x), 1, length(t)); F[k] + f[k] * (x - t[k]))
    m = [(at(edges[i + 1]) - at(edges[i])) / (edges[i + 1] - edges[i]) for i in 1:length(edges) - 1]
    push!(m, m[end])
    return energy ? sqrt.(max.(m, 0.0)) : m
end

"""
CSHORE wave angle (degrees from the shore normal, positive towards +y) of waves from the nautical direction
`mainang`. Angles beyond 80 degrees are set to 80; sea states travelling offshore also get Hrms = 0.01 m.
"""
function _xb_wave_angles!(hrms::Vector{Float64}, mainang::Vector{Float64}, normal::Float64, strict::Bool)
    wang = [0.0 - _xb_angle_off(a, normal) for a in mainang]
    states = view(wang, 1:max(length(wang) - 1, 1))
    nclip = count(a -> 80.0 < abs(a) < 90.0, states); noff = count(a -> abs(a) >= 90.0, states)
    for k in eachindex(wang)
        abs(wang[k]) >= 90.0 && (hrms[k] = 0.01)
        abs(wang[k]) > 80.0 && (wang[k] = copysign(80.0, wang[k]))
    end
    (nclip + noff) > 0 && _xb_warn_or_throw("XBeach wave directions against a shore normal of $(normal) nautical: " *
        "$nclip sea state(s) between 80 and 90 degrees set to 80; $noff travelling offshore set to 80 with Hrms 0.01 m", strict)
    return wang
end

function _xb_jonswap_file(path::AbstractString, dir_default::Float64, tp_default::Float64)
    isfile(path) || throw(ArgumentError("XBeach JONSWAP file not found: $path"))
    kv = Dict{String,Float64}()
    for line in _text_lines(path)
        m = match(r"^\s*(\w+)\s*=\s*([+-]?\d*\.?\d+(?:[eE][+-]?\d+)?)", line)
        m !== nothing && (kv[lowercase(m[1])] = parse(Float64, m[2]))
    end
    hm0 = get(kv, "hm0", get(kv, "hs", 0.0))
    tp = haskey(kv, "tp") ? kv["tp"] : haskey(kv, "fp") ? 1.0 / kv["fp"] : haskey(kv, "fpeak") ? 1.0 / kv["fpeak"] : tp_default
    return hm0, tp, get(kv, "mainang", dir_default)
end

"""
Sea states of a `bcfile`: (start times, Hrms, Tp, mainang), closed at `tstop` with the last state.
Formats: one JONSWAP key = value file; a `FILELIST`; a table `Hm0 Tp mainang gammajsp s duration dtbc`; a table
with fewer than six columns, read as `Hm0 fp [mainang ...]` with `rt` seconds per row.
"""
function _xb_sea_states(path::AbstractString, rt::Float64, tstop::Float64, dir_default::Float64,
                        tp_default::Float64, strict::Bool)
    lines = filter(l -> !isempty(l) && !(l[1] in ('%', '!', '#', '*')), strip.(_text_lines(path)))
    isempty(lines) && throw(ArgumentError("XBeach bcfile $path is empty"))
    dur = Float64[]; hm0 = Float64[]; tp = Float64[]; ang = Float64[]
    if uppercase(lines[1]) == "FILELIST"
        for l in lines[2:end]
            tk = split(l)
            length(tk) >= 3 || throw(ArgumentError("XBeach FILELIST $path: expected 'duration dtbc filename', got '$l'"))
            h, T, a = _xb_jonswap_file(joinpath(dirname(path), tk[3]), dir_default, tp_default)
            push!(dur, parse(Float64, tk[1])); push!(hm0, h); push!(tp, T); push!(ang, a)
        end
    elseif any(l -> '=' in l, lines)
        h, T, a = _xb_jonswap_file(path, dir_default, tp_default)
        push!(dur, tstop); push!(hm0, h); push!(tp, T); push!(ang, a)
    else
        for l in lines
            v = tryparse.(Float64, split(l))
            (isempty(v) || v[1] === nothing) && continue
            any(isnothing, v) && throw(ArgumentError("XBeach bcfile $path: cannot read the row '$l'"))
            n = length(v)
            push!(hm0, v[1])
            if n >= 6
                push!(tp, v[2]); push!(ang, v[3]); push!(dur, v[6])
            else
                push!(tp, n >= 2 ? 1.0 / v[2] : tp_default); push!(ang, n >= 3 ? v[3] : dir_default); push!(dur, rt)
            end
        end
    end
    isempty(hm0) && throw(ArgumentError("XBeach bcfile $path: no sea states found"))
    all(>(0.0), dur) || throw(ArgumentError("XBeach bcfile $path: a sea state has a duration <= 0"))
    all(>(0.0), tp) || throw(ArgumentError("XBeach bcfile $path: a sea state has a peak period <= 0"))
    t = vcat(0.0, cumsum(dur)[1:end-1])
    sum(dur) < tstop && length(dur) > 1 &&
        _xb_warn_or_throw("XBeach bcfile $path covers $(sum(dur)) s of tstop = $tstop s: the last sea state is held", strict)
    keep = findall(<(tstop), t)
    t, hm0, tp, ang = t[keep], hm0[keep], tp[keep], ang[keep]
    push!(t, tstop); push!(hm0, hm0[end]); push!(tp, tp[end]); push!(ang, ang[end])
    return t, hm0 ./ sqrt(2.0), tp, ang
end

function _xb_tide(p::Dict, dir::AbstractString, strict::Bool)
    zfile = _xb_str(p, "zs0file", nothing)
    tideloc = _xb_int(p, "tideloc", zfile === nothing ? 0 : 1)
    (zfile === nothing || tideloc == 0) && return nothing
    fp = joinpath(dir, zfile)
    isfile(fp) || throw(ArgumentError("XBeach zs0file not found: $fp"))
    tt = Float64[]; zt = Float64[]
    for l in _text_lines(fp)
        v = tryparse.(Float64, split(l))
        (length(v) < 2 || v[1] === nothing || v[2] === nothing) && continue
        push!(tt, v[1]); push!(zt, v[2])
    end
    length(tt) >= 1 || throw(ArgumentError("XBeach zs0file $fp: no 'time level' rows found"))
    issorted(tt) || throw(ArgumentError("XBeach zs0file $fp: times are not increasing"))
    tideloc > 1 && _xb_warn_or_throw("XBeach tideloc = $tideloc: the first water-level column of $zfile is used at the seaward boundary", strict)
    return tt, zt
end

"""
Parse a gen.ezs file (columns t (s), eta_LF (m), E (J/m²), ...): Hrms = sqrt(8E / (ρg)), Tp = `trep`.
"""
function _parse_gen_ezs_bc(path::AbstractString, trep::Float64, zs0::Float64, strict::Bool)
    times  = Float64[]
    energies = Float64[]
    for line in _text_lines(path)
        s = strip(line)
        isempty(s) && continue
        (startswith(s, '*') || startswith(s, '%') || startswith(s, '!') ||
         startswith(s, '#')) && continue
        toks = split(s)
        length(toks) < 3 && continue
        t_val = tryparse(Float64, toks[1])
        t_val === nothing && continue
        e_val = tryparse(Float64, toks[3])
        e_val === nothing && continue
        push!(times, t_val)
        push!(energies, e_val)
    end
    isempty(times) && throw(ArgumentError("gen.ezs $path: no numeric rows found"))

    hrms_arr = sqrt.(max.(0.0, 8.0 .* energies ./ (_RHO_WATER * _GRAV_XB)))
    tp_arr   = fill(trep, length(times))
    swl_arr  = fill(zs0, length(times))
    wang_arr = zeros(length(times))

    return times, hrms_arr, tp_arr, swl_arr, wang_arr
end

"""Window values on windows of dt_bc seconds: the time means of the stepped series (Hrms by energy)."""
function _resample_bc(t, h, tp, swl, wang, dt_bc::Float64)
    t_new = collect(t[1]:dt_bc:t[end])
    isempty(t_new) && (t_new = [t[1], t[end]])
    last(t_new) < t[end] && push!(t_new, t[end])
    return t_new, _xb_window_mean(t, h, t_new; energy = true), _xb_window_mean(t, tp, t_new),
           _xb_window_mean(t, swl, t_new), _xb_window_mean(t, wang, t_new)
end
