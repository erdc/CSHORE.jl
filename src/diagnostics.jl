"Registry of the `CSHORE_*` environment switches, printed by [`diagnostics_help`](@ref)."
const DIAGNOSTIC_ENV = (
    (name = "CSHORE_VERBOSE_CLAMP", on = "1",
     what = "Per-call summary from apply_hardbottom_clamp! when the clamp moves zb."),
)

"""
    diagnostics_help(io = stdout)

List every `CSHORE_*` diagnostic switch and whether it is set in this process.
"""
function diagnostics_help(io::IO = stdout)
    println(io, "CSHORE diagnostic environment switches (process-global):\n")
    n_on = 0
    for d in DIAGNOSTIC_ENV
        cur = get(ENV, d.name, nothing)
        active = cur !== nothing && cur != "0"
        active && (n_on += 1)
        mark = active ? "[ON ]" : "[   ]"
        println(io, "  $mark $(d.name)   (enable with $(d.on))")
        for line in _wrap(d.what, 66)
            println(io, "         $line")
        end
        cur !== nothing && println(io, "         current = \"$cur\"")
    end
    println(io, "\n$(n_on) of $(length(DIAGNOSTIC_ENV)) currently set.")
    println(io, "Mass-balance drift: Numerics(mass_ledger = true), then read " *
                "CSHORE.MASS_LEDGER\nafter the run to attribute it to a pipeline stage.")
    return nothing
end

function _wrap(s::AbstractString, width::Int)
    out = String[]; line = ""
    for w in split(s)
        if isempty(line)
            line = w
        elseif length(line) + 1 + length(w) <= width
            line *= " " * w
        else
            push!(out, line); line = w
        end
    end
    isempty(line) || push!(out, line)
    return out
end

function _move_retired_keys!(d::Dict)
    moved = String[]
    sect(name) = get!(d, name, Dict{String,Any}())
    put!(sec, k, v) = haskey(sec, k) || (sec[k] = v)
    take!(src, k, label) = (v = src[k]; delete!(src, k); push!(moved, label); v)
    opts = sect("options")
    asbool(v) = v isa Bool ? v : (v == 1 || v == "true" || v == "1")
    for (fl, sec) in (("itide", "tidal"), ("icurrent", "current"), ("iperm", "porous"), ("iveg", "vegetation"),
                      ("iaeolian", "aeolian"), ("ithermal", "thermal"), ("iasym", "wave_nonlinearity"),
                      ("iface_reflect", "face_reflect"))
        s = get(d, sec, nothing); s === nothing && continue
        retired = haskey(s, "enabled") ? "enabled" : haskey(s, "active") ? "active" : nothing
        en = retired === nothing ? true : asbool(take!(s, retired, sec * "." * retired))
        if !haskey(opts, fl)
            opts[fl] = en ? 1 : 0; push!(moved, "options." * fl * " (from [" * sec * "])")
        elseif retired !== nothing && (opts[fl] != 0) != en
            @warn "migrate_cshore_config: [options] $fl = $(opts[fl]) is overridden by [$sec] $retired = $en " *
                  "(before 2026-11-04 the section decided; the run keeps what it did then)"
            opts[fl] = en ? 1 : 0
            push!(moved, "options." * fl * " = " * string(opts[fl]) * " (from [" * sec * "] " * retired * ", over the stated flag)")
        elseif retired === nothing && opts[fl] == 0
            @warn "migrate_cshore_config: [options] $fl = 0 is kept next to a [$sec] section, so $sec stays OFF. " *
                  "Before 2026-11-04 the section's presence switched it on; set $fl = 1 to reproduce such a run."
        end
    end
    bcd = get(d, "boundary", Dict{String,Any}())
    has_wind = haskey(bcd, "wind_file") || haskey(bcd, "w10")
    if has_wind && !haskey(opts, "iwind")
        opts["iwind"] = 1; push!(moved, "options.iwind (from [boundary] wind)")
    elseif has_wind && opts["iwind"] == 0 && get(opts, "iaeolian", 0) != 0
        opts["iwind"] = 1; push!(moved, "options.iwind = 1 (aeolian needs the wind; was 0)")
        if haskey(bcd, "w10") && !haskey(bcd, "windcd")
            bcd["windcd"] = zeros(length(bcd["w10"])); push!(moved, "boundary.windcd = 0 (keeps iwind = 0's no surf-zone stress)")
        else
            @warn "migrate_cshore_config: iwind 0 -> 1 because aeolian needs the wind; this now also applies the " *
                  "surf-zone wind stress, which the old run did not. Give windcd = 0 to switch it off."
        end
    end
    sl = get(d, "slopes", Dict{String,Any}())
    if haskey(sl, "creep")
        cr = sl["creep"]
        en = haskey(cr, "enabled") ? asbool(take!(cr, "enabled", "slopes.creep.enabled")) :
             haskey(cr, "active")  ? asbool(take!(cr, "active", "slopes.creep.active")) : true
        haskey(opts, "icreep") || (opts["icreep"] = en ? 1 : 0; push!(moved, "options.icreep (from [slopes.creep])"))
    end
    if haskey(d, "diffusion")
        df = take!(d, "diffusion", "[diffusion] -> [slopes.creep]")
        en = haskey(df, "enabled") ? asbool(pop!(df, "enabled")) : haskey(df, "active") ? asbool(pop!(df, "active")) : true
        for k in ("thermal_control", "thaw_threshold")
            haskey(df, k) && (pop!(df, k); push!(moved, "diffusion." * k * " (removed)"))
        end
        for (old, new) in (("critical_slope", "critical_angle_deg"), ("wet_critical_slope", "wet_critical_angle_deg"))
            haskey(df, old) && (df[new] = rad2deg(Float64(pop!(df, old))))
        end
        cr = get!(sect("slopes"), "creep", Dict{String,Any}())
        for (k, v) in df; put!(cr, k, v); end
        haskey(opts, "icreep") || (opts["icreep"] = en ? 1 : 0)
    end
    sed_ = get(d, "sediment", Dict{String,Any}())
    haskey(sed_, "tanphi_dry") && put!(sect("slopes"), "tanphi_dry", take!(sed_, "tanphi_dry", "sediment.tanphi_dry"))
    haskey(d, "avalanche_per_window") && take!(d, "avalanche_per_window", "avalanche_per_window (removed)")
    sl_ = get(d, "slopes", Dict{String,Any}())
    haskey(sl_, "instant_cadence") && take!(sl_, "instant_cadence", "slopes.instant_cadence (removed)")
    if haskey(sl_, "creep")
        for k in ("thermal_control", "thaw_threshold")
            haskey(sl_["creep"], k) && take!(sl_["creep"], k, "slopes.creep." * k * " (removed)")
        end
    end
    for sec in ("numerics", "solver")
        s_ = get(d, sec, Dict{String,Any}())
        haskey(s_, "bed_celerity") && take!(s_, "bed_celerity", sec * ".bed_celerity (removed)")
    end
    for sec in ("hydrodynamics", "solver")
        s = get(d, sec, Dict{String,Any}())
        haskey(s, "swash_zone") && (v = asbool(take!(s, "swash_zone", sec * ".swash_zone")); haskey(opts, "iover") || (opts["iover"] = v ? 1 : 0))
    end
    iasym = haskey(opts, "iasym") ? Int(opts["iasym"]) : 0
    sk = haskey(d, "facSK") ? take!(d, "facSK", "facSK") : nothing
    as = haskey(d, "facAS") ? take!(d, "facAS", "facAS") : nothing
    if iasym >= 1
        w = sect("wave_nonlinearity")
        put!(w, "closure", "ruessink")
        sk === nothing || put!(w, "skewness", sk)
        as === nothing || put!(w, "asymmetry", as)
    end
    for (old, new) in (("gamma", "gamma"), ("gamma_method", "method"), ("gamma_a", "a"), ("gamma_b", "b"),
                       ("gamma_min", "min"), ("gamma_max", "max"), ("breaker_delay", "delay"))
        haskey(d, old) && put!(sect("breaking"), new, take!(d, old, old))
    end
    g = get(d, "grid", Dict{String,Any}())
    haskey(g, "gamma") && put!(sect("breaking"), "gamma", take!(g, "gamma", "grid.gamma"))
    haskey(d, "max_dzb_per_step") && put!(sect("limiters"), "dzb", take!(d, "max_dzb_per_step", "max_dzb_per_step"))
    haskey(d, "dzb_dt_control") &&
        put!(sect("limiters"), "dzb_mode", Bool(take!(d, "dzb_dt_control", "dzb_dt_control")) ? "dt" : "clip")
    haskey(d, "min_substep_s") && put!(sect("limiters"), "min_substep_s", take!(d, "min_substep_s", "min_substep_s"))
    for (sec, keys_) in (("numerics", ["smoothing", "smoothing_operator", "half_window_cap", "fv_landward_tail", "seaward_decay_padding", "exner", "min_depth_wcint", "thermal_cfl", "mass_budget_atol", "mass_budget_rtol", "maxite", "eps1", "eps2", "iwcint_along_tol", "iwcint_along_maxite"]), ("hydrodynamics", ["wave_current_flux", "fortran_numerics", "swash_hwdmin", "sismax", "submerged_h_min", "roller_beta"]))
        src_ = get(d, sec, Dict{String,Any}())
        for k in keys_
            haskey(src_, k) && put!(sect("solver"), k, take!(src_, k, sec * "." * k))
        end
    end
    th = get(d, "thermal", Dict{String,Any}())
    if haskey(th, "alt_slope_projection") || haskey(th, "alt_slope_factor_max")
        proj = haskey(th, "alt_slope_projection") ? take!(th, "alt_slope_projection", "thermal.alt_slope_projection") : false
        proj = proj isa Bool ? proj : (proj == 1 || proj == "true" || proj == "1")
        fmax = haskey(th, "alt_slope_factor_max") ? Float64(take!(th, "alt_slope_factor_max", "thermal.alt_slope_factor_max")) : 6.0
        put!(th, "alt_lateral_max", proj ? fmax : 1.0)
    end
    lvl = nothing
    for (src_, label) in ((d, "scour_floor_z"), (get(d, "limiters", Dict{String,Any}()), "limiters.scour_floor_z"),
                          (th, "thermal.scour_floor_z"))
        haskey(src_, "scour_floor_z") || continue
        v = Float64(take!(src_, "scour_floor_z", label))
        isfinite(v) && (lvl = lvl === nothing ? v : max(lvl, v))
    end
    lvl === nothing || put!(sect("bathymetry"), "hardbottom_z", lvl)
    for ((k, sec), new) in RETIRED_CSHORE_KEYS
        startswith(new, "nothing") || continue
        t = d
        sec === :root || for part in split(String(sec), '.')
            t = t isa AbstractDict ? get(t, part, nothing) : nothing
        end
        (t isa AbstractDict && haskey(t, k)) || continue
        take!(t, k, (sec === :root ? "" : String(sec) * ".") * k * " (removed)")
    end
    return moved
end

"""
    migrate_cshore_config(path; backup = true, dry_run = false) -> Bool

Rewrite a `.cshore` file with deprecated keys in place (removed keys dropped, retired spellings
moved to their sections, `[options]` process flags added). Returns `true` when the file changed.
`backup`: write a `.bak` copy first; `dry_run`: report without writing.
"""
function migrate_cshore_config(path::AbstractString; backup::Bool = true,
                               dry_run::Bool = false)
    isfile(path) || throw(ArgumentError("no such file: $path"))
    d = TOML.parsefile(path)
    lim = get(d, "limiters", Dict{String,Any}())
    mf = get(d, "multifraction", Dict{String,Any}())
    root_keys = ("sediment_scheme", "exact_mass", "mass_adjust", "swash_taper_h", "morph_diffusion")
    mf_keys = ("fraction_conservation", "pickup_smoother", "n_pickup_smooth",
               "pickup_smoothing_length", "pickup_wetgate", "process_mixtoplayer")
    th = get(d, "thermal", Dict{String,Any}())
    th_keys = ("alt_min", "alt_max", "scour_floor_factor")
    found = [k for k in root_keys if haskey(d, k) || haskey(lim, k)]
    append!(found, ["multifraction." * k for k in mf_keys if haskey(mf, k)])
    append!(found, ["thermal." * k for k in th_keys if haskey(th, k)])
    moved = _move_retired_keys!(d)
    append!(found, moved)
    isempty(found) && return false
    closed_before = (haskey(d, "exact_mass") || haskey(d, "mass_adjust") || haskey(lim, "mass_adjust")) &&
                    (Bool(get(d, "exact_mass", false)) || Bool(get(lim, "mass_adjust", get(d, "mass_adjust", true))))
    for k in root_keys
        delete!(d, k); delete!(lim, k)
    end
    for k in mf_keys
        delete!(mf, k)
    end
    for k in th_keys
        delete!(th, k)
    end
    if closed_before && !haskey(d, "seaward_sediment") && !haskey(lim, "seaward_sediment")
        d["seaward_sediment"] = "closed"
    end
    if dry_run
        @info "migrate_cshore_config (dry run): would remove" path found
        return true
    end
    backup && cp(path, path * ".bak"; force = true)
    open(path, "w") do io
        TOML.print(io, d)
    end
    @info "migrate_cshore_config: removed keys" path found backup=(backup ? path*".bak" : nothing)
    return true
end
