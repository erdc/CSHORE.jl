using CSHORE, Printf

function parse_args(args)
    o = Dict{String,Any}("input" => "", "out" => "", "interval" => -1.0, "snapshots" => 60, "mode" => "file",
                         "composition" => true, "transport" => false, "tprofile" => false, "check" => false)
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--check"
            o["check"] = true; i += 1
        elseif a in ("--out", "--interval", "--snapshots", "--mode", "--composition", "--transport", "--tprofile")
            i < length(args) || error("run_case.jl: option $a needs a value")
            v = args[i + 1]; k = a[3:end]
            o[k] = k == "interval" ? (v == "auto" ? -1.0 : parse(Float64, v)) : k == "snapshots" ? parse(Int, v) :
                   k in ("out", "mode") ? v : (v in ("1", "true"))
            i += 2
        elseif startswith(a, "--")
            error("run_case.jl: unknown option $a")
        else
            isempty(o["input"]) || error("run_case.jl: more than one input given ($(o["input"]), $a)")
            o["input"] = a; i += 1
        end
    end
    isempty(o["input"]) && error("run_case.jl: no input file given")
    o["mode"] in ("file", "cshore_f", "extended") || error("run_case.jl: --mode must be file, cshore_f or extended")
    return o
end

function load_config(path, mode)
    kw = mode == "file" ? (;) : (; mode = Symbol(mode))
    if lowercase(splitext(path)[2]) in (".cshore", ".toml")
        return read_cshorejl(path; kw...), "cshore"
    else
        return read_infile(path; kw...), "infile"
    end
end

function main(args)
    o = parse_args(args)
    input = abspath(o["input"])
    isdir(input) && (input = joinpath(input, "case.cshore"))
    isfile(input) || error("run_case.jl: input not found: $input")
    out = isempty(o["out"]) ? joinpath(dirname(input), "output.nc") : abspath(o["out"])

    config, kind = load_config(input, o["mode"])
    mode = String(config.user.mode)
    morph = config.user.bed.morphodynamic
    if o["check"]
        @printf("RESULT status=checked kind=%s mode=%s morphodynamic=%d\n", kind, mode, morph)
        return 0
    end

    mkpath(dirname(out)); isfile(out) && rm(out)
    println("CSHORE ", pkgversion(CSHORE), "  input: ", input, "  mode: ", mode)
    flush(stdout)
    last_pct = Ref(-1)
    progress = (i, n, st) -> begin
        pct = 10 * div(10 * i, n)
        if pct > last_pct[]
            last_pct[] = pct
            @printf("  %3d %%  (window %d of %d, model time %.0f s)\n", pct, i, n, st.time); flush(stdout)
        end
    end
    tf = config.user.forcing.time
    interval = o["interval"] >= 0 ? o["interval"] : (tf[end] - tf[1]) / max(o["snapshots"], 1)
    t0 = time()
    state = run_simulation!(config; outdir = dirname(out), outfile = basename(out),
                            output_interval_s = interval,
                            write_composition = o["composition"], write_transport = o["transport"],
                            write_T_profile = o["tprofile"], progress_callback = progress)
    wall = time() - t0

    res, tol, gross = NaN, NaN, NaN
    if morph
        try
            b = CSHORE.mass_budget_terms(state, config, 1)
            res, tol, gross = b.residual, b.tol, b.gross
        catch err
            println("  (mass budget not available: ", sprint(showerror, err), ")")
        end
    end
    nwin = length(config.user.forcing.time) - (config.user.forcing.lab_units ? 0 : 1)
    @printf("RESULT status=ok kind=%s mode=%s morphodynamic=%d wall_s=%.2f nsub=%d nodes=%d nwindows=%d residual=%.3e tol=%.3e gross=%.3e out=%s\n",
            kind, mode, morph, wall, state.nsub, state.jmax[1], nwin, res, tol, gross, out)
    return 0
end

code = try
    main(ARGS)
catch err
    flush(stdout)
    println("CSHORE_ERROR_BEGIN")
    println(sprint(showerror, err))
    println("CSHORE_ERROR_END")
    showerror(stderr, err, catch_backtrace()); println(stderr)
    1
end
exit(code)
