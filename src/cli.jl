# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

const _USAGE = """
Usage: cshore-julia <config> [options]

  <config>            A .cshore (TOML) file, a cshore.f infile, an XBeach
                      params .txt file or a folder holding one.

Options:
  --outdir DIR        Output directory (default: current directory)
  --outfile NAME      NetCDF output filename (default: derived from config)
  --interval SECS     Output write interval in seconds (default: 0 = every step)
  -h, --help          Show this message.
"""

function _parse_cli_args(args::Vector{String})
    config_path = ""
    outdir = "."
    outfile = nothing
    interval = 0.0
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "-h" || a == "--help"
            println(_USAGE)
            exit(0)
        elseif a in ("--outdir", "--outfile", "--interval")
            i < length(args) || throw(ArgumentError("option $a needs a value\n" * _USAGE))
            v = args[i+1]; i += 2
            if a == "--outdir"
                outdir = v
            elseif a == "--outfile"
                outfile = v
            else
                interval = parse(Float64, v)
            end
        elseif startswith(a, "--")
            println(stderr, "Unknown option: $a")
            println(stderr, _USAGE)
            exit(2)
        else
            if isempty(config_path)
                config_path = a
            else
                println(stderr, "Unexpected positional argument: $a")
                exit(2)
            end
            i += 1
        end
    end
    if isempty(config_path)
        println(stderr, _USAGE)
        exit(2)
    end
    return config_path, outdir, outfile, interval
end

_load_config(path::AbstractString) = read_config(path)

"""
    _default_outfile(config_path) -> String

`<name>.nc` from the config file or directory name (a trailing path separator is ignored).
"""
function _default_outfile(path::AbstractString)
    base = splitext(basename(rstrip(abspath(path), ['/', '\\'])))[1]
    isempty(base) && throw(ArgumentError(
        "cannot name the output after $(repr(path)): give --outfile NAME"))
    return base * ".nc"
end

"""
    julia_main()::Cint

Entry point of the compiled executable: runs the config named in `ARGS`; returns 0 on success.
"""
function julia_main()::Cint
    try
        config_path, outdir, outfile, interval = _parse_cli_args(copy(ARGS))
        @info "CSHORE.jl — loading config" path=config_path
        config = _load_config(config_path)

        outfile === nothing && (outfile = _default_outfile(config_path))
        isdir(outdir) || mkpath(outdir)

        @info "CSHORE.jl — running simulation" outdir=outdir outfile=outfile interval=interval
        run_simulation!(config;
                        outdir=outdir,
                        outfile=outfile,
                        output_interval_s=interval)
        @info "CSHORE.jl — done" output=joinpath(outdir, outfile)
        return Cint(0)
    catch err
        Base.invokelatest(Base.display_error, stderr, err, catch_backtrace())
        return Cint(1)
    end
end
