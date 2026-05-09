#==============================================================================
build.jl — Build a standalone CSHORE executable with PackageCompiler.

Usage (from the repository root):
    julia --project=compile compile/build.jl [output_dir]

`output_dir` defaults to `compile/build/cshore-<os>-<arch>`. The resulting
directory contains:
    bin/cshore[.exe]    the launcher
    lib/                Julia runtime + CSHORE sysimage
    share/              docs, licenses

The whole directory is what you ship — copy or zip it as a unit.

PackageCompiler does NOT cross-compile. Run this script natively on each
target OS (macOS, Linux, Windows).
==============================================================================#

using Pkg

const REPO_ROOT       = abspath(joinpath(@__DIR__, ".."))
const PRECOMPILE_FILE = joinpath(@__DIR__, "precompile_exec.jl")

# ---------------------------------------------------------------------------
# Force FFTW.jl to the open-source FFTW_jll backend instead of MKL_jll.
# MKL_jll is ~600 MB, bloats the bundle, and is fragile on Windows during
# create_app (artifact-extraction failures, AV interference). We only need
# FFTW for occasional spectral utilities; MKL's vendored speedups are not
# worth the build-time pain. Idempotent — safe to re-run.
# ---------------------------------------------------------------------------
let prefs = joinpath(REPO_ROOT, "LocalPreferences.toml")
    needs_write = true
    if isfile(prefs)
        s = read(prefs, String)
        needs_write = !(occursin(r"\[FFTW\]"m, s) && occursin(r"provider\s*=\s*\"fftw\"", s))
    end
    if needs_write
        @info "build.jl — writing LocalPreferences.toml to pin FFTW backend to FFTW_jll"
        open(prefs, "a") do io
            isfile(prefs) && filesize(prefs) > 0 && write(io, "\n")
            write(io, """
            [FFTW]
            provider = "fftw"
            """)
        end
    end
end

# Ensure PackageCompiler is installed in the compile/ environment
Pkg.activate(@__DIR__)
Pkg.instantiate()

using PackageCompiler

function _platform_tag()
    os = Sys.iswindows() ? "windows" :
         Sys.isapple()   ? "macos"   :
         Sys.islinux()   ? "linux"   : string(Sys.KERNEL)
    arch = string(Sys.ARCH)
    return "$os-$arch"
end

const DEFAULT_OUT = joinpath(@__DIR__, "build", "cshore-julia-" * _platform_tag())
const OUT_DIR     = length(ARGS) >= 1 ? abspath(ARGS[1]) : DEFAULT_OUT

# Make sure the main project is resolved before we hand it to create_app.
@info "build.jl — resolving main project" repo=REPO_ROOT
Pkg.activate(REPO_ROOT)
Pkg.instantiate()
Pkg.precompile()

# Switch back to the compile env (where PackageCompiler lives)
Pkg.activate(@__DIR__)

if isdir(OUT_DIR)
    @warn "build.jl — removing existing build dir" path=OUT_DIR
    rm(OUT_DIR; recursive=true, force=true)
end

@info "build.jl — building app" out=OUT_DIR precompile=PRECOMPILE_FILE

# Sysimage compilation is memory-hungry. PackageCompiler shells out to a
# child Julia process for the trace; without a heap-size hint, that child
# has been observed to OOM-kill on machines with <16 GB free even though
# the depot has plenty of disk space. Setting heap-size-hint tells the GC
# to start aggressive collection earlier. Tune up/down if you're still
# OOMing — for very tight machines try 4G; for roomy ones 12G runs faster.
ENV["JULIA_HEAP_SIZE_HINT"] = "8G"
@info "build.jl — JULIA_HEAP_SIZE_HINT=$(ENV["JULIA_HEAP_SIZE_HINT"]); set this lower if you OOM, higher if your machine has lots of free RAM"

PackageCompiler.create_app(
    REPO_ROOT,
    OUT_DIR;
    executables                  = ["cshore-julia" => "julia_main"],
    precompile_execution_file    = PRECOMPILE_FILE,
    incremental                  = false,
    filter_stdlibs               = false,
    include_lazy_artifacts       = true,
    force                        = true,
)

exe = joinpath(OUT_DIR, "bin", Sys.iswindows() ? "cshore-julia.exe" : "cshore-julia")
@info "build.jl — finished" executable=exe
println()
println("Build complete:")
println("  $exe")
println()
println("Try it:")
println("  $exe --help")
