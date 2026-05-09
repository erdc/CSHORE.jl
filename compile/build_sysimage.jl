#==============================================================================
build_sysimage.jl — Optional speedup: bake CSHORE + its hot paths into a
sysimage so that `bin/cshore-julia` starts in ~2s instead of ~20s.

Usage:
    julia --project=compile compile/build_sysimage.jl

This is more forgiving than `create_app` (no linker, no runtime bundling), but
it still requires that `Pkg.precompile()` succeeds for the project — which on
Julia 1.12 currently breaks for some heavy deps. If this script fails, just
use `bin/cshore-julia` without a sysimage; it works on a vanilla Julia 1.10+
install with no compile step at all.

Output: compile/build/cshore-julia-sysimage.{dylib,so,dll}
==============================================================================#

using Pkg
Pkg.activate(@__DIR__)
Pkg.instantiate()

using PackageCompiler

const REPO_ROOT       = abspath(joinpath(@__DIR__, ".."))
const PRECOMPILE_FILE = joinpath(@__DIR__, "precompile_exec.jl")

ext = Sys.iswindows() ? "dll" : Sys.isapple() ? "dylib" : "so"
out_dir = joinpath(@__DIR__, "build")
isdir(out_dir) || mkpath(out_dir)
sysimage_path = joinpath(out_dir, "cshore-julia-sysimage." * ext)

# Resolve the main project before tracing
Pkg.activate(REPO_ROOT)
Pkg.instantiate()
Pkg.precompile()

# Switch back to the compile env (PackageCompiler lives there)
Pkg.activate(@__DIR__)

@info "build_sysimage.jl — tracing precompile workload" file=PRECOMPILE_FILE
PackageCompiler.create_sysimage(
    [:CSHORE];
    sysimage_path             = sysimage_path,
    project                   = REPO_ROOT,
    precompile_execution_file = PRECOMPILE_FILE,
    incremental               = true,
)

@info "build_sysimage.jl — done" sysimage=sysimage_path
println()
println("Sysimage built: $sysimage_path")
println("bin/cshore-julia and bin/cshore-julia.cmd will pick it up automatically.")
