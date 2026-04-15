#==============================================================================
phase5_bmi_example.jl

Demonstrates the three ways to drive CSHORE.jl for Phase 5 coupling prep:

  Mode 1 — run_simulation! with direct NetCDF output (simplest, batch runs)
  Mode 2 — BMI wrapper driven by a manual time loop (coupling demo)
  Mode 3 — BMI + NetCDF combined (recommended for cshore-permafrost)

Usage:
    julia --project=. examples/phase5_bmi_example.jl

Produces two NetCDF files in `examples/phase5_output/`:
  - batch_run.nc
  - bmi_coupled.nc
==============================================================================#

using CSHORE
using NCDatasets
using Printf
import BasicModelInterface as BMI

outdir = joinpath(@__DIR__, "phase5_output")
mkpath(outdir)

# Shared config: small 1-day multifraction planar beach
x = collect(0.0:1.0:200.0)
z = range(-5.0, 1.0; length=length(x)) |> collect
mf = MultifractionConfig(
    grain_sizes=[0.15e-3, 0.25e-3, 0.50e-3],
    nlayers=3, layer_thickness=0.1, porosity=0.4,
    initial_fractions=[0.3, 0.5, 0.2],
    use_size_dependent_shields=true,
)
ntimes = 25
cfg = CSHORE.build_config(
    dx=1.0, bathymetry_x=x, bathymetry_z=copy(z), friction=0.002,
    timebc=collect(range(0.0, 86400.0; length=ntimes)),
    tpbc=fill(8.0, ntimes), hrmsbc=fill(1.0, ntimes), swlbc=fill(0.0, ntimes),
    options=OptionFlags(iprofl=1),
    sediment=CSHORE.make_sediment(d50=0.3e-3),
    multifraction=mf,
)

# ========================================================================
# Mode 1: batch run with automatic NetCDF output
# ========================================================================
println("=" ^ 70)
println("Mode 1 — run_simulation! with NetCDF output")
println("=" ^ 70)
state = run_simulation!(cfg;
                        outdir=outdir,
                        outfile="batch_run.nc",
                        output_interval_s=0.0)   # write every BC window
println("Batch run complete. Final state.time = $(state.time) s")

# ========================================================================
# Mode 2: BMI wrapper driven manually (coupling demo — no NetCDF)
# ========================================================================
println()
println("=" ^ 70)
println("Mode 2 — BMI wrapper (manual loop, no NetCDF)")
println("=" ^ 70)

m = CshoreBMI(cfg)
@printf("Component: %s\n", BMI.get_component_name(m))
@printf("Start time: %.1f s\n", BMI.get_start_time(m))
@printf("End time:   %.1f s\n", BMI.get_end_time(m))
@printf("Grid: rank=%d, size=%d, type=%s\n",
    BMI.get_grid_rank(m, 0), BMI.get_grid_size(m, 0), BMI.get_grid_type(m, 0))
@printf("Output variables: %s\n", join(BMI.get_output_var_names(m), ", "))
println()
println("Running manual BMI.update loop...")

# Example coupling loop — a permafrost driver would do something useful
# with the state between updates (e.g. thermal erosion modifying zb).
function coupling_loop!(m)
    n_updates = 0
    while BMI.get_current_time(m) < BMI.get_end_time(m)
        BMI.update(m)
        n_updates += 1

        # Zero-copy state access via get_value_ptr
        if n_updates == 1 || n_updates % 6 == 0
            zb = BMI.get_value_ptr(m, "zb")
            hrms = BMI.get_value_ptr(m, "hrms")
            @printf("  update %2d  t=%7.1f s  zb[100]=%.4f  hrms[100]=%.4f\n",
                n_updates, BMI.get_current_time(m), zb[100], hrms[100])
        end

        # Example: simulate an external process modifying zb between steps.
        # Uniform subsidence of 0.1 mm/hour. A real coupler would compute this
        # from a thermal/hydrology model, then call set_value.
        zb_view = BMI.get_value_ptr(m, "zb")
        zb_view .-= 0.0001
    end
    return n_updates
end
n_updates = coupling_loop!(m)
@printf("Total updates: %d\n", n_updates)
@printf("Final time:    %.1f s\n", BMI.get_current_time(m))
@printf("Final zb[100]: %.4f m\n", BMI.get_value_ptr(m, "zb")[100])
BMI.finalize(m)

# ========================================================================
# Mode 3: BMI + NetCDF combined — the recommended pattern for coupling.
# The writer records state at every BMI.update call.
# ========================================================================
println()
println("=" ^ 70)
println("Mode 3 — BMI wrapper + NetCDF recorder")
println("=" ^ 70)

m = CshoreBMI(cfg; outdir=outdir, outfile="bmi_coupled.nc",
              output_interval_s=3600.0)   # hourly output
BMI.update_until(m, BMI.get_end_time(m))
@printf("Final time: %.1f s\n", BMI.get_current_time(m))
BMI.finalize(m)

# ========================================================================
# Summary: ncdump-style overview of one of the output files
# ========================================================================
println()
println("=" ^ 70)
println("Output file summary (bmi_coupled.nc)")
println("=" ^ 70)
ds = NCDataset(joinpath(outdir, "bmi_coupled.nc"), "r")
println("Dimensions:")
for (name, dim) in ds.dim
    @printf("  %-10s = %d\n", name, Int(dim))
end
println("\nVariables:")
for name in sort(collect(keys(ds)))
    v = ds[name]
    units = get(v.attrib, "units", "")
    dims = join(NCDatasets.dimnames(v), ", ")
    @printf("  %-12s (%s)  [%s]\n", name, dims, units)
end
println("\nGlobal attributes:")
for (k, v) in ds.attrib
    vs = string(v)
    if length(vs) > 60
        vs = vs[1:57] * "..."
    end
    @printf("  %-20s = %s\n", k, vs)
end
close(ds)

println()
println("Done. NetCDF files in: ", outdir)
