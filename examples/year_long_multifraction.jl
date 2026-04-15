#==============================================================================
year_long_multifraction.jl

Run a 1-year multifraction morphodynamic simulation with a realistic
stochastic wave climate (mean Hrms ≈ 0.8 m, storms to 4.5 m), write
NetCDF output at daily granularity, and echo progress every ~month.

Uses the Phase 4.4 "extra-deep" domain configuration (2500 m length,
−25 m offshore) for the best mass balance under variable forcing.

Output:
  examples/movie_output/year_long_multifraction.nc   (~8 MB)

Wall time target: ~7 min (extrapolated from the Phase 4.4 68-min 10-year run).
==============================================================================#

using CSHORE, Printf, Random
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              run_simulation!

const YEARS = 1
const DAYS_PER_YEAR = 365

outdir = joinpath(@__DIR__, "movie_output")
mkpath(outdir)
outpath = joinpath(outdir, "year_long_multifraction.nc")

# ----- Domain: 2500 m, -25 m offshore, slope 0.011 (Phase 4.4 extra-deep) -----
x  = collect(0.0:1.0:2500.0)
z0 = range(-25.0, 2.0; length=length(x)) |> collect
nn = length(x)

@printf("Domain: L=%.0f m, zb_offshore=%.1f m, slope=%.4f, nn=%d\n",
        last(x), first(z0), (2.0 - first(z0)) / (last(x) - first(x)), nn)

# ----- Multifraction bed: 3 grain sizes (fine / medium / coarse) -----
mf = MultifractionConfig(
    grain_sizes=[0.15e-3, 0.25e-3, 0.50e-3],
    nlayers=3,
    layer_thickness=0.1,
    porosity=0.4,
    initial_fractions=[0.3, 0.5, 0.2],
    use_size_dependent_shields=true,
)
@printf("Multifraction: %d fractions [%.2f, %.2f, %.2f] mm, initial [%.2f, %.2f, %.2f]\n",
        length(mf.grain_sizes), (mf.grain_sizes .* 1000)...,
        mf.initial_fractions...)

# ----- Synthetic variable wave climate (6-hourly BCs, seed=42 reproducible) -----
Random.seed!(42)
bc_dt = 6 * 3600.0                       # 6-hour BC spacing
t_end = YEARS * DAYS_PER_YEAR * 86400.0
ntimes = round(Int, t_end / bc_dt) + 1
timebc = collect(range(0.0, t_end; length=ntimes))
t_days = timebc ./ 86400.0

# Seasonal + daily-noise base Hrms
hrms_base = 0.8 .+ 0.3 .* sin.(2π .* t_days ./ 180.0)
noise = 0.2 .* (2 .* rand(ntimes) .- 1)
hrms = clamp.(copy(hrms_base) .+ noise, 0.25, 5.0)

# Storm events ~every 18-28 days, 1-3 day duration, peak 2-4 m
function add_storms!(hrms, t_days, t_end_days, ntimes)
    t_cursor = 5.0
    while t_cursor < t_end_days
        storm_duration = 1.0 + 2.0 * rand()
        storm_peak     = 2.0 + 2.0 * rand()
        idx_start = searchsortedfirst(t_days, t_cursor)
        idx_end   = searchsortedfirst(t_days, t_cursor + storm_duration)
        for i in idx_start:min(idx_end, ntimes)
            dist = abs(t_days[i] - (t_cursor + storm_duration / 2))
            half = storm_duration / 2
            shape = max(0.0, 1.0 - (dist / half)^2)
            hrms[i] = max(hrms[i], storm_peak * shape + 0.5)
        end
        t_cursor += 18.0 + 10.0 * rand()
    end
end
add_storms!(hrms, t_days, YEARS * DAYS_PER_YEAR, ntimes)
hrms = clamp.(hrms, 0.25, 5.0)

tp = 3.0 .+ 4.0 .* sqrt.(hrms)           # period correlated with height
swl = zeros(ntimes)                       # no tide for this demo

@printf("Wave climate: %d BC points over %d days\n", ntimes, DAYS_PER_YEAR * YEARS)
@printf("  Hrms: mean=%.2f, max=%.2f, min=%.2f m\n",
        sum(hrms)/length(hrms), maximum(hrms), minimum(hrms))
@printf("  Tp:   mean=%.2f, max=%.2f, min=%.2f s\n",
        sum(tp)/length(tp),    maximum(tp),   minimum(tp))

# ----- Build the config -----
cfg = build_config(
    dx=1.0, bathymetry_x=x, bathymetry_z=copy(z0), friction=0.002,
    timebc=timebc, tpbc=tp, hrmsbc=hrms, swlbc=swl,
    options=OptionFlags(iprofl=1),
    sediment=make_sediment(d50=0.3e-3),
    multifraction=mf,
    max_dzb_per_step=0.1,
)

# ----- Run -----
println()
println("Launching 1-year simulation → ", outpath)
println("Daily NetCDF output (output_interval_s = 86400)")
t0 = time()
state = run_simulation!(cfg;
    outdir=outdir,
    outfile=basename(outpath),
    output_interval_s=86400.0,   # daily slices
)
elapsed = time() - t0

# ----- Summary -----
jmax = state.jmax[1]
dzb = state.zb[1:jmax, 1] .- z0[1:jmax]
vol0 = sum(z0[1:jmax])
drift = 100 * sum(dzb) / abs(vol0)
println()
@printf("=== 1-year simulation complete ===\n")
@printf("Wall time:       %.1f s (%.1f min)\n", elapsed, elapsed/60)
@printf("File size:       %.1f MB\n", stat(outpath).size / 1024^2)
@printf("Final volume drift: %+.4f%%\n", drift)
@printf("Max erosion:     %+.3f m  at x=%.1f m\n", minimum(dzb), x[argmin(dzb)])
@printf("Max accretion:   %+.3f m  at x=%.1f m\n", maximum(dzb), x[argmax(dzb)])
println()
println("Next: `python examples/year_long_multifraction_movie.py`")
