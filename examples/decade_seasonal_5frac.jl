#==============================================================================
decade_seasonal_5frac.jl

10-year multifraction simulation on a deep shallow-sloping domain with
purely seasonal wave forcing and 5 grain size classes. Designed to reveal:

  - whether CSHORE.jl reaches a quasi-steady state over decadal timescales
  - where (and when) per-fraction mass balance begins to drift
  - how grain sorting responds to the annual winter-storm cycle

Configuration:
  - Domain:   2500 m long, -25 m offshore → +2 m onshore, slope 0.0108
  - Waves:    Hrms(t) = 1.0 + 0.5·cos(2π·(t - 0.5)),  Tp(t) = 8 + 2·cos(...)
              → summer (Jul): 0.5 m, 6 s ; winter (Jan): 1.5 m, 10 s
              + 10% daily white noise
              (no discrete storms — pure seasonal sinusoid)
  - Grains:   5 fractions [0.075, 0.15, 0.25, 0.50, 1.00] mm
              initial fractions [0.10, 0.20, 0.35, 0.25, 0.10]
  - Duration: 10 years, 6-hourly BCs, daily NetCDF snapshots

Produces:
  - examples/movie_output/decade_seasonal_5frac.nc        (~600 MB)
  - Mass-balance log printed at monthly intervals during the run

Expected wall time: ~1-2 hours on the 2500m/5-fraction configuration.
==============================================================================#
using Pkg
Pkg.develop(path="/Users/rdchlntc/Documents/GitHub/CSHORE.jl")
using CSHORE, Printf, Random
using CSHORE: build_config, run_simulation!, OptionFlags, make_sediment,
    MultifractionConfig

const YEARS = 10
const DAYS_PER_YR = 365.25

outdir = joinpath(@__DIR__, "movie_output")
mkpath(outdir)
outpath = joinpath(outdir, "decade_seasonal_5frac.nc")

# ---- Deep shallow-sloping domain ----
x = collect(0.0:1.0:2500.0)
z0 = range(-25.0, 2.0; length=length(x)) |> collect
nn = length(x)
@printf("Domain:     L=%.0f m, zb_offshore=%.1f m, slope=%.4f, nn=%d\n",
    last(x), first(z0), (last(z0) - first(z0)) / (last(x) - first(x)), nn)

# ---- 5 grain size classes ----
# Very fine sand through very coarse sand / granule.
mf = MultifractionConfig(
    grain_sizes=[0.075e-3, 0.15e-3, 0.25e-3, 0.50e-3, 1.0e-3],
    nlayers=3,
    layer_thickness=0.1,
    porosity=0.4,
    initial_fractions=[0.10, 0.20, 0.35, 0.25, 0.10],
    use_size_dependent_shields=true,
)
@printf("Grains:     %d fractions [%.3f, %.3f, %.3f, %.3f, %.3f] mm\n",
    length(mf.grain_sizes), (mf.grain_sizes .* 1000)...)
@printf("Initial fr: [%.2f, %.2f, %.2f, %.2f, %.2f]\n",
    mf.initial_fractions...)

# ---- Seasonal wave climate ----
# 6-hourly BCs, 10 years
Random.seed!(42)
bc_dt = 6 * 3600.0
t_end = YEARS * DAYS_PER_YR * 86400.0
ntimes = round(Int, t_end / bc_dt) + 1
timebc = collect(range(0.0, t_end; length=ntimes))
t_years = timebc ./ (DAYS_PER_YR * 86400.0)

# Annual sinusoid: peak in winter (t = 0, 1, 2, ... years), trough in summer.
# Phase so that t=0 corresponds to January 1 (peak storms).
hrms_seasonal = 1.0 .+ 0.5 .* cos.(2π .* t_years)
tp_seasonal = 8.0 .+ 2.0 .* cos.(2π .* t_years)

# 10% white noise on Hrms to give daily variability (not storms)
noise = 0.10 .* (2 .* rand(ntimes) .- 1)
hrms = clamp.(hrms_seasonal .* (1 .+ noise), 0.2, 3.0)
tp = max.(tp_seasonal, 3.0)
swl = zeros(ntimes)

@printf("Climate:    %d BC points over %.1f years (seasonal + 10%% noise, no storms)\n",
    ntimes, YEARS * DAYS_PER_YR / 365.25)
@printf("  Hrms:     mean=%.2f, max=%.2f, min=%.2f m\n",
    sum(hrms) / length(hrms), maximum(hrms), minimum(hrms))
@printf("  Tp:       mean=%.2f, max=%.2f, min=%.2f s\n",
    sum(tp) / length(tp), maximum(tp), minimum(tp))

# ---- Build the config ----
cfg = build_config(
    dx=1.0, bathymetry_x=x, bathymetry_z=copy(z0), friction=0.002,
    timebc=timebc, tpbc=tp, hrmsbc=hrms, swlbc=swl,
    options=OptionFlags(iprofl=1),
    sediment=make_sediment(d50=0.25e-3),
    multifraction=mf,
    max_dzb_per_step=0.1,
)

# ---- Run ----
println()
println("Launching 10-year simulation → ", outpath)
println("Daily NetCDF output")
t0 = time()
state = run_simulation!(cfg;
    outdir=outdir,
    outfile=basename(outpath),
    output_interval_s=86400.0,  # daily
)
elapsed = time() - t0

# ---- Summary ----
jmax = state.jmax[1]
dzb = state.zb[1:jmax, 1] .- z0[1:jmax]
vol0 = sum(z0[1:jmax])
drift = 100 * sum(dzb) / abs(vol0)
println()
@printf("=== %d-year simulation complete ===\n", YEARS)
@printf("Wall time:          %.1f s  (%.1f min)\n", elapsed, elapsed / 60)
@printf("File size:          %.1f MB\n", stat(outpath).size / 1024^2)
@printf("Volume drift (zb):  %+.4f%%\n", drift)
@printf("Max erosion:        %+.3f m  at x=%.1f m\n", minimum(dzb), x[argmin(dzb)])
@printf("Max accretion:      %+.3f m  at x=%.1f m\n", maximum(dzb), x[argmax(dzb)])

# ---- Per-fraction mass balance (all layers summed) ----
println()
println("Per-fraction global mass check:")
nf = length(mf.grain_sizes)
ρs = cfg.sediment.sg * 1000.0
one_minus_n = 1 - mf.porosity
m_target_node = mf.layer_thickness * ρs * one_minus_n
# Initial mass (from init, all layers × initial fractions × ρs·(1-n)·thickness)
m_total_init_node = mf.nlayers * m_target_node
for k in 1:nf
    m0 = jmax * m_total_init_node * mf.initial_fractions[k]
    m1 = sum(state.bed_mass[1:jmax, :, k])
    @printf("  f%d (%.3f mm): init=%12.1f  final=%12.1f  Δ=%+8.4f%%\n",
        k, mf.grain_sizes[k] * 1000, m0, m1, 100 * (m1 - m0) / m0)
end
total_init = jmax * m_total_init_node
total_final = sum(state.bed_mass[1:jmax, :, :])
@printf("  TOTAL:          init=%12.1f  final=%12.1f  Δ=%+8.4f%%\n",
    total_init, total_final, 100 * (total_final - total_init) / total_init)

println()
println("Next: python examples/decade_seasonal_5frac_movie.py")
