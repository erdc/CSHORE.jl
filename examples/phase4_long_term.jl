#==============================================================================
phase4_long_term.jl  —  10-year multifraction mass-balance test

Runs a single case (selected by ENV["CASE"] — one of "baseline", "long",
"extra_deep") over `years` years with a realistic synthetic wave climate:
  - Mean Hrms ≈ 0.8 m with daily/seasonal variability
  - Storm events every ~20 days: Hrms peaks to 2-4 m for 1-3 days
  - Calm periods between storms: Hrms ~ 0.3-0.5 m
  - Wave period correlated with Hrms via Tp = 3 + 4·√Hrms
  - 6-hourly BC sampling

Saves a time-series CSV (year, volume, mass_drift, max_erosion, max_accretion,
d50 range) for plotting with `phase4_long_term_plot.py`.

Usage:
    CASE=baseline  julia --project=. examples/phase4_long_term.jl
    CASE=long      julia --project=. examples/phase4_long_term.jl
    CASE=extra_deep julia --project=. examples/phase4_long_term.jl
==============================================================================#

using CSHORE, Printf
using CSHORE: build_config, run_simulation!, OptionFlags, make_sediment,
              MultifractionConfig, surface_d50
using Random

case_name = get(ENV, "CASE", "baseline")
years = parse(Int, get(ENV, "YEARS", "10"))

cases = Dict(
    "baseline"   => (x = collect(0.0:1.0:500.0),  z_offshore = -5.0),
    "long"       => (x = collect(0.0:1.0:1600.0), z_offshore = -20.0),
    "extra_deep" => (x = collect(0.0:1.0:2500.0), z_offshore = -25.0),
)

c = cases[case_name]
x  = c.x
z0 = range(c.z_offshore, 2.0; length=length(x)) |> collect
slope = (2.0 - c.z_offshore) / (last(x) - first(x))
@printf("Case %s: L=%.0fm, zb_off=%+.1fm, slope=%.4f\n",
    case_name, last(x), c.z_offshore, slope)

# -------- Synthetic wave climate --------
# 6-hourly BCs over `years` years
Random.seed!(42)
bc_dt = 6 * 3600.0              # 6 hours
t_end = years * 365.25 * 86400.0
ntimes = round(Int, t_end / bc_dt) + 1
timebc = collect(range(0.0, t_end; length=ntimes))
t_days = timebc ./ 86400.0

# Base signal: seasonal modulation
hrms_base = 0.8 .+ 0.3 .* sin.(2π .* t_days ./ 180.0)

# Daily noise (white)
noise = 0.2 .* (2 .* rand(ntimes) .- 1)

# Storm events: every ~18-25 days, 1-3 day duration, peak Hrms 2-4 m
function add_storms!(hrms, t_days, years, ntimes)
    t_cursor = 5.0
    while t_cursor < years * 365.0
        storm_duration = 1.0 + 2.0 * rand()
        storm_peak = 2.0 + 2.0 * rand()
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
hrms = copy(hrms_base) .+ noise
add_storms!(hrms, t_days, years, ntimes)
# Floor + clip
hrms = clamp.(hrms, 0.25, 5.0)

# Wave period correlated with Hrms
tp = 3.0 .+ 4.0 .* sqrt.(hrms)

# Constant SWL for simplicity (no tides)
swl = zeros(ntimes)

@printf("Wave climate: %d BC points over %.1f years\n", ntimes, years)
@printf("  Hrms: mean=%.2f, max=%.2f, min=%.2f m\n",
    sum(hrms)/length(hrms), maximum(hrms), minimum(hrms))
@printf("  Tp:   mean=%.2f, max=%.2f, min=%.2f s\n",
    sum(tp)/length(tp), maximum(tp), minimum(tp))

# -------- Build config --------
mf = MultifractionConfig(
    grain_sizes=[0.15e-3, 0.25e-3, 0.50e-3],
    nlayers=3, layer_thickness=0.1, porosity=0.4,
    initial_fractions=[0.3, 0.5, 0.2],
    use_size_dependent_shields=true,
)
cfg = build_config(
    dx=1.0, bathymetry_x=x, bathymetry_z=copy(z0), friction=0.002,
    timebc=timebc, tpbc=tp, hrmsbc=hrms, swlbc=swl,
    options=OptionFlags(iprofl=1),
    sediment=make_sediment(d50=0.3e-3),
    multifraction=mf,
    max_dzb_per_step=0.1,
)

# -------- Run with periodic snapshot logging --------
outdir = joinpath(@__DIR__, "phase4_output")
mkpath(outdir)
log_path = joinpath(outdir, "long_term_$(case_name).csv")
open(log_path, "w") do io
    println(io, "t_days,vol_drift_pct,max_erosion_m,max_accretion_m,d50_min_mm,d50_max_mm,hrms_mean_recent")
    close(io)
end

# Patch run_simulation! by calling it but with our own sub-stepping loop
# so we can log per-month. Easier: call run_simulation! in chunks.
chunk_days = 30.0
chunks = ceil(Int, years * 365.25 / chunk_days)

# Split boundary time series into chunks. Each chunk has its own
# configuration that uses only the relevant BC window, but the state
# persists via direct manipulation of the pre-allocated state struct.
state = CSHORE.initialize_state(cfg)
CSHORE.apply_initial_bathymetry!(state, cfg)
CSHORE.compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline
    CSHORE.compute_bed_slope!(state, cfg, l)
end

# Use run_simulation! on the full config in one shot — simpler and
# avoids state-passing headaches. Log snapshots after the fact by
# re-running incrementally (too slow). Instead, we'll just run once
# and log the final result + intermediate checkpoints via a custom loop.

vol0 = sum(z0[1:state.jmax[1]])
t_start_wall = time()

# Inline the sub-step loop to capture checkpoints
for itime in 1:(ntimes - 1)
    state.itime = itime
    state.time  = timebc[itime]
    wave = CSHORE.WaveParams(
        tp=tp[itime], hrms0=hrms[itime], angle=0.0, swl=swl[itime],
        wkpo=(CSHORE.PI2/tp[itime])^2 / CSHORE.GRAV,
    )
    for l in 1:cfg.options.iline
        CSHORE._run_line_step!(state, cfg, wave, itime, l, timebc[itime+1])
    end

    # Log every 30 days (of model time)
    t_days_now = state.time / 86400.0
    if itime == ntimes - 1 || mod(t_days_now, 30.0) < (bc_dt / 86400.0)
        jmax = state.jmax[1]
        dzb = state.zb[1:jmax, 1] .- z0[1:jmax]
        drift = 100 * sum(dzb) / abs(vol0)
        erosion = minimum(dzb)
        accretion = maximum(dzb)
        d50s = [surface_d50(state, cfg, j) for j in 10:jmax] .* 1000
        d50_min = minimum(d50s)
        d50_max = maximum(d50s)
        recent = max(1, itime - 30)
        hrms_recent = sum(hrms[recent:itime]) / (itime - recent + 1)
        open(log_path, "a") do io
            @printf(io, "%.3f,%.5f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
                t_days_now, drift, erosion, accretion,
                d50_min, d50_max, hrms_recent)
        end
        if mod(t_days_now, 365.25) < (bc_dt / 86400.0) || itime == ntimes - 1
            @printf("  t=%6.1f d (%.2f y)  drift=%+8.5f%%  erosion=%+.3fm  accretion=%+.3fm  d50=[%.3f, %.3f] mm  wall=%.1fs\n",
                t_days_now, t_days_now/365.25, drift, erosion, accretion,
                d50_min, d50_max, time() - t_start_wall)
        end
    end
end

t_elapsed = time() - t_start_wall
jmax = state.jmax[1]
dzb = state.zb[1:jmax, 1] .- z0[1:jmax]
final_drift = 100 * sum(dzb) / abs(vol0)
@printf("\nFinal: %d years, drift=%+.5f%%, wall=%.1fs (%.1f min)\n",
    years, final_drift, t_elapsed, t_elapsed/60)

# Dump final profile
open(joinpath(outdir, "long_term_$(case_name)_final.csv"), "w") do io
    println(io, "j,x,zb0,zb,dzb,d50,frac_f,frac_m,frac_c")
    for j in 1:jmax
        total = sum(state.bed_mass[j, 1, :])
        f = total > 0 ? state.bed_mass[j, 1, :] / total : zeros(3)
        d50s = surface_d50(state, cfg, j) * 1000
        @printf(io, "%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
            j, x[j], z0[j], state.zb[j,1], state.zb[j,1]-z0[j],
            d50s, f[1], f[2], f[3])
    end
end
println("Time series: ", log_path)
