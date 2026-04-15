#==============================================================================
thermal_seasonal_1yr.jl — 1-year Arctic permafrost bluff demo.

Annual freeze/thaw/refreeze cycle coupled to constant 2 m waves. Winter
(ALT = 0) shuts off sediment transport entirely via the BRF clamp on the
hardbottom; summer thaw lets waves erode the bluff toe; fall refreeze
locks the profile again.

Deep offshore shelf so the eroded bluff material has somewhere visible
to settle — the downslope fate of the thawed sediment should be obvious
in the resulting plots.

## How to run

    julia examples/thermal_seasonal_1yr.jl
    python examples/thermal_seasonal_1yr_plot.py

Outputs land in `examples/movie_output/thermal_seasonal_1yr.*`.

## What to tweak
- `DAYS` — length of the run
- `T_air_min`, `T_air_max` — extremes of the seasonal air temperature cycle
- `HRMS_CONST`, `TP_CONST` — constant wave forcing
- `thermal.moisture` — soil ice content (0–1). Higher = more latent heat
  to consume before the ground thaws = slower ALT growth.
- Domain geometry in the `z0` loop — deepen the shoreface, widen the
  beach, raise the bluff, etc.
==============================================================================#

import Pkg
const CSHORE_PATH = get(ENV, "CSHORE_PATH",
                        joinpath(@__DIR__, ".."))
Pkg.activate(@__DIR__)
try
    using CSHORE
catch
    Pkg.develop(path=CSHORE_PATH)
    Pkg.add(["Printf", "Random", "DelimitedFiles"])
    Pkg.instantiate()
end

using CSHORE, Printf, Random, DelimitedFiles
using CSHORE: build_config, run_simulation!, OptionFlags, make_sediment,
              ThermalConfig, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!,
              step_bc_window!, initialize_thermal_state,
              open_netcdf, write_step!, maybe_write_step!, close_netcdf!

# =============================================================================
# Tunable parameters
# =============================================================================
const DAYS        = 365
const HRMS_CONST  = 2.0           # constant Hrms (m)
const TP_CONST    = 9.0           # constant Tp (s)
const T_AIR_MIN   = 18.0         # peak winter (°C)
const T_AIR_MAX   =  28.0         # peak summer (°C)
const T_WATER_MIN =  5         # sea water when ice-covered
const T_WATER_MAX =  10.0         # summer sea water

# =============================================================================
# Low-gradient deep shelf with tall steep bluff — 4000 m cross-shore.
# Same gentle slope as the shallow test (1:150) but extended to reach
# -25 m water depth offshore. Designed to put the wave-active decay
# edge at large fetch and moderate depth, then the tall bluff at the
# landward boundary.
#
#   0   ---- 3750 m : gently sloping shelf from -25 m to 0 m  (slope ~0.0067)
# 3750  ---- 3850 m : beach face 0 to +2 m                    (slope 0.02)
# 3850  ---- 3870 m : very steep ice-rich bluff +2 to +15 m   (slope 0.65)
# 3870+        : flat upland at +15 m
# =============================================================================
DX    = 1.0
L_DOM = 4000.0
x  = collect(0.0:DX:L_DOM)
z0 = similar(x)
for (i, xi) in enumerate(x)
    if xi < 3750.0
        # Gently sloping shelf from -25 m offshore up to 0 m at x = 3750 m
        z0[i] = -25.0 + 25.0 * (xi / 3750.0)
    elseif xi < 3850.0
        # Beach face from 0 to +2 m
        z0[i] = 2.0 * (xi - 3750.0) / 100.0
    elseif xi < 3870.0
        # Tall, steep ice-rich bluff face from +2 to +15 m
        z0[i] = 2.0 + 13.0 * (xi - 3850.0) / 20.0
    else
        # Flat upland at +15 m
        z0[i] = 15.0
    end
end

# =============================================================================
# Thermal setup — ice-rich silt, minimum-viable column
# =============================================================================
thermal = ThermalConfig(
    nz=50, dz=0.1,          # 5 m thermal depth in 10 cm cells
    n_rep=8,
    k_frozen=2.2, k_thawed=1.0,
    C_frozen=1.9e6, C_thawed=3.2e6,
    moisture=0.5,            # 50% ice content
    T_init=-8.0,             # hard winter start
    T_lower=-8.0,
    alt_max=3.0,
)

# =============================================================================
# BCs: hourly — thermal + hydro both run on this cadence. The sub-step
# loop re-anchors zb_hard = zb - ALT at every wave sub-step, so the thaw
# front "walks with" the eroding bed within each BC window.
# =============================================================================
Random.seed!(42)
bc_dt = 3600.0   # 1 hour
ntimes = DAYS * 24 + 1
timebc = collect(range(0.0, DAYS*86400.0; length=ntimes))
t_yr   = timebc ./ (DAYS * 86400.0)

# Peak winter at t=0 and t=1, peak summer at t=0.5. (1 - cos)/2 swings 0 → 1 → 0.
seasonal = [(1 - cos(2π*t)) / 2 for t in t_yr]
T_air   = T_AIR_MIN .+ (T_AIR_MAX - T_AIR_MIN) .* seasonal
T_water = T_WATER_MIN .+ (T_WATER_MAX - T_WATER_MIN) .* seasonal

hrms = fill(HRMS_CONST, ntimes)
tp   = fill(TP_CONST, ntimes)
swl  = ones(ntimes)

# =============================================================================
# 3-class multifraction: fine silt (tundra bluff), medium sand (offshore),
# coarse gravel (beach).
# =============================================================================
mf = MultifractionConfig(
    grain_sizes = [0.063e-3, 0.30e-3, 2.0e-3],   # fine silt, medium sand, coarse gravel
    nlayers     = 3,
    layer_thickness = 0.1,
    porosity    = 0.4,
    initial_fractions = [0.33, 0.34, 0.33],        # default uniform (overridden per-node below)
    use_size_dependent_shields = true,
)

cfg = build_config(
    dx=DX, bathymetry_x=x, bathymetry_z=copy(z0), friction=0.003,
    timebc=timebc, tpbc=tp, hrmsbc=hrms, swlbc=swl,
    options=OptionFlags(iprofl=1, isedav=1, iover=1),
    rcrest=15.0,
    sediment=make_sediment(d50=0.3e-3),
    multifraction=mf,
    thermal=thermal,
    T_air=T_air, T_water=T_water,
    max_dzb_per_step=0.1,
)

outdir = joinpath(CSHORE_PATH, "examples", "movie_output")
mkpath(outdir)

@printf("Domain: L=%.0f m, offshore=%.1f m, bluff top=%.1f m\n",
        last(x), first(z0), maximum(z0))
@printf("Climate: T_air %+5.1f → %+5.1f → %+5.1f °C over %d d\n",
        T_air[1], maximum(T_air), T_air[end], DAYS)
@printf("Waves:  constant Hrms=%.1f m, Tp=%.1f s\n", HRMS_CONST, TP_CONST)
@printf("Thermal stack: %d × %.2f m = %.1f m column, moisture=%.2f\n",
        thermal.nz, thermal.dz, thermal.nz*thermal.dz, thermal.moisture)
@printf("Multifraction: %d classes [%.3f, %.3f, %.3f] mm\n",
        length(mf.grain_sizes), (mf.grain_sizes .* 1000)...)

# =============================================================================
# Manual BC stepping so we can snapshot thermal/profile state each day.
# Also writes a NetCDF file with full bed_mass, d50_surface, zb, etc.
# =============================================================================
state = initialize_state(cfg)
apply_initial_bathymetry!(state, cfg)

# --- Spatially varying initial bed composition ---
# Overwrite the uniform initial_fractions with a cross-shore gradient:
#   Tundra/bluff (x > 3850): dominated by fine silt (fraction 1)
#   Beach face (3750 ≤ x ≤ 3850): dominated by coarse gravel (fraction 3)
#   Offshore shelf (x < 3750): dominated by medium sand (fraction 2)
# Smooth linear transitions between zones.
jmax = state.jmax[1]
nf = length(mf.grain_sizes)
nlayers = mf.nlayers
ρs = cfg.sediment.sg * 1000.0
base_mass = ρs * (1 - mf.porosity) * mf.layer_thickness
for j in 1:jmax
    xi = state.xb[j]
    if xi >= 3870.0
        # Upland tundra: 80% fine silt, 15% medium sand, 5% coarse
        frac = [0.80, 0.15, 0.05]
    elseif xi >= 3850.0
        # Bluff face: transition from beach coarse to tundra fine
        t = (xi - 3850.0) / 20.0
        frac = (1-t) .* [0.10, 0.20, 0.70] .+ t .* [0.80, 0.15, 0.05]
    elseif xi >= 3750.0
        # Beach face: coarsest (70% gravel, 20% sand, 10% silt)
        frac = [0.10, 0.20, 0.70]
    elseif xi >= 3500.0
        # Nearshore transition: beach → shelf
        t = (xi - 3500.0) / 250.0
        frac = (1-t) .* [0.15, 0.60, 0.25] .+ t .* [0.10, 0.20, 0.70]
    else
        # Offshore shelf: medium sand dominated (60% sand, 25% gravel, 15% silt)
        frac = [0.15, 0.60, 0.25]
    end
    for ilay in 1:nlayers, k in 1:nf
        state.bed_mass[j, ilay, k] = base_mass * frac[k]
    end
end

compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline
    compute_bed_slope!(state, cfg, l)
end
state.thermal = initialize_thermal_state(cfg.thermal, state)
for l in 1:cfg.options.iline
    jmax = state.jmax[l]
    @inbounds for j in 1:jmax
        state.zb_hard[j, l] = state.zb[j, l] - state.thermal.ALT[j]
    end
end

# Open NetCDF writer for full output (12-hourly snapshots to keep file reasonable)
nc_path = joinpath(outdir, "thermal_seasonal_1yr.nc")
nc_writer = open_netcdf(nc_path, cfg, state; output_interval_s=43200.0)  # every 12 hours
write_step!(nc_writer, state, state.time)   # initial state at t=0

jmax = state.jmax[1]
# Daily snapshot cadence for plotting (24 hourly BC steps per day).
n_snap = DAYS + 1
zb_hist     = zeros(n_snap, jmax)
zbhard_hist = zeros(n_snap, jmax)
ALT_hist    = zeros(n_snap, jmax)
d50_hist    = zeros(n_snap, jmax)   # surface d50 (mm)
vol_hist    = zeros(n_snap)
Tair_snap   = zeros(n_snap)
Twater_snap = zeros(n_snap)
days_snap   = zeros(n_snap)

# Helper: compute surface d50 at every node
function compute_d50!(d50_out, state, mf, jmax)
    gs = mf.grain_sizes
    nf = length(gs)
    @inbounds for j in 1:jmax
        tot = 0.0
        wt  = 0.0
        for k in 1:nf
            m = state.bed_mass[j, 1, k]
            tot += m
            wt  += m * gs[k]
        end
        d50_out[j] = tot > 0 ? wt / tot * 1000.0 : 0.0   # mm
    end
end

zb_hist[1, :]     = state.zb[1:jmax, 1]
zbhard_hist[1, :] = state.zb_hard[1:jmax, 1]
ALT_hist[1, :]    = state.thermal.ALT[1:jmax]
compute_d50!(view(d50_hist, 1, :), state, mf, jmax)
vol_hist[1]       = sum(state.zb[1:jmax, 1])
Tair_snap[1]      = T_air[1]
Twater_snap[1]    = T_water[1]
days_snap[1]      = 0.0

t0 = time()
for itime in 1:(ntimes - 1)
    step_bc_window!(state, cfg, itime)
    maybe_write_step!(nc_writer, state, state.time)
    # Snapshot at the end of each calendar day (every 24 BC windows).
    if (itime % 24) == 0
        idx = itime ÷ 24 + 1
        zb_hist[idx, :]     = state.zb[1:jmax, 1]
        zbhard_hist[idx, :] = state.zb_hard[1:jmax, 1]
        ALT_hist[idx, :]    = state.thermal.ALT[1:jmax]
        compute_d50!(view(d50_hist, idx, :), state, mf, jmax)
        vol_hist[idx]       = sum(state.zb[1:jmax, 1])
        Tair_snap[idx]      = T_air[itime + 1]
        Twater_snap[idx]    = T_water[itime + 1]
        days_snap[idx]      = (itime * bc_dt) / 86400.0
        day = idx - 1
        if day % 30 == 0
            @printf("  day %3d: T_air=%+5.1f  ALT_max=%.2f  Δvol=%+8.2f m²  max_Δzb=%+6.3f\n",
                    day, Tair_snap[idx],
                    maximum(state.thermal.ALT[1:jmax]),
                    vol_hist[idx] - vol_hist[1],
                    maximum(abs, state.zb[1:jmax, 1] .- z0[1:jmax]))
        end
    end
end
close_netcdf!(nc_writer)
elapsed = time() - t0
@printf("NetCDF: %s (%.1f MB)\n", nc_path, stat(nc_path).size / 1024^2)

@printf("\nWall time: %.1f s (%.1f min)\n", elapsed, elapsed/60)
@printf("Max erosion  over the year: %+.3f m @ x=%.0f\n",
        minimum(state.zb[1:jmax, 1] .- z0[1:jmax]),
        x[argmin(state.zb[1:jmax, 1] .- z0[1:jmax])])
@printf("Max accretion over the year: %+.3f m @ x=%.0f\n",
        maximum(state.zb[1:jmax, 1] .- z0[1:jmax]),
        x[argmax(state.zb[1:jmax, 1] .- z0[1:jmax])])

# Per-fraction mass balance
println("\nPer-fraction mass balance:")
nf = length(mf.grain_sizes)
for k in 1:nf
    m_final = sum(state.bed_mass[1:jmax, :, k])
    @printf("  fraction %d (%.3f mm): final mass = %.1f kg/m\n",
            k, mf.grain_sizes[k]*1000, m_final)
end
total_final = sum(state.bed_mass[1:jmax, :, :])
expected = jmax * mf.nlayers * mf.layer_thickness * ρs * (1 - mf.porosity)
@printf("  TOTAL: %.1f kg/m  (expected %.1f, delta %.2e)\n",
        total_final, expected, total_final - expected)

# Surface d50 summary
d50_final = d50_hist[end, :]
@printf("\nSurface d50: mean=%.3f mm  min=%.3f  max=%.3f\n",
        sum(d50_final)/jmax, minimum(d50_final), maximum(d50_final))

# =============================================================================
# Save snapshots as .txt (read by thermal_seasonal_1yr_plot.py)
# =============================================================================
tag = "thermal_seasonal_1yr"
writedlm(joinpath(outdir, "$(tag)_x.txt"),      state.xb[1:jmax])
writedlm(joinpath(outdir, "$(tag)_zb.txt"),     zb_hist)
writedlm(joinpath(outdir, "$(tag)_zbhard.txt"), zbhard_hist)
writedlm(joinpath(outdir, "$(tag)_ALT.txt"),    ALT_hist)
writedlm(joinpath(outdir, "$(tag)_d50.txt"),    d50_hist)
writedlm(joinpath(outdir, "$(tag)_Tair.txt"),   Tair_snap)
writedlm(joinpath(outdir, "$(tag)_Twater.txt"), Twater_snap)
writedlm(joinpath(outdir, "$(tag)_days.txt"),   days_snap)
writedlm(joinpath(outdir, "$(tag)_vol.txt"),    vol_hist)
writedlm(joinpath(outdir, "$(tag)_z0.txt"),     z0[1:jmax])
println("wrote snapshot .txt files: ", outdir, "/", tag, "_*.txt")
plotter = joinpath(CSHORE_PATH, "examples", "thermal_seasonal_1yr_plot.py")
println("next: python ", plotter)
