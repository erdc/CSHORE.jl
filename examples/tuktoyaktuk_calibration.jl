#!/usr/bin/env julia
#=============================================================================
tuktoyaktuk_calibration.jl — Calibration sweep for Tuktoyaktuk hindcast

Runs multiple cases varying:
  - ALT depth (via increased thermal diffusivity / alt_max)
  - Sediment transport efficiency (effb, efff)
  - Diffusion rate

Compares each against the measured 2024 ArcticDEM profile.
Uses d50=0.175mm (constant, same as original hindcast).
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
import CairoMakie, MAT
using Printf, Statistics

OUTDIR = joinpath(@__DIR__, "movie_output", "tuktoyaktuk_calibration")
mkpath(OUTDIR)
HB_DIR = "/Users/rdchlntc/Documents/GitHub/cshore-hardbottom"

# ============================================================================
# LOAD DATA (same for all runs)
# ============================================================================
println("Loading data...")
prof = MAT.matread(joinpath(HB_DIR, "bathy_topo_profiles_interpolated.mat"))
x_raw = Float64.(vec(prof["x"]))
z_2004 = Float64.(vec(prof["z_2004"]))
z_2024 = Float64.(vec(prof["z_2024"]))

dx = 1.0
x = collect(x_raw[1]:dx:x_raw[end])
z_init = [CSHORE.interp1(x_raw, z_2004, xi) for xi in x]
# Replace NaN in measured 2024 with the 2004 values (no data = assume unchanged)
z_2024_clean = copy(z_2024)
for i in eachindex(z_2024_clean)
    if isnan(z_2024_clean[i]); z_2024_clean[i] = z_2004[i]; end
end
z_meas = [CSHORE.interp1(x_raw, z_2024_clean, xi) for xi in x]
np = length(x)

fdata = MAT.matread(joinpath(HB_DIR, "forcing_2004_2025.mat"))["forcing"]
Hs_raw = Float64.(vec(fdata["wave_height"])) .* 1.4   # 1.4x scale
Tp_raw = Float64.(vec(fdata["wave_period"]))
wl_raw = Float64.(vec(fdata["water_level"]))
# Limit to 10 years for faster calibration sweeps
n_hours_full = length(Hs_raw)
n_hours = min(n_hours_full, 10 * 365 * 24)  # ~10 years

Hs_raw[isnan.(Hs_raw)] .= 0.0
Tp_raw[isnan.(Tp_raw)] .= 6.0
wl_raw[isnan.(wl_raw)] .= 0.0
Tp_raw = [hs > 0.01 ? clamp(tp, 3.0, 15.0) : 6.0 for (hs, tp) in zip(Hs_raw, Tp_raw)]

Hs_raw = Hs_raw[1:n_hours]
Tp_raw = Tp_raw[1:n_hours]
wl_raw = wl_raw[1:n_hours]
timebc = Float64[(i-1) * 3600.0 for i in 1:n_hours]
hrmsbc = Hs_raw ./ sqrt(2)
tpbc   = Float64.(Tp_raw)
swlbc  = Float64.(wl_raw)

year_s = 365.25 * 86400.0
T_air   = Float64[12.0 * sin(2π * timebc[i] / year_s - π/2) - 9.0 for i in 1:n_hours]
T_water = Float64[ 4.0 * max(0.0, sin(2π * timebc[i] / year_s - π/2)) + 0.5 for i in 1:n_hours]

println("  Profile: $np nodes, Forcing: $n_hours hours")
println("  Hs max: $(round(maximum(Hs_raw), digits=2))m, SWL range: $(round(minimum(swlbc),digits=2))–$(round(maximum(swlbc),digits=2))m")

# ============================================================================
# CALIBRATION CASES
# ============================================================================
cases = [
    # (label, alt_max, k_thawed, effb, efff, D_base, description)
    ("baseline",      1.5, 1.2, 0.005, 0.010, 0.02, "Original hindcast params"),
    ("deeper_ALT",    3.0, 2.0, 0.005, 0.010, 0.02, "Deeper ALT (alt_max=3, k_thawed=2)"),
    ("deeper+eff",    3.0, 2.0, 0.008, 0.015, 0.02, "Deeper ALT + higher transport eff"),
    ("deeper+eff2",   3.0, 2.0, 0.010, 0.020, 0.02, "Deeper ALT + even higher eff"),
    ("deep+eff+diff", 3.0, 2.0, 0.010, 0.020, 0.05, "Deep ALT + high eff + more diffusion"),
    ("max_ALT",       5.0, 3.0, 0.010, 0.020, 0.05, "Max ALT (5m) + high eff + diffusion"),
]

# ============================================================================
# RUN SWEEP
# ============================================================================
results = []

for (label, alt_max, k_thawed, effb, efff, D_base, desc) in cases
    println("\n" * "="^60)
    println("  CASE: $label — $desc")
    println("="^60)

    sed = make_sediment(d50=0.175e-3, effb=effb, efff=efff, slp=0.5, blp=1e-3, tanphi=0.63)
    mf = MultifractionConfig(grain_sizes=[0.175e-3], initial_fractions=[1.0],
        nlayers=3, layer_thickness=0.1, porosity=0.4, n_pickup_smooth=15)

    thermal_cfg = ThermalConfig(
        nz=100, dz=0.05, T_init=-2.0, T_lower=-15.0,
        moisture=0.7, k_frozen=2.0, k_thawed=k_thawed,
        C_frozen=1.8e6, C_thawed=2.5e6,
        alt_min=0.3, alt_max=alt_max,
    )

    diff_cfg = DiffusionConfig(D_base=D_base, critical_slope=0.5, slope_exponent=2.0,
        critical_factor=5.0, max_diffusivity=0.1, thermal_control=false)

    cfg = build_config(
        dx=dx, bathymetry_x=x, bathymetry_z=copy(z_init), friction=0.015,
        timebc=timebc, tpbc=tpbc, hrmsbc=hrmsbc, swlbc=swlbc,
        options=OptionFlags(iprofl=1), sediment=sed, multifraction=mf,
        gamma=0.8, diffusion=diff_cfg,
        thermal=thermal_cfg, thermal_time=timebc, T_air=T_air, T_water=T_water,
    )

    @time state = run_simulation!(cfg)
    jmax = state.jmax[1]

    # Compute RMSE against measured 2024 in the active zone, skipping NaN
    active = findall(j -> x[j] > 400.0 && j ≤ jmax && !isnan(z_meas[j]), 1:np)
    if !isempty(active)
        diffs = [state.zb[j, 1] - z_meas[j] for j in active]
        rmse = sqrt(mean(diffs.^2))
        bias = mean(diffs)
        max_err = maximum(abs.(diffs))
    else
        rmse = NaN; bias = NaN; max_err = NaN
    end

    @printf("  jr=%d, RMSE=%.3fm, bias=%.3fm, max_err=%.3fm\n", state.jr, rmse, bias, max_err)
    push!(results, (; label, desc, state, jmax, rmse, bias, max_err,
                      alt_max, k_thawed, effb, efff, D_base))
end

# ============================================================================
# COMPARISON PLOT
# ============================================================================
println("\nGenerating comparison plot...")

colors = CairoMakie.cgrad(:viridis, length(results); categorical=true)

fig = CairoMakie.Figure(size=(1200, 800))

# Panel 1: Full profiles
ax1 = CairoMakie.Axis(fig[1, 1:2], xlabel="x (m)", ylabel="z (m)",
    title="Tuktoyaktuk Calibration: Model vs Measured 2024")
CairoMakie.lines!(ax1, x, z_init, color=:black, linestyle=:dash, linewidth=0.8, label="Initial (2004)")
CairoMakie.lines!(ax1, x, z_meas, color=:red, linewidth=2.0, linestyle=:dot, label="Measured (2024)")
for (i, r) in enumerate(results)
    CairoMakie.lines!(ax1, x[1:r.jmax], r.state.zb[1:r.jmax, 1],
        color=colors[i], linewidth=1.3, label=r.label)
end
CairoMakie.axislegend(ax1, position=:lt, labelsize=8)

# Panel 2: Nearshore/bluff zoom
ax2 = CairoMakie.Axis(fig[2, 1], xlabel="x (m)", ylabel="z (m)",
    title="Beach + Bluff Detail")
CairoMakie.lines!(ax2, x, z_init, color=:black, linestyle=:dash, linewidth=0.8)
CairoMakie.lines!(ax2, x, z_meas, color=:red, linewidth=2.0, linestyle=:dot)
for (i, r) in enumerate(results)
    CairoMakie.lines!(ax2, x[1:r.jmax], r.state.zb[1:r.jmax, 1],
        color=colors[i], linewidth=1.5)
end
CairoMakie.xlims!(ax2, 550, 830)
CairoMakie.ylims!(ax2, -3, 10)

# Panel 3: RMSE bar chart
ax3 = CairoMakie.Axis(fig[2, 2], xlabel="RMSE (m)", ylabel="",
    title="Fit Quality (lower = better)")
labels = [r.label for r in results]
rmses = [r.rmse for r in results]
CairoMakie.barplot!(ax3, 1:length(results), rmses, direction=:x,
    color=[colors[i] for i in 1:length(results)])
CairoMakie.Axis(fig[2, 2]).yticks = (1:length(results), labels)
for (i, r) in enumerate(results)
    CairoMakie.text!(ax3, rmses[i] + 0.02, Float64(i);
        text=@sprintf("%.2f m", rmses[i]), fontsize=9, align=(:left, :center))
end

outpath = joinpath(OUTDIR, "calibration_comparison.png")
CairoMakie.save(outpath, fig)
println("Saved: $outpath")

# Summary table
println("\n" * "="^80)
println("CALIBRATION SUMMARY")
println("="^80)
@printf("%-18s %-6s %-6s %-6s %-6s %-6s %-8s %-8s\n",
    "Case", "ALTmx", "k_th", "effb", "efff", "D_b", "RMSE", "Bias")
println("-"^80)
for r in results
    @printf("%-18s %-6.1f %-6.1f %-6.3f %-6.3f %-6.2f %-8.3f %-8.3f\n",
        r.label, r.alt_max, r.k_thawed, r.effb, r.efff, r.D_base, r.rmse, r.bias)
end
best = argmin([r.rmse for r in results])
println("\nBest fit: $(results[best].label) (RMSE = $(round(results[best].rmse, digits=3)) m)")
println("Done!")
