#!/usr/bin/env julia
#=============================================================================
tuktoyaktuk_hindcast.jl — 20-year Tuktoyaktuk hindcast using CSHORE.jl

Inputs pulled directly from cshore-hardbottom/hindcast_2004_2024_with_diffusion.jl:
  - Profile: bathy_topo_profiles_interpolated.mat (measured 2004 cross-shore)
  - Forcing: forcing_2004_2025.mat (NN-transformed waves + water level, hourly)
  - Parameters: calibrated d50, gamma, efficiencies, diffusion, thermal
  - Wave height scaling: 1.4x (to account for NN under-prediction)
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
import CairoMakie, NCDatasets, Dates, MAT
using Printf, Statistics

OUTDIR = joinpath(@__DIR__, "movie_output", "tuktoyaktuk_hindcast")
mkpath(OUTDIR)
HB_DIR = "/Users/rdchlntc/Documents/GitHub/cshore-hardbottom"

# ============================================================================
# 1. LOAD PROFILE from bathy_topo_profiles_interpolated.mat
# ============================================================================
println("Loading profile...")
prof = MAT.matread(joinpath(HB_DIR, "bathy_topo_profiles_interpolated.mat"))
x_raw = Float64.(vec(prof["x"]))
z_2004 = Float64.(vec(prof["z_2004"]))
z_2024 = Float64.(vec(prof["z_2024"]))
println("  Profile: $(length(x_raw)) pts, x ∈ [$(round(x_raw[1],digits=0)), $(round(x_raw[end],digits=0))] m")
println("  z_2004 ∈ [$(round(minimum(z_2004),digits=2)), $(round(maximum(z_2004),digits=2))] m")

# Interpolate to uniform grid
dx = 1.0
x = collect(x_raw[1]:dx:x_raw[end])
z = [CSHORE.interp1(x_raw, z_2004, xi) for xi in x]
np = length(x)
shore_idx = findfirst(zi -> zi ≥ 0.0, z)
println("  Grid: $np nodes at dx=$dx m, shoreline at x ≈ $(shore_idx !== nothing ? round(x[shore_idx],digits=0) : "?") m")

# ============================================================================
# 2. LOAD FORCING from forcing_2004_2025.mat
# ============================================================================
println("\nLoading forcing...")
fdata = MAT.matread(joinpath(HB_DIR, "forcing_2004_2025.mat"))["forcing"]
Hs_raw = Float64.(vec(fdata["wave_height"]))      # NN-transformed nearshore Hs
Tp_raw = Float64.(vec(fdata["wave_period"]))       # NN-transformed nearshore Tp
wl_raw = Float64.(vec(fdata["water_level"]))       # tide + surge
n_hours = length(Hs_raw)

# Wave height scaling factor (from hindcast_2004_2024_with_diffusion.jl line 301)
WAVE_HEIGHT_SCALE = 2.0
Hs_scaled = Hs_raw .* WAVE_HEIGHT_SCALE

# Replace NaN with 0 (ice-covered periods)
Hs_scaled[isnan.(Hs_scaled)] .= 0.0
Tp_raw[isnan.(Tp_raw)] .= 6.0
wl_raw[isnan.(wl_raw)] .= 0.0
# Clamp Tp
Tp_clamped = [hs > 0.01 ? clamp(tp, 3.0, 15.0) : 6.0 for (hs, tp) in zip(Hs_scaled, Tp_raw)]

# Build time vector (hourly from Jan 1 2004)
timebc = Float64[(i-1) * 3600.0 for i in 1:n_hours]
hrmsbc = Hs_scaled ./ sqrt(2)   # Hs → Hrms
tpbc   = Float64.(Tp_clamped)
swlbc  = Float64.(wl_raw)

valid = Hs_scaled .> 0.01
println("  Hours: $n_hours ($(round(n_hours/24/365.25, digits=1)) years)")
println("  Hs (scaled 1.4x): mean=$(round(mean(Hs_scaled[valid]),digits=3))m, max=$(round(maximum(Hs_scaled),digits=3))m")
println("  Hrms to CSHORE: max=$(round(maximum(hrmsbc),digits=3))m")
println("  Water level: $(round(minimum(swlbc),digits=3))–$(round(maximum(swlbc),digits=3)) m")
println("  Open water: $(round(sum(valid)/n_hours*100, digits=1))%")

# ============================================================================
# 3. SEDIMENT — calibrated from hindcast (d50=0.175mm)
# ============================================================================
d50_cal = 0.1e-3   # calibrated grain size (mm → m)
sed = make_sediment(d50=d50_cal, effb=0.005, efff=0.01, slp=0.5, blp=1e-3, tanphi=0.63)
mf = MultifractionConfig(grain_sizes=[d50_cal], initial_fractions=[1.0],
    nlayers=3, layer_thickness=0.1, porosity=0.4, n_pickup_smooth=15)
println("\nSediment: d50=$(d50_cal*1e3)mm, effb=0.005, efff=0.01, slp=0.5, gamma=0.8")

# ============================================================================
# 4. THERMAL — calibrated parameters
# ============================================================================
thermal_cfg = ThermalConfig(
    nz=100, dz=0.05, T_init=-2.0, T_lower=-15.0,
    moisture=0.7, k_frozen=2.0, k_thawed=1.2,
    C_frozen=1.8e6, C_thawed=2.5e6,
    alt_min=0.1, alt_max=2.5,
)

# Temperature: seasonal from forcing or synthetic
year_s = 365.25 * 86400.0
T_air   = [12.0 * sin(2π * timebc[i] / year_s - π/2) - 9.0 for i in 1:n_hours]  # ~-21 to +3
T_water = [ 4.0 * max(0.0, sin(2π * timebc[i] / year_s - π/2)) + 0.5 for i in 1:n_hours]
println("Thermal: T_air ∈ [$(round(minimum(T_air),digits=0)), $(round(maximum(T_air),digits=0))] °C, moisture=0.7")

# ============================================================================
# 5. HILLSLOPE DIFFUSION — calibrated from hindcast
# ============================================================================
diff_cfg = DiffusionConfig(
    D_base=0.02, critical_slope=0.5, slope_exponent=2.0,
    critical_factor=5.0, max_diffusivity=0.1,
    thermal_control=false,  # ALT constrains via hardbottom already
)
println("Diffusion: D_base=0.02, S_c=0.5, max_D=0.1, thermal_control=false")

# ============================================================================
# 6. BUILD & RUN
# ============================================================================
opts = OptionFlags(iprofl=1)
output_interval_s = 7.0 * 24.0 * 3600.0   # weekly snapshots
nc_path = joinpath(OUTDIR, "tuktoyaktuk_20yr.nc")

cfg = build_config(
    dx=dx, bathymetry_x=x, bathymetry_z=z, friction=0.015,
    timebc=timebc, tpbc=tpbc, hrmsbc=hrmsbc, swlbc=swlbc,
    options=opts, sediment=sed, multifraction=mf,
    gamma=0.8,
    diffusion=diff_cfg,
    thermal=thermal_cfg, thermal_time=timebc, T_air=T_air, T_water=T_water,
)

println("\nRunning $(round(n_hours/24/365.25, digits=1))-year hindcast ($n_hours BC steps)...")
@time state = run_simulation!(cfg; outfile=nc_path, output_interval_s=output_interval_s)
jmax = state.jmax[1]
println("  jmax=$jmax, jr=$(state.jr)")

# ============================================================================
# 7. OUTPUTS
# ============================================================================
println("\nGenerating plots...")
save_figure(plot_profile(x, z; title="Tuktoyaktuk 2004 Profile (measured)", swl=0.0),
    joinpath(OUTDIR, "01_initial_profile.png"))
save_figure(plot_profile_evolution(nc_path; title="Tuktoyaktuk Hindcast (2004–2024)"),
    joinpath(OUTDIR, "02_profile_evolution.png"))
save_figure(plot_hovmoller(nc_path; var=:zb, title="Bed Elevation"),
    joinpath(OUTDIR, "03_pcolor_zb.png"))
save_figure(plot_hovmoller(nc_path; var=:hrms, title="Wave Height (Hrms)"),
    joinpath(OUTDIR, "04_pcolor_hrms.png"))
save_figure(plot_thermal(nc_path; title="Tuktoyaktuk Permafrost"),
    joinpath(OUTDIR, "05_thermal.png"))

# Comparison with measured 2024 profile
z_2024_interp = [CSHORE.interp1(x_raw, z_2024, xi) for xi in x]
fig_cmp = CairoMakie.Figure(size=(1000, 500))
ax = CairoMakie.Axis(fig_cmp[1,1], xlabel="x (m)", ylabel="z (m)",
    title="Tuktoyaktuk: Model vs Measured (2004→2024)")
CairoMakie.lines!(ax, x, z, color=:black, linestyle=:dash, linewidth=1, label="Initial (2004)")
CairoMakie.lines!(ax, x[1:jmax], state.zb[1:jmax,1], color=:steelblue, linewidth=2, label="Model (2024)")
CairoMakie.lines!(ax, x, z_2024_interp, color=:red, linewidth=1.5, linestyle=:dot, label="Measured (2024)")
CairoMakie.axislegend(ax, position=:lt)
save_figure(fig_cmp, joinpath(OUTDIR, "06_model_vs_measured.png"))

println("\nAll outputs in: $OUTDIR")
println("Done!")
