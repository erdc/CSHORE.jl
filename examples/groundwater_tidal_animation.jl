#!/usr/bin/env julia
#==============================================================================
groundwater_tidal_animation.jl
Demonstrate beach groundwater response to tidal forcing.

Two M2 tidal cycles (T ≈ 12.42 h, A = 0.80 m) are imposed as the still-water
level boundary condition over a sandy beach/dune profile.  The groundwater
model (nonlinear Boussinesq + Van Genuchten) propagates the tidal signal
inland, producing a lagged, attenuated oscillation.

Output: groundwater_tidal_animation.gif
Panels:
  Top:    cross-shore profile with bed (black), static SWL (blue dashed),
          tidal SWL (solid blue), and water table (green).
  Bottom: volumetric surface moisture θ from the Van Genuchten retention curve.

Run:
  julia --project examples/groundwater_tidal_animation.jl
==============================================================================#

using CSHORE
using NCDatasets
using CairoMakie
using Printf
using Dates

# ── 1.  Simulation parameters ─────────────────────────────────────────────────
const DX    = 2.0          # grid spacing (m)
const DT_BC = 1800.0       # BC window (s) — 30 min windows = 48 per tidal cycle
const T_M2  = 44712.0      # M2 period (s) = 12.42 h
const N_CYC = 2            # number of tidal cycles
const A_TIDE= 0.80         # tidal amplitude (m) — 1.6 m range
const H0    = 2.5          # offshore Hrms at mid-tide (m)
const TP    = 12.0         # peak period (s)
const MEAN_SWL = 0.0       # mean sea level (m)

const T_TOTAL = N_CYC * T_M2                  # total simulation time (s)
const N_WIN   = floor(Int, T_TOTAL / DT_BC)   # number of BC windows
const T_WIN   = range(0.0, T_TOTAL, length=N_WIN + 1)   # window edge times

# ── 2.  Profile: beach + dune ─────────────────────────────────────────────────
# beach_dune_profile returns (x, z) vectors
xp, zp = beach_dune_profile(
    offshore_depth = 5.0,
    offshore_dist  = 400.0,
    beach_slope    = 0.04,
    beach_width    = 30.0,
    dune_height    = 3.0,
    dune_width     = 15.0,
    upland_width   = 80.0,
    dx             = DX,
)

nn = length(xp)

# ── 3.  Tidal boundary conditions ─────────────────────────────────────────────
# swl at each window start (sin: starts at 0, goes +ve first)
t_bc    = collect(T_WIN)
swl_vec = MEAN_SWL .+ A_TIDE .* sin.(2π .* t_bc ./ T_M2)
n_bc    = length(t_bc)

# ── 4.  Groundwater configuration ─────────────────────────────────────────────
# Medium beach sand defaults (Carsel & Parrish 1988)
gw_cfg = GroundwaterConfig(
    K           = 1.5e-3,     # hydraulic conductivity (m/s) — medium sand
    ne          = 0.30,        # drainable porosity (-)
    D           = 4.0,         # aquifer depth below datum (m)
    vg_alpha    = 14.5,        # Van Genuchten α (1/m)
    vg_n        = 2.68,        # Van Genuchten n (-)
    theta_res   = 0.045,
    theta_sat   = 0.38,
    dt_gw       = 30.0,        # Boussinesq sub-step (s)
)

# ── 5.  Build config ──────────────────────────────────────────────────────────
cfg = build_config(
    bathymetry_x = xp,
    bathymetry_z = zp,
    dx           = DX,
    timebc       = t_bc,
    hrmsbc       = fill(H0,  n_bc),
    tpbc         = fill(TP,  n_bc),
    swlbc        = swl_vec,
    wsetbc       = fill(0.0, n_bc),
    wangbc       = fill(0.0, n_bc),
    groundwater  = gw_cfg,
    options      = OptionFlags(
        iprofl = 0,    # fixed bed — we're testing GW physics, not morphology
        iroll  = 1,
        ismooth= 1,
    ),
)

# ── 6.  Run simulation with NetCDF output ─────────────────────────────────────
println("Running $(N_WIN) BC windows ($(round(T_TOTAL/3600, digits=1)) h)...")
outfile = joinpath(@__DIR__, "groundwater_tidal_output.nc")
isfile(outfile) && rm(outfile)

state_final = run_simulation!(cfg;
    outfile           = outfile,
    output_interval_s = DT_BC,     # write every BC window
    write_composition = false,
    write_T_profile   = false,
    write_transport   = false,
)
println("Simulation complete.  NetCDF: $outfile")

# ── 7.  Load output ───────────────────────────────────────────────────────────
ds    = NCDataset(outfile, "r")
x_nc  = Float64.(ds["x"][:])        # (nx,) cross-shore coordinate (m)
t_raw = ds["time"][:]               # NCDatasets may return DateTime or Float64
# Convert to seconds (Float64) regardless of CF convention units
t_nc  = if eltype(t_raw) <: Dates.AbstractTime
    # CF time variable with units like "seconds since 1970-01-01"
    Float64.(Dates.value.(t_raw .- t_raw[1]) ./ 1000)   # ms → s
else
    Float64.(t_raw)
end
zb_nc = Float64.(ds["zb"][:, :])    # (nx, nt)
gw_nc = Float64.(ds["gw_eta"][:, :])
th_nc = Float64.(ds["theta"][:, :])
nt    = length(t_nc)

# Recover tidal SWL at each output time
swl_at_t = MEAN_SWL .+ A_TIDE .* sin.(2π .* t_nc ./ T_M2)

# Initial bed (first snapshot, fixed bed so all identical)
zb0 = zb_nc[:, 1]

close(ds)
println("Loaded $(nt) snapshots, nx=$(length(x_nc)) nodes")

# ── 8.  Build CairoMakie animation ────────────────────────────────────────────
fig = Figure(size=(900, 550), fontsize=13)

ax1 = Axis(fig[1, 1],
    xlabel = "Cross-shore distance (m)",
    ylabel = "Elevation (m)",
    title  = "Beach groundwater — M2 tidal forcing",
    limits = (x_nc[1], x_nc[end], -5.5, 4.5),
)
ax2 = Axis(fig[2, 1],
    xlabel = "Cross-shore distance (m)",
    ylabel = "Volumetric moisture θ (−)",
    limits = (x_nc[1], x_nc[end], 0.0, 0.42),
)

# Time label and tidal-phase gauge (top-right of ax1)
time_txt = Label(fig[1, 2],
    "t = 0.0 h\nSWL = +0.00 m\n(tidal phase = 0°)",
    width  = 140,
    halign = :left,
    valign = :top,
    tellheight = false,
)

# Static elements
lines!(ax1, x_nc, zb0; color=:black, linewidth=2.5, label="Bed")
hlines!(ax1, [MEAN_SWL]; color=(:blue, 0.35), linestyle=:dash,
        linewidth=1.2, label="Mean SWL")
axislegend(ax1; position=:rt, framevisible=false, labelsize=11)

# Observable-driven dynamic lines
gw_obs  = Observable(gw_nc[:, 1])
th_obs  = Observable(th_nc[:, 1])
swl_obs = Observable(fill(swl_at_t[1], length(x_nc)))

lines!(ax1, x_nc, swl_obs; color=:royalblue,  linewidth=2.0, label="Tidal SWL")
lines!(ax1, x_nc, gw_obs;  color=:seagreen,   linewidth=2.5, label="Water table η")

# Fill between bed and water table (tidal prism shading)
band!(ax1, x_nc, Observable(zb0), gw_obs;
    color = (:skyblue, 0.45),
)

# Moisture panel
lines!(ax2, x_nc, th_obs; color=:darkorange, linewidth=2.0)
band!(ax2, x_nc, Observable(zeros(length(x_nc))), th_obs;
    color = (:orange, 0.3))

hlines!(ax2, [gw_cfg.theta_sat]; color=(:blue, 0.5), linestyle=:dash,
        linewidth=1.2, label="θ_sat = $(gw_cfg.theta_sat)")
hlines!(ax2, [gw_cfg.theta_res]; color=(:gray, 0.5), linestyle=:dot,
        linewidth=1.2, label="θ_res = $(gw_cfg.theta_res)")
axislegend(ax2; position=:rt, framevisible=false, labelsize=11)

# ── 9.  Record frames ─────────────────────────────────────────────────────────
outgif = joinpath(@__DIR__, "groundwater_tidal_animation.gif")
println("Recording animation → $outgif")

record(fig, outgif, 1:nt; framerate=8) do i
    gw_obs[]  = gw_nc[:, i]
    th_obs[]  = th_nc[:, i]
    swl_obs[] = fill(swl_at_t[i], length(x_nc))

    t_h     = t_nc[i] / 3600.0
    phase_d = mod(360.0 * t_nc[i] / T_M2, 360.0)
    time_txt.text[] = @sprintf("t = %.2f h\nSWL = %+.2f m\nPhase = %.0f°",
                               t_h, swl_at_t[i], phase_d)
end

println("Done!  Animation saved to: $outgif")
