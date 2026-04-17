#==============================================================================
egmond_1998_storm.jl — Egmond aan Zee Oct 1998 storm response.

The Egmond experiment (Ruessink et al. 2001; van Rijn et al. 2002) is a
classic Dutch field dataset used to validate process-based coastal
morphodynamic models. The October 1998 storm at Egmond aan Zee (North
Sea coast) drove significant bar migration and beach erosion that was
surveyed before, during, and after the event.

This script uses the XBeach skillbed input files for the "T_0" case,
which is the reference initial profile, fetched from:
https://svn.oss.deltares.nl/repos/xbeach/skillbed/input/Egmond/T_0/
  - bed.dep, x.grd : 354-node variable-resolution profile, -18 to +22 m
  - jonswap.txt    : 37.3-hour hourly wave climate (Hs=2.7-5.2 m, Tp=7-14 s)
  - tide.txt       : Time-varying SWL (-0.5 to +2.1 m)

EXPECTED BEHAVIOR (from published Egmond studies):
  - Offshore bar migrates landward ~10-30 m during storm peak
  - Significant beach erosion at the dune foot (~1-2 m vertical)
  - Over-topping likely if storm tide + wave runup exceed crest

CITATION:
  Ruessink, B.G., Miles, J.R., Feddersen, F., Guza, R.T., & Elgar, S.
  (2001). Modeling the alongshore current on barred beaches. J. Geophys.
  Res., 106 (C10), 22451-22463.

  van Rijn, L.C., Walstra, D.J.R., Grasmeijer, B., Sutherland, J.,
  Pan, S., & Sierra, J.P. (2003). The predictability of cross-shore bed
  evolution of sandy beaches at the time scale of storms and seasons
  using process-based profile models. Coast. Eng., 47, 295-327.

NOTES ON LIMITATIONS:
  - The XBeach skillbed data provides the INITIAL profile and the FORCING
    (waves + tide) only; measured POST-STORM profile is not bundled here.
  - For publication-grade validation, digitise or obtain the observed
    post-storm bathymetry from Ruessink et al. 2001 Fig. 2 or the MICORE
    / COMCOAST datasets.
  - Bed friction is approximate (XBeach uses Manning's n, CSHORE uses f_b²).
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, DelimitedFiles
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

const DATADIR = joinpath(@__DIR__, "Egmond_T0")

# ------------------------------------------------------------------
# 1. Load bathymetry (variable-resolution XBeach grid → uniform CSHORE grid)
# ------------------------------------------------------------------
x_raw = vec(readdlm(joinpath(DATADIR, "x.grd")))
z_raw = vec(readdlm(joinpath(DATADIR, "bed.dep")))

# CSHORE requires uniform dx. Interpolate onto 2 m uniform grid.
DX = 2.0
x = collect(first(x_raw):DX:last(x_raw))

function linear_interp(xp::Vector{Float64}, zp::Vector{Float64}, xi::Float64)
    xi <= xp[1] && return zp[1]
    xi >= xp[end] && return zp[end]
    i = searchsortedlast(xp, xi)
    i = clamp(i, 1, length(xp)-1)
    w = (xi - xp[i]) / (xp[i+1] - xp[i])
    return (1-w)*zp[i] + w*zp[i+1]
end

z0 = [linear_interp(x_raw, z_raw, xi) for xi in x]

println("=== Egmond Oct 1998 Storm — profile ===")
@printf("Original grid:       %d nodes, dx = %.1f to %.1f m\n",
        length(x_raw), minimum(diff(x_raw)), maximum(diff(x_raw)))
@printf("Interpolated grid:   %d nodes, uniform dx = %.1f m\n", length(x), DX)
@printf("Cross-shore extent:  %.1f → %.1f m\n", x[1], x[end])
@printf("Elevation:           %.2f m (offshore) → %.2f m (dune top)\n",
        z0[1], maximum(z0))

# ------------------------------------------------------------------
# 2. Load wave and tide time series
# ------------------------------------------------------------------
# jonswap.txt: columns are Hm0, Tp, angle, gamma, s, duration, fnyq
# Each row is one BC window with a duration
wave_raw = readdlm(joinpath(DATADIR, "jonswap.txt"))
Hm0_series = wave_raw[:, 1]
fp_series  = 1.0 ./ wave_raw[:, 2]        # fp = 1/Tp in XBeach jonswap
Tp_series  = wave_raw[:, 2]
ang_series = wave_raw[:, 3] .- 270.0      # XBeach uses nautical (270=shore-normal)
dur_series = wave_raw[:, 6]

# Build cumulative time grid (start of each window)
timebc = [0.0; cumsum(dur_series)]
ntimes = length(timebc)

# Hm0 is at each window start; duplicate last value to match ntimes
Hm0_bc = [Hm0_series; Hm0_series[end]]
Tp_bc  = [Tp_series;  Tp_series[end]]
ang_bc = [ang_series; ang_series[end]]

# Convert Hm0 → Hrms (Rayleigh): Hrms = Hm0/√2
Hrms_bc = Hm0_bc ./ sqrt(2.0)

# Tide time series
tide_raw = readdlm(joinpath(DATADIR, "tide.txt"))
tide_t = tide_raw[:, 1]
tide_z = tide_raw[:, 2]

# Interpolate tide onto the same timebc grid
swl_bc = [linear_interp(tide_t, tide_z, t) for t in timebc]

@printf("\n=== Forcing (from XBeach skillbed data) ===\n")
@printf("Duration:      %.1f hr  (%d BC windows)\n",
        timebc[end]/3600, ntimes)
@printf("Hm0 range:     %.2f – %.2f m\n", minimum(Hm0_series), maximum(Hm0_series))
@printf("Tp range:      %.2f – %.2f s\n", minimum(Tp_series), maximum(Tp_series))
@printf("SWL range:     %.2f – %.2f m (storm surge)\n",
        minimum(tide_z), maximum(tide_z))
@printf("Peak wave:     Hm0 = %.2f m at hour %.1f\n",
        maximum(Hm0_series),
        timebc[argmax(Hm0_series)]/3600)

# ------------------------------------------------------------------
# 3. Run CSHORE with full physics
# ------------------------------------------------------------------
# d50 = 0.25 mm (from Egmond/T_0 params.txt)
d50 = 0.25e-3

mf = MultifractionConfig(
    grain_sizes = [d50],
    nlayers = 3,
    layer_thickness = 0.3,
    porosity = 0.4,
    initial_fractions = [1.0],
)

# Approximate friction: XBeach uses Manning n=0.02, CSHORE uses f_b².
# Manning → Chezy → f_b via approximation gives f_b ≈ 0.003 for sandy beach.
cfg = build_config(
    dx = DX,
    bathymetry_x = x,
    bathymetry_z = copy(z0),
    friction = 0.003,
    timebc = timebc,
    tpbc = Tp_bc,
    hrmsbc = Hrms_bc,
    swlbc = swl_bc,
    wangbc = ang_bc,
    options = OptionFlags(
        iprofl = 1,
        iangle = abs(maximum(abs, ang_bc)) > 1.0 ? 1 : 0,
        iover  = 1,      # overtopping likely during storm peak
        iasym  = 1,      # Ruessink skewness — essential for bar migration
        iroll  = 1,      # roller for better surf zone dynamics
    ),
    sediment = make_sediment(d50=d50, sporo=0.4),
    multifraction = mf,
    rcrest = maximum(z0),   # dune crest
    facSK = 1.0,
    max_dzb_per_step = 0.05,
)

println("\n=== Running CSHORE for Egmond storm ($(round(timebc[end]/3600, digits=1)) hr) ===")
state = initialize_state(cfg)
apply_initial_bathymetry!(state, cfg)
compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

# Snapshot storage (every 4 hours)
snap_interval = 4
snap_times = Float64[]
snap_profiles = Vector{Vector{Float64}}()
snap_hrms = Vector{Vector{Float64}}()

t0 = time()
for itime in 1:(ntimes - 1)
    step_bc_window!(state, cfg, itime)
    if itime % snap_interval == 0 || itime == ntimes - 1
        push!(snap_times, state.time / 3600)
        push!(snap_profiles, copy(state.zb[1:state.jmax[1], 1]))
        push!(snap_hrms, copy(state.hrms[1:state.jmax[1]]))
    end
end
elapsed = time() - t0
@printf("Simulation complete (wall time: %.1f s)\n", elapsed)

jm = state.jmax[1]
xp = state.xb[1:jm]
zb_final = state.zb[1:jm, 1]
dzb = zb_final .- z0[1:jm]

# ------------------------------------------------------------------
# 4. Diagnostics
# ------------------------------------------------------------------
# Surf zone ~ x = 800-1300 m where bars typically are in Egmond
surf_mask = (xp .>= 800.0) .& (xp .<= 1400.0)
@printf("\n=== Morphology Response ===\n")
@printf("Max erosion:       %+.3f m at x = %.1f m\n",
        minimum(dzb[surf_mask]), xp[surf_mask][argmin(dzb[surf_mask])])
@printf("Max accretion:     %+.3f m at x = %.1f m\n",
        maximum(dzb[surf_mask]), xp[surf_mask][argmax(dzb[surf_mask])])
@printf("Surf-zone RMSE:    %.3f m\n",
        sqrt(sum(dzb[surf_mask].^2) / count(surf_mask)))

# Volume in inner surf zone — onshore transport index
dune_mask = (xp .>= 1400.0) .& (xp .<= 1620.0)
dune_vol = sum(dzb[dune_mask]) * DX
@printf("Dune-region volume change:  %+.2f m³/m\n", dune_vol)

# ------------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1200, 1200), backgroundcolor=:white)

# Panel 1: Wave forcing time series
ax1 = CM.Axis(fig[1,1]; ylabel = "Hm0 (m) / SWL (m)",
              title = "Egmond Oct 1998 storm — $(round(timebc[end]/3600, digits=1)) hr XBeach skillbed forcing")
t_hr = timebc ./ 3600
CM.lines!(ax1, t_hr, Hm0_bc; color=:blue, linewidth=2, label="Hm0")
CM.lines!(ax1, t_hr, swl_bc; color=:cyan, linewidth=2, label="SWL")
CM.axislegend(ax1; position=:lt)
CM.hidexdecorations!(ax1; grid=false)

# Panel 2: Profile evolution snapshots
ax2 = CM.Axis(fig[2,1]; ylabel = "Elevation (m)",
              title = "Profile evolution (focus on surf zone)")
CM.lines!(ax2, xp, z0[1:jm];
          color=:gray, linewidth=1.5, linestyle=:dash, label="Initial (XBeach T_0)")
colors = CM.cgrad(:viridis, length(snap_profiles); categorical=true)
for (i, (t_snap, prof)) in enumerate(zip(snap_times, snap_profiles))
    CM.lines!(ax2, xp, prof;
              color=colors[i], linewidth=1.5,
              label=@sprintf("t = %.1f h", t_snap))
end
CM.xlims!(ax2, 700, 1620)
CM.ylims!(ax2, -5, 10)
CM.axislegend(ax2; position=:lt, labelsize=9)
CM.hidexdecorations!(ax2; grid=false)

# Panel 3: Net bed change
ax3 = CM.Axis(fig[3,1]; ylabel = "Bed change Δzb (m)")
CM.lines!(ax3, xp, dzb; color=:red, linewidth=2)
CM.hlines!(ax3, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.xlims!(ax3, 700, 1620)
CM.hidexdecorations!(ax3; grid=false)

# Panel 4: Wave height snapshots
ax4 = CM.Axis(fig[4,1]; xlabel = "Cross-shore distance (m)",
              ylabel = "Hrms (m)",
              title = "Wave height across profile at snapshot times")
for (i, (t_snap, hrms_snap)) in enumerate(zip(snap_times, snap_hrms))
    CM.lines!(ax4, xp, hrms_snap;
              color=colors[i], linewidth=1.5,
              label=@sprintf("t = %.1f h", t_snap))
end
CM.xlims!(ax4, 700, 1620)
CM.axislegend(ax4; position=:rt, labelsize=9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_field_egmond_1998.png")
CM.save(outpath, fig; px_per_unit=2)
println("\nSaved figure: $outpath")
