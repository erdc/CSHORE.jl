#==============================================================================
oysterville_bar_welding.jl — Intertidal sandbar welding, Oysterville WA

Based on the SEDEX2 field campaign (Sandbar-Aeolian-Dune Exchange Experiment,
summer 2016) at Oysterville, WA, USA. Cohn & Ruggiero (2017, JMSE) documented
intertidal bars migrating onshore at 1-10 m/day during summer fair-weather
conditions, eventually welding to the foreshore and driving net beach growth.
Cohn et al. (2018, GRL) extended the analysis to coupled marine/aeolian dune
growth on the same site.

This benchmark reproduces the dynamics at an idealised Oysterville-like
profile under representative Pacific-Northwest summer swell + mixed
semidiurnal tide. The goal is to show CSHORE.jl produces the observed
onshore intertidal-bar migration rate (~few m/day) with a multi-bar
dissipative profile.

SITE CONDITIONS (Cohn & Ruggiero 2017 and references therein)
  - Dissipative, high-energy Pacific NW coast, long straight shoreline
  - Mean grain size D50 ≈ 0.20 mm (well-sorted fine sand)
  - Mean summer Hs ≈ 1.5 m, Tp ≈ 10 s (long-period swell)
  - Tidal range: mixed semidiurnal, ~2.5-3 m (MLLW to MHHW)
  - Typical profile: broad shoreface, 2 subtidal bars (in ~-3 to -5 m NAVD88),
    2 intertidal bars (in ~-1 to +1 m), beach face ~1:50

SYNTHETIC INITIAL PROFILE
  We build an idealised 4-bar dissipative profile consistent with the
  Oysterville bathymetry (figures in Cohn & Ruggiero 2017). The exact
  field bathymetry is not available in this repo; the synthetic profile
  is calibrated to match published cross-section geometry (bar spacing,
  crest depths, terrace slope).

EXPECTED OUTCOME
  Over a 7-day simulation with summer swell and tide, the inner
  intertidal bar should migrate onshore by several meters (consistent
  with Cohn & Ruggiero 2017 Fig. 5 median rate ~2 m/day). The outer
  subtidal bars should remain relatively stationary (reproduced only
  under storm forcing).

CITATIONS
  Cohn, N. & Ruggiero, P. (2017). Beach growth driven by intertidal
  sandbar welding. (Conference / journal; referenced in subsequent
  work.)
  Cohn, N., Ruggiero, P., García-Medina, G., Anderson, D., Serafin, K.A.,
  & Biel, R. (2018). New insights on coastal foredune growth: The
  relative contributions of marine and aeolian processes. Geophysical
  Research Letters, 45, 10,708-10,717.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# 1. Synthetic Oysterville-like 4-bar dissipative profile
# ------------------------------------------------------------------
# Grid: 600 m cross-shore at dx = 1 m.  Offshore at x=0 is -7 m NAVD88,
# shoreline around x=540 m (+3 m backshore). Datum is NAVD88 with MSL ≈ 0.
DX  = 1.0
L   = 600.0
x   = collect(0.0:DX:L)

# Background shoreface: mild exponential rise from -7 m to +3 m
z_bg = @. -7.0 + 10.0 * (x / L)^1.3

# Superimpose 4 Gaussian bars of decreasing amplitude onshore (pre-welding state)
# Positions and amplitudes calibrated to produce a dissipative multi-bar profile
function gaussian_bar(xs, xc, amp, sigma)
    @. amp * exp(-0.5 * ((xs - xc) / sigma)^2)
end

z = copy(z_bg)
# Outer subtidal bar (deep water, ~-4 m)
z .+= gaussian_bar(x, 180.0, 0.8, 30.0)
# Inner subtidal bar (~-2 m)
z .+= gaussian_bar(x, 310.0, 0.6, 25.0)
# Outer intertidal bar (~ MLLW, at -0.5 m)
z .+= gaussian_bar(x, 420.0, 0.45, 18.0)
# Inner intertidal bar (~ MSL, near +0.5 m)
z .+= gaussian_bar(x, 490.0, 0.35, 12.0)

# Beach face slope (1:40) above x=540 rising to a foredune at x=590
# (smoothed with a cubic ramp)
for (i, xi) in enumerate(x)
    if xi > 540.0
        s = (xi - 540.0) / 60.0
        z[i] = max(z[i], 3.0 + 3.0 * s^1.5)  # small foredune to 6 m
    end
end
z0 = copy(z)

println("=== Oysterville WA — intertidal bar welding benchmark ===")
@printf("Grid: %d nodes, dx = %.1f m, extent = %.0f m\n",
        length(x), DX, x[end])
@printf("Elevation: %.2f m NAVD88 (offshore) → %.2f m (foredune)\n",
        z0[1], maximum(z0))

# ------------------------------------------------------------------
# 2. Forcing: 7 days of Pacific-NW summer swell + mixed semidiurnal tide
# ------------------------------------------------------------------
# Mixed semidiurnal tide at Oysterville (approx Willapa Bay entrance):
# M2 amplitude ≈ 1.0 m, K1 amplitude ≈ 0.35 m, S2 amplitude ≈ 0.25 m
# (so range is roughly -1.3 to +1.5 m, ~2.8 m spring range)
tide_fn(t_hr) = (1.00 * sin(2π * t_hr / 12.42) +
                 0.35 * sin(2π * t_hr / 23.93 + π/5) +
                 0.25 * sin(2π * t_hr / 12.00 + π/3))

T_DAYS = 7.0
T_SIM  = T_DAYS * 86400.0        # seconds
N_WIN  = Int(T_DAYS * 24)        # one BC window per hour

timebc_hr = collect(0:N_WIN)
timebc    = Float64.(timebc_hr) .* 3600.0

# Waves: summer diurnal envelope (afternoon wind-sea slightly higher)
Hm0_bc = [1.4 + 0.2 * sin(2π * (t_hr / 24.0) - π/3) +
             0.1 * sin(2π * (t_hr / 168.0))            for t_hr in timebc_hr]
Tp_bc  = [10.0 + 1.5 * sin(2π * (t_hr / 168.0))        for t_hr in timebc_hr]
ang_bc = fill(0.0, length(timebc_hr))                  # shore-normal
swl_bc = [tide_fn(Float64(t_hr))                       for t_hr in timebc_hr]
Hrms_bc = Hm0_bc ./ sqrt(2.0)

@printf("\n=== Forcing — %d day summer record ===\n", Int(T_DAYS))
@printf("Hm0: %.2f – %.2f m (mean %.2f)\n",
        minimum(Hm0_bc), maximum(Hm0_bc), sum(Hm0_bc)/length(Hm0_bc))
@printf("Tp:  %.2f – %.2f s\n", minimum(Tp_bc), maximum(Tp_bc))
@printf("Tide: %+.2f – %+.2f m NAVD88 (range %.2f m)\n",
        minimum(swl_bc), maximum(swl_bc), maximum(swl_bc)-minimum(swl_bc))

# ------------------------------------------------------------------
# 3. Run CSHORE with IASYM=1 (Ruessink skewness drives onshore migration)
# ------------------------------------------------------------------
d50 = 0.20e-3

mf = MultifractionConfig(
    grain_sizes = [d50],
    nlayers = 3,
    layer_thickness = 0.3,
    porosity = 0.4,
    initial_fractions = [1.0],
)

cfg = build_config(
    dx = DX,
    bathymetry_x = x,
    bathymetry_z = copy(z0),
    friction = 0.002,
    timebc = timebc,
    tpbc = Tp_bc,
    hrmsbc = Hrms_bc,
    swlbc = swl_bc,
    wangbc = ang_bc,
    options = OptionFlags(
        iprofl = 1,
        iangle = 0,
        iover  = 1,
        iasym  = 1,   # Ruessink 2012 skewness — KEY for onshore bar migration
        iroll  = 1,
    ),
    sediment = make_sediment(d50=d50, sporo=0.4),
    multifraction = mf,
    rcrest = maximum(z0),
    facSK = 1.0,
    max_dzb_per_step = 0.05,
)

println("\n=== Running CSHORE ($(round(T_SIM/86400,digits=1)) days, hourly BC) ===")
state = initialize_state(cfg)
apply_initial_bathymetry!(state, cfg)
compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

snap_day_stride = 1
snap_times = Float64[]
snap_profiles = Vector{Vector{Float64}}()

t0 = time()
for itime in 1:N_WIN
    step_bc_window!(state, cfg, itime)
    # Snapshot every 24 hours
    if (itime % 24) == 0 || itime == N_WIN
        push!(snap_times, state.time / 86400)
        push!(snap_profiles, copy(state.zb[1:state.jmax[1], 1]))
    end
end
elapsed = time() - t0
@printf("Simulation complete (wall time: %.1f s)\n", elapsed)

jm = state.jmax[1]
xp = state.xb[1:jm]
zb_final = state.zb[1:jm, 1]
dzb = zb_final .- z0[1:jm]

# ------------------------------------------------------------------
# 4. Bar-tracking diagnostic — follow the inner intertidal bar crest
# ------------------------------------------------------------------
function bar_crest_position(xv, zv, xlo, xhi)
    # Centroid of elevation-anomaly-above-background within window.
    # Robust to small local perturbations and returns fractional position.
    mask = (xv .>= xlo) .& (xv .<= xhi)
    any(mask) || return NaN
    xm = xv[mask]
    zm = zv[mask]
    zbg = @. -7.0 + 10.0 * (xm / L)^1.3
    ztilde = zm .- zbg
    # Only count positive anomaly (the bar), above a small threshold
    zpos = max.(ztilde .- 0.05, 0.0)
    wsum = sum(zpos)
    return wsum > 1e-6 ? sum(xm .* zpos) / wsum : NaN
end

# Inner intertidal bar region (around initial center at x=490)
xc_inner = [bar_crest_position(xp, prof, 460.0, 520.0) for prof in snap_profiles]
xc_inner_init = bar_crest_position(xp, z0[1:jm], 460.0, 520.0)

# Outer intertidal bar region (around initial center at x=420)
xc_outer = [bar_crest_position(xp, prof, 390.0, 450.0) for prof in snap_profiles]
xc_outer_init = bar_crest_position(xp, z0[1:jm], 390.0, 450.0)

@printf("\n=== Bar Welding / Foreshore Accretion Response ===\n")
@printf("(Cohn & Ruggiero 2017: intertidal bars welding to foreshore drive beach growth.)\n\n")
@printf("Inner intertidal bar centroid (initial x=%.0f m):\n", xc_inner_init)
for (t, xc) in zip(snap_times, xc_inner)
    Δ = xc - xc_inner_init
    rate = Δ / max(t, eps())
    @printf("  Day %4.1f:  x = %.1f m   Δ = %+5.1f m   rate = %+4.1f m/day\n",
            t, xc, Δ, rate)
end
@printf("Outer intertidal bar centroid (initial x=%.0f m):\n", xc_outer_init)
for (t, xc) in zip(snap_times, xc_outer)
    Δ = xc - xc_outer_init
    rate = Δ / max(t, eps())
    @printf("  Day %4.1f:  x = %.1f m   Δ = %+5.1f m   rate = %+4.1f m/day\n",
            t, xc, Δ, rate)
end

# Foreshore volume gain: sediment accumulated between MLLW and MHHW
mllw = minimum(swl_bc)
mhhw = maximum(swl_bc)
msl  = 0.0
intertidal_mask = (z0[1:jm] .>= mllw) .& (z0[1:jm] .<= mhhw + 1.0)
foreshore_mask  = (xp .>= 500.0) .& (xp .<= 550.0)
upper_beach_mask = (xp .>= 530.0) .& (xp .<= 560.0)

vol_intertidal_change = sum(dzb[intertidal_mask]) * DX
vol_foreshore_gain   = sum(dzb[foreshore_mask])  * DX
vol_upper_beach_gain = sum(dzb[upper_beach_mask]) * DX

@printf("\nVolume changes (m³/m):\n")
@printf("  Intertidal zone (MLLW to MHHW+1):   %+7.2f\n", vol_intertidal_change)
@printf("  Foreshore  (x = 500-550 m):         %+7.2f\n", vol_foreshore_gain)
@printf("  Upper beach (x = 530-560 m):        %+7.2f\n", vol_upper_beach_gain)
@printf("\nShoreline position change (intersection of profile with SWL=0):\n")
function zero_crossing(xv, zv)
    for i in 2:length(zv)
        if zv[i-1] < 0.0 && zv[i] >= 0.0
            w = (0.0 - zv[i-1]) / (zv[i] - zv[i-1])
            return xv[i-1] + w * (xv[i] - xv[i-1])
        end
    end
    return NaN
end
xsl_init = zero_crossing(xp, z0[1:jm])
xsl_fin  = zero_crossing(xp, zb_final)
@printf("  Initial shoreline (z=0): %.1f m\n", xsl_init)
@printf("  Final   shoreline (z=0): %.1f m\n", xsl_fin)
@printf("  Shift:                   %+.2f m  (negative = onshore progradation)\n",
        xsl_fin - xsl_init)

# ------------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1200, 1200), backgroundcolor=:white)

# Panel 1: tide + wave forcing
ax1 = CM.Axis(fig[1,1]; ylabel = "Hm0 (m) / SWL (m NAVD88)",
              title = "Oysterville WA — 7-day summer record (idealised)")
t_d = timebc ./ 86400
CM.lines!(ax1, t_d, swl_bc; color=:cyan, linewidth=1.2, label="SWL (tide)")
CM.lines!(ax1, t_d, Hm0_bc; color=:blue, linewidth=1.5, label="Hm0")
CM.axislegend(ax1; position=:lt, labelsize=9)
CM.hidexdecorations!(ax1; grid=false)

# Panel 2: profile evolution
ax2 = CM.Axis(fig[2,1]; ylabel = "Elevation (m NAVD88)",
              title = "Profile evolution — daily snapshots")
CM.hlines!(ax2, [minimum(swl_bc), maximum(swl_bc)];
           color=:cyan, linewidth=0.5, linestyle=:dash)
CM.lines!(ax2, xp, z0[1:jm];
          color=:gray, linewidth=1.8, linestyle=:dash, label="Initial (t=0)")
colors = CM.cgrad(:viridis, length(snap_profiles); categorical=true)
for (i, (t_snap, prof)) in enumerate(zip(snap_times, snap_profiles))
    CM.lines!(ax2, xp, prof;
              color=colors[i], linewidth=1.3,
              label=@sprintf("Day %.1f", t_snap))
end
CM.xlims!(ax2, 300, 600)
CM.ylims!(ax2, -3, 6)
CM.axislegend(ax2; position=:lt, labelsize=9)
CM.hidexdecorations!(ax2; grid=false)

# Panel 3: bed change
ax3 = CM.Axis(fig[3,1]; ylabel = "Bed change Δzb (m)")
CM.lines!(ax3, xp, dzb; color=:red, linewidth=2)
CM.hlines!(ax3, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.xlims!(ax3, 300, 600)
CM.hidexdecorations!(ax3; grid=false)

# Panel 4: bar crest migration
ax4 = CM.Axis(fig[4,1]; xlabel = "Time (days)",
              ylabel = "Bar-crest Δx (m)",
              title = "Intertidal bar crest tracking")
CM.hlines!(ax4, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.scatterlines!(ax4, [0.0; snap_times], [0.0; xc_inner .- xc_inner_init];
          color=:red, linewidth=2, markersize=8,
          label=@sprintf("Inner intertidal (x₀=%.0f m)", xc_inner_init))
CM.scatterlines!(ax4, [0.0; snap_times], [0.0; xc_outer .- xc_outer_init];
          color=:orange, linewidth=2, markersize=8,
          label=@sprintf("Outer intertidal (x₀=%.0f m)", xc_outer_init))
CM.axislegend(ax4; position=:rt, labelsize=9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_field_oysterville.png")
CM.save(outpath, fig; px_per_unit=2)
println("\nSaved figure: $outpath")
