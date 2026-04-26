#==============================================================================
01_dry_beach_buildup.jl — Wind-driven dune-toe buildup (DRT-style aeolian)

First Phase-1 validation of the IAEOLIAN=1 path. Sweeps four scenarios on a
sloping dry beach + dune-toe contour:

  A. No wind (control — bed should be steady)
  B. Onshore wind, with vegetation contour (deposition at dune toe)
  C. Onshore wind, NO vegetation contour (mass exits domain)
  D. Offshore wind, with vegetation contour (beach erodes, dune unchanged)

Setup:
  Cross-section 200 m wide, dx = 1 m.
    x ∈ [0, 60]   :  shoreface, z = -3 → 0   (waves zone, suppressed here)
    x ∈ [60, 80]  :  dry beach, z = 0 → 1.5  (the active aeolian zone)
    x ∈ [80, 200] :  back-beach / dune-flat, z = 1.5 → 4.0 (deposition zone above)
  Vegetation contour at z = 2.0 m.
  D50 = 0.3 mm sand, single-fraction (multifraction tested in 02_*).

Forcing:
  Constant wind speed u10 = 12 m/s for 12 hours.

Wind-direction convention (matches BoundaryTimeSeries.wangle):
  cos(wangle) > 0  →  onshore  (toward landward)
  cos(wangle) < 0  →  offshore (toward seaward)
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, ContourVegetation
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# 1. Profile builder
# ------------------------------------------------------------------
DX = 1.0
x = collect(0.0:DX:200.0)
function profile_z(xi)
    if xi <= 60.0
        # Shoreface: -3 → 0
        return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0
        # Dry beach 1:13 slope: 0 → 1.5
        return 1.5 * (xi - 60.0) / 20.0
    else
        # Back-beach / dune-flat 1:48 slope: 1.5 → 4.0
        return 1.5 + 2.5 * (xi - 80.0) / 120.0
    end
end
z0 = [profile_z(xi) for xi in x]

println("=== Aeolian dune-toe buildup test ===")
@printf("Grid: %d nodes, dx = %.1f m\n", length(x), DX)
@printf("Profile: shoreface (z=-3)→ beach toe (z=0) → backslope (z=4)\n")
@printf("Vegetation contour set at z = 2.0 m  (~ x = 84 m)\n\n")

# ------------------------------------------------------------------
# 2. Run-case wrapper
# ------------------------------------------------------------------
T_HRS = 12.0
ntimes = 13                       # hourly BC windows
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))

function run_case(; label::String, u10::Float64, wangle_deg::Float64,
                    z_contour::Float64 = NaN, decay_length::Float64 = 0.0)
    Hrms0 = 0.05 / sqrt(2.0)        # tiny waves so wave march doesn't crash
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes),
        hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes),
        wangbc = fill(0.0, ntimes),
        # wind time series — same length as wave BC windows
        w10    = fill(u10, ntimes),
        wangle = fill(deg2rad(wangle_deg), ntimes),
        options = OptionFlags(
            iprofl   = 1,
            iangle   = 0,           # shore-normal (waves are tiny anyway)
            iaeolian = u10 > 0 ? 1 : 0,
            iwind    = 0,
        ),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive,
        ),
        aeolian = u10 > 0 ?
            AeolianConfig(vegetation = ContourVegetation(z_contour = z_contour,
                                                  decay_length = decay_length),
                          Ck = 1.8, runup_buffer = 0.05) :
            nothing,
    )
    state = initialize_state(cfg)
    apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes - 1)
        step_bc_window!(state, cfg, itime)
    end
    jm = state.jmax[1]
    return (
        label = label,
        u10 = u10, wangle_deg = wangle_deg,
        x = state.xb[1:jm],
        z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        ust = state.ust[1:jm],
        ust_thresh = state.ust_threshold[1:jm, 1],
        qae = state.qae[1:jm],
        ae_loss_landward = state.ae_loss_landward,
        ae_loss_seaward  = state.ae_loss_seaward,
    )
end

cases = [
    run_case(label = "A. No wind",                                u10 = 0.0,  wangle_deg = 0.0),
    run_case(label = "B. Onshore wind, contour at 2 m",           u10 = 12.0, wangle_deg = 0.0,   z_contour = 2.0),
    run_case(label = "C. Onshore wind, NO contour (bypass)",      u10 = 12.0, wangle_deg = 0.0),
    run_case(label = "D. Offshore wind, contour at 2 m",          u10 = 12.0, wangle_deg = 180.0, z_contour = 2.0),
]

# ------------------------------------------------------------------
# 3. Diagnostics
# ------------------------------------------------------------------
println("=== After $(T_HRS) hr simulation, u10 = 12 m/s, D50 = 0.3 mm ===")
@printf("%-50s   %12s   %12s   %12s   %12s\n",
        "Case", "max |Δz|", "Δz at 2 m", "loss landward", "loss seaward")
println("─"^120)
for c in cases
    dz = c.zb_final .- c.z0
    # Δz at the cell closest to z=2 (the dune toe)
    i_toe = findmin(abs.(c.z0 .- 2.0))[2]
    @printf("%-50s   %+10.4f   %+10.4f m   %12.4f m³/m   %12.4f m³/m\n",
            c.label, maximum(abs, dz), dz[i_toe],
            c.ae_loss_landward, c.ae_loss_seaward)
end

println()
println("Friction velocity (case B, onshore wind):")
let r = cases[2]
    for j in 1:20:length(r.x)
        @printf("  x=%.1f m  z0=%+.2f m  ust=%.4f  ust_t=%.4f  qae=%+.3e m²/s\n",
                r.x[j], r.z0[j], r.ust[j], r.ust_thresh[j], r.qae[j])
    end
end

# ------------------------------------------------------------------
# 4. Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1300, 1000), backgroundcolor = :white)

ax1 = CM.Axis(fig[1, 1]; ylabel = "Elevation (m)",
              title = "Aeolian dune-toe buildup — initial + final profiles")
CM.lines!(ax1, x, z0; color = :black, linewidth = 2.5,
          linestyle = :dash, label = "Initial")
CM.hlines!(ax1, [0.0]; color = :cyan, linewidth = 1, linestyle = :dot)
CM.hlines!(ax1, [2.0]; color = :forestgreen, linewidth = 1.0,
           linestyle = :dash)
CM.text!(ax1, 0.0, 2.05; text = "vegetation contour (2 m)",
         color = :forestgreen, fontsize = 9)
for c in cases
    CM.lines!(ax1, c.x, c.zb_final; linewidth = 1.5, label = c.label)
end
CM.axislegend(ax1; position = :rb, labelsize = 9)
CM.hidexdecorations!(ax1; grid = false)

ax2 = CM.Axis(fig[2, 1]; ylabel = "Δzb (m)",
              title = "Bed change after $(T_HRS) hours")
for c in cases
    dz = c.zb_final .- c.z0
    CM.lines!(ax2, c.x, dz; linewidth = 1.8, label = c.label)
end
CM.hlines!(ax2, [0.0]; color = :gray, linewidth = 0.5, linestyle = :dot)
CM.axislegend(ax2; position = :lt, labelsize = 9)
CM.hidexdecorations!(ax2; grid = false)

ax3 = CM.Axis(fig[3, 1]; xlabel = "Cross-shore x (m)",
              ylabel = "Aeolian flux (m²/s)",
              title = "Aeolian sand flux at end of run")
for (i, c) in enumerate(cases)
    if c.u10 > 0
        CM.lines!(ax3, c.x, c.qae; linewidth = 1.5, label = c.label)
    end
end
CM.axislegend(ax3; position = :lt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_dry_beach_buildup.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
