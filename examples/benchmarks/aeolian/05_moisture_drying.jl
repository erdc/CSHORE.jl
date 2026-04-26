#==============================================================================
05_moisture_drying.jl — Surface moisture decay after a storm

Two cases on the same beach + wind forcing:

  Static (dry_time = 0): moisture is the constant cfg.moisture (= 0).
  Dynamic (dry_time > 0): cells are wetted by SWL during the first half
                          of the run (storm surge raising SWL to +1 m),
                          then SWL drops back to 0 and the formerly-wet
                          back-beach has to dry out before aeolian
                          transport can start.

Expected: in the static case, aeolian flux turns on immediately at
t=0 (the wind threshold is met from the start). In the dynamic case,
flux stays suppressed during the storm (SWL above the active zone
keeps M = cfg.moisture = 0.05 ≈ wet-sand) and ramps up only after
SWL recedes AND the surface dries (~dry_time).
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

# Profile (same as 01)
DX = 1.0
x = collect(0.0:DX:200.0)
function profile_z(xi)
    if xi <= 60.0;  return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0; return 1.5 * (xi - 60.0) / 20.0
    else; return 1.5 + 2.5 * (xi - 80.0) / 120.0
    end
end
z0 = [profile_z(xi) for xi in x]

# 24 hour run, hourly windows. Storm in first 12 hours raises SWL from 0
# to +1.5 m (covering the lower active beach); second 12 hours drops back
# to 0 and the formerly-wet sand starts drying.
T_HRS = 24.0
ntimes = 25
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))
swl_series = [t < 6  ? 1.5 * t / 6.0 :
              t < 12 ? 1.5 :
              t < 14 ? 1.5 * (14 - t) / 2.0 : 0.0
              for t in 0:(ntimes-1)]

function run_case(; dry_time::Float64, moisture_wet::Float64 = 0.50)
    Hrms0 = 0.05 / sqrt(2.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(Hrms0, ntimes),
        swlbc  = swl_series, wangbc = fill(0.0, ntimes),
        w10    = fill(12.0, ntimes), wangle = fill(0.0, ntimes),
        options = OptionFlags(iprofl=1, iangle=0, iaeolian=1, iwind=0),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = ContourVegetation(z_contour = 2.0),
            Ck = 1.8,
            saturation_length = 5.0,
            dune_decay_length = 5.0,
            deposition_shape = :triangular,
            moisture = moisture_wet,                  # wet-cell value
            dry_time = dry_time,                      # 0 = static
            moisture_dry = 0.0,                       # truly-dry sand
        ),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    snap_t   = Float64[0.0]
    snap_qae = Vector{Vector{Float64}}([copy(state.qae[1:state.jmax[1]])])
    snap_M   = Vector{Vector{Float64}}([copy(state.ae_moisture[1:state.jmax[1]])])
    snap_swl = Float64[swl_series[1]]
    for itime in 1:(ntimes - 1)
        step_bc_window!(state, cfg, itime)
        push!(snap_t, state.time / 3600)
        push!(snap_qae, copy(state.qae[1:state.jmax[1]]))
        push!(snap_M,   copy(state.ae_moisture[1:state.jmax[1]]))
        push!(snap_swl, swl_series[itime + 1])
    end
    jm = state.jmax[1]
    return (
        dry_time = dry_time,
        x = state.xb[1:jm],
        z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        snap_t = snap_t, snap_qae = snap_qae, snap_M = snap_M, snap_swl = snap_swl,
    )
end

case_static  = run_case(dry_time = 0.0)
case_dynamic = run_case(dry_time = 6 * 3600.0)   # 6 hour drying time

# ------------------------------------------------------------------
# Diagnostics
# ------------------------------------------------------------------
println("=== Surface moisture / drying-time test ===")
println("u10 = 12 m/s onshore, vegetation contour at 2 m, 24 hr storm-then-dry")
println("Storm: SWL = 0 → +1 m → 0 over hours 0-14")
println()
i_probe = findfirst(xi -> xi >= 65.0, case_static.x)  # beach toe — wetted by storm
@printf("Aeolian flux time series at probe x = %.0f m (z = %.2f m, active beach toe)\n",
        case_static.x[i_probe], case_static.z0[i_probe])
@printf("%-7s   %10s   %10s   %10s\n", "t (hr)", "SWL (m)",
        "qae STATIC", "qae DYNAMIC")
println("─" ^ 50)
for i in 1:length(case_static.snap_t)
    @printf("%7.1f   %10.3f   %.2e   %.2e\n",
            case_static.snap_t[i], case_static.snap_swl[i],
            case_static.snap_qae[i][i_probe], case_dynamic.snap_qae[i][i_probe])
end

# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1300, 1000), backgroundcolor=:white)

ax1 = CM.Axis(fig[1, 1]; ylabel = "SWL (m)",
              title = "Storm forcing — SWL time series")
CM.lines!(ax1, case_static.snap_t, case_static.snap_swl;
          color=:cyan, linewidth=2.0)
CM.hlines!(ax1, [0.0]; color=:black, linewidth=0.4, linestyle=:dot)
CM.hidexdecorations!(ax1; grid=false)

ax2 = CM.Axis(fig[2, 1]; ylabel = "qae at x=90 m (m²/s)",
              title = "Aeolian flux at probe — static vs dynamic moisture")
CM.lines!(ax2, case_static.snap_t, [q[i_probe] for q in case_static.snap_qae];
          color=:firebrick, linewidth=2.0, label = "static (dry_time=0)")
CM.lines!(ax2, case_dynamic.snap_t, [q[i_probe] for q in case_dynamic.snap_qae];
          color=:royalblue, linewidth=2.0, label = "dynamic (dry_time=6 hr)")
CM.axislegend(ax2; position=:rt, labelsize=9)
CM.hidexdecorations!(ax2; grid=false)

ax3 = CM.Axis(fig[3, 1]; xlabel = "Time (hr)",
              ylabel = "Moisture M at x=90 m",
              title = "Surface moisture — dynamic case (static is constant 0.10)")
CM.lines!(ax3, case_dynamic.snap_t, [m[i_probe] for m in case_dynamic.snap_M];
          color=:royalblue, linewidth=2.0)
CM.hlines!(ax3, [0.0]; color=:gray, linewidth=0.5, linestyle=:dot)
CM.hlines!(ax3, [0.10]; color=:black, linewidth=0.4, linestyle=:dash)
CM.text!(ax3, 0.5, 0.105; text="cfg.moisture (wet)", fontsize=8, color=:black)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_moisture.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
