#==============================================================================
04_multifraction_armouring.jl — Aeolian armouring of a sand+gravel mix

Tests the per-fraction Kawamura threshold logic. Sets up a uniform back-
beach with a 50/50 mix of fine sand (D50 = 0.20 mm) and coarse pebbles
(D50 = 4.0 mm), then blows wind at a speed *high enough to mobilise the
sand but not the gravel*. Expected:

  • Sand fraction is preferentially deflated (per-fraction u*_t,k is
    much lower for fine sand than for gravel).
  • Coarse fraction surface concentration grows over time as fines
    are removed → "armouring" or surface lag.
  • Once the surface coarsens enough that effective entrainment drops,
    transport tapers.

This is a process-correctness check, not a calibration — verifies that
the existing AeolianConfig + size_adaptive multifraction pipeline reads
per-fraction grain sizes through to per-fraction thresholds, and that
the bed-fraction composition update from the post-aeolian active-layer
recompute reflects the surface coarsening.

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
# Profile — flat back-beach (no slope, no contour) so we can isolate
# armouring without confounding from the dune-toe deposit.
# ------------------------------------------------------------------
DX = 1.0
x = collect(0.0:DX:300.0)
function profile_z(xi)
    if xi <= 60.0;  return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0; return 1.5 * (xi - 60.0) / 20.0
    else; return 1.5 + 0.5 * (xi - 80.0) / 220.0   # very gentle landward slope
    end
end
z0 = [profile_z(xi) for xi in x]

T_HRS  = 24.0
ntimes = 25                       # hourly windows
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))

D_SAND   = 0.20e-3       # fine sand
D_GRAVEL = 4.0e-3        # 4 mm pebbles

# Threshold sanity check before running: u*_t,k = 0.1 √(g · d · ρs/ρa)
g = 9.81; rho_ratio = 2650.0/1.225
ust_t_sand   = 0.1 * sqrt(g * D_SAND   * rho_ratio)
ust_t_gravel = 0.1 * sqrt(g * D_GRAVEL * rho_ratio)
println("=== Aeolian multifraction armouring ===")
@printf("Per-fraction threshold:\n")
@printf("  D50=%.2f mm sand   :  u*_t = %.3f m/s\n", D_SAND  * 1e3, ust_t_sand)
@printf("  D50=%.1f mm gravel :  u*_t = %.3f m/s\n", D_GRAVEL * 1e3, ust_t_gravel)
@printf("→ pick u10 to give u* between these values\n\n")

# Targeting u* ≈ 0.45 m/s (between the two thresholds)
# z0 = 2/30 · D_surface ≈ 2/30 · 1mm ≈ 6e-5 m
# u* = u10·κ/log(10/z0) = u10·0.4/log(10/6e-5) = u10·0.4/12 ≈ u10/30
# For u* ≈ 0.45, u10 ≈ 13.5 m/s
U10 = 14.0

# ------------------------------------------------------------------
# Run with two configurations to highlight armouring effect
# ------------------------------------------------------------------
function run_case(; label::String, fractions::Vector{Float64},
                    grain_sizes::Vector{Float64})
    Hrms0 = 0.05 / sqrt(2.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes), wangbc = fill(0.0, ntimes),
        w10    = fill(U10, ntimes), wangle = fill(0.0, ntimes),
        options = OptionFlags(iprofl=1, iangle=0, iaeolian=1, iwind=0),
        sediment = make_sediment(d50 = grain_sizes[1]),
        multifraction = MultifractionConfig(
            grain_sizes = grain_sizes, nlayers = 5,
            layer_thickness = 0.10, porosity = 0.4,
            initial_fractions = fractions,
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = ContourVegetation(z_contour = NaN),     # no contour — bypass
            Ck = 1.8,
            saturation_length = 5.0,
            dune_decay_length = 5.0,
            deposition_shape = :exponential,
        ),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    # Snapshot the surface fraction time series
    snap_times = Float64[0.0]
    snap_active_frac = Vector{Matrix{Float64}}([copy(state.active_frac[1:state.jmax[1], :])])
    snap_zb = Vector{Vector{Float64}}([copy(state.zb[1:state.jmax[1], 1])])
    snap_qae = Vector{Vector{Float64}}([copy(state.qae[1:state.jmax[1]])])
    for itime in 1:(ntimes - 1)
        step_bc_window!(state, cfg, itime)
        if itime % 4 == 0 || itime == ntimes - 1
            push!(snap_times, state.time / 3600)
            push!(snap_active_frac, copy(state.active_frac[1:state.jmax[1], :]))
            push!(snap_zb, copy(state.zb[1:state.jmax[1], 1]))
            push!(snap_qae, copy(state.qae[1:state.jmax[1]]))
        end
    end
    jm = state.jmax[1]
    return (
        label = label,
        grain_sizes = grain_sizes,
        x = state.xb[1:jm], z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        active_frac_final = state.active_frac[1:jm, :],
        snap_times = snap_times,
        snap_active_frac = snap_active_frac,
        snap_zb = snap_zb,
        snap_qae = snap_qae,
        loss_landward = state.ae_loss_landward,
    )
end

# Case A: 50/50 sand+gravel mix
case_mix  = run_case(label = "A. 50/50 sand+gravel mix",
                     grain_sizes = [D_SAND, D_GRAVEL],
                     fractions   = [0.5, 0.5])
# Case B: pure sand baseline
case_sand = run_case(label = "B. pure fine sand",
                     grain_sizes = [D_SAND],
                     fractions   = [1.0])
# Case C: pure gravel baseline (should show ~zero transport)
case_gravel = run_case(label = "C. pure gravel",
                       grain_sizes = [D_GRAVEL],
                       fractions   = [1.0])

# ------------------------------------------------------------------
# Diagnostics
# ------------------------------------------------------------------
println("=== After $(T_HRS) hr at u10 = $(U10) m/s ===\n")
for c in (case_mix, case_sand, case_gravel)
    dz = c.zb_final .- c.z0
    @printf("%-30s  max|Δz|=%+.4f m  loss_landward=%.4f m³/m\n",
            c.label, maximum(abs, dz), c.loss_landward)
end

println("\nMix-case surface fraction evolution at probe x = 62 m (in saturation zone):")
i_probe = findfirst(xi -> xi >= 62.0, case_mix.x)
@printf("  %-10s   %12s   %12s\n", "time (hr)", "f_sand surf", "f_gravel surf")
println("  " * "─"^40)
for (t, af) in zip(case_mix.snap_times, case_mix.snap_active_frac)
    f1 = af[i_probe, 1]; f2 = af[i_probe, 2]
    @printf("  %10.1f   %12.4f   %12.4f\n", t, f1, f2)
end

# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1500, 1000), backgroundcolor=:white)

# Top: bed-change comparison across the three cases
ax1 = CM.Axis(fig[1, 1:2]; ylabel = "Δzb (cm)",
              title = "Bed change after $(T_HRS) hr — mix vs pure baselines")
case_colors = (:purple, :tan4, :darkgreen)
for (i, c) in enumerate((case_mix, case_sand, case_gravel))
    dz = (c.zb_final .- c.z0) .* 100.0
    CM.lines!(ax1, c.x, dz; color = case_colors[i], linewidth = 2.0,
              label = c.label)
end
CM.hlines!(ax1, [0.0]; color=:black, linewidth=0.4, linestyle=:dot)
CM.xlims!(ax1, 60, 280)
CM.axislegend(ax1; position = :rt, labelsize = 9)
CM.hidexdecorations!(ax1; grid = false)

# Middle-left: surface fraction time series at probe (mix case)
ax2 = CM.Axis(fig[2, 1]; xlabel = "Time (hr)",
              ylabel = "Surface fraction",
              title = "Surface composition at x = 62 m (saturation zone, mix case)")
ts_mix = case_mix.snap_times
fsand_t   = [af[i_probe, 1] for af in case_mix.snap_active_frac]
fgravel_t = [af[i_probe, 2] for af in case_mix.snap_active_frac]
CM.lines!(ax2, ts_mix, fsand_t;   color = :tan4, linewidth = 2.0, label = "sand")
CM.lines!(ax2, ts_mix, fgravel_t; color = :darkgreen, linewidth = 2.0, label = "gravel")
CM.hlines!(ax2, [0.5]; color=:gray, linewidth=0.4, linestyle=:dot)
CM.ylims!(ax2, 0.0, 1.0)
CM.axislegend(ax2; position = :rc, labelsize = 9)

# Middle-right: aeolian flux time series at probe (mix case)
ax3 = CM.Axis(fig[2, 2]; xlabel = "Time (hr)",
              ylabel = "qae (m²/s)",
              title = "Aeolian flux at x = 62 m (mix case)")
qprobe_t = [q[i_probe] for q in case_mix.snap_qae]
CM.lines!(ax3, ts_mix, qprobe_t; color = :purple, linewidth = 2.0)
CM.hlines!(ax3, [0.0]; color=:black, linewidth=0.4, linestyle=:dot)

# Bottom: spatial sand-fraction profile at start vs end (mix case)
ax4 = CM.Axis(fig[3, 1:2]; xlabel = "x (m)",
              ylabel = "Surface sand fraction",
              title = "Mix case — surface sand fraction (initial vs final)")
af0 = case_mix.snap_active_frac[1]
afE = case_mix.snap_active_frac[end]
CM.lines!(ax4, case_mix.x, af0[:, 1];
          color = :black, linewidth = 1.5, linestyle = :dash, label = "initial (50%)")
CM.lines!(ax4, case_mix.x, afE[:, 1];
          color = :tan4, linewidth = 2.0,
          label = @sprintf("after %.0f hr", T_HRS))
CM.hlines!(ax4, [0.5]; color=:gray, linewidth=0.4, linestyle=:dot)
CM.ylims!(ax4, 0.0, 1.0)
CM.xlims!(ax4, 60, 280)
CM.axislegend(ax4; position = :rt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_armouring.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
