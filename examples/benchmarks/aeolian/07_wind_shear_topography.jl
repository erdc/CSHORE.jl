#==============================================================================
07_wind_shear_topography.jl — Kroy shear over a Gaussian dune

Demonstrates the IWINDSHEAR=1 path: spatial variation of u* over a dune
crest gives stoss-side speed-up and a lee-side recirculation shadow.

Three cases on the same Gaussian-dune profile + wind:

  A. IWINDSHEAR=0 baseline       — uniform u*; transport spread evenly
                                   across the active beach.
  B. IWINDSHEAR=1 (no lee mask)  — Kroy perturbation alone:
                                   stoss face accelerates, lee face
                                   decelerates (clipped to floor 0.1).
  C. IWINDSHEAR=1 (full)         — Kroy + lee separation bubble: lee
                                   cells get u* = 0 (no transport),
                                   stoss face shows the speed-up.

Setup: 300 m flat back-beach with a single Gaussian dune (σ = 8 m,
peak 4 m above the flat) centered at x = 150 m. 6 hr at u10 = 12 m/s
onshore, no vegetation contour, exponential deposition. Without a
vegetation contour, the differences come purely from the spatial u*
field reshaping where transport occurs.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, ContourVegetation, WindShearConfig
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# Profile: flat back-beach + asymmetric dune at x=150 with a steep slip face
# (gentle stoss approach 1:8, sharp slip 1:1.5 at angle of repose ~33°).
# The asymmetry triggers the lee separation mask landward of the brink.
DX = 1.0
x = collect(0.0:DX:300.0)
function profile_z(xi)
    base = if xi <= 60.0
        -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 90.0
        1.5 * (xi - 60.0) / 30.0
    else
        1.5
    end
    # Asymmetric dune: linear stoss climb 1:8 from x=110 to x=150 (peak +5),
    # linear slip face 1:1.5 from x=150 to x=160, flat thereafter.
    bump = if xi < 110.0
        0.0
    elseif xi <= 150.0
        5.0 * (xi - 110.0) / 40.0          # 1:8 stoss
    elseif xi <= 157.5
        5.0 * (157.5 - xi) / 7.5           # ~1:1.5 slip face
    else
        0.0
    end
    return base + bump
end
z0 = [profile_z(xi) for xi in x]

T_HRS = 6.0
ntimes = 7
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))

function run_case(; label::String, iwindshear::Int, lee_slope::Float64 = 0.4,
                    min_brink_drop::Float64 = 0.0)
    Hrms0 = 0.05 / sqrt(2.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes), wangbc = fill(0.0, ntimes),
        w10    = fill(12.0, ntimes), wangle = fill(0.0, ntimes),
        options = OptionFlags(iprofl=1, iangle=0, iaeolian=1, iwind=0,
                              iwindshear = iwindshear),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = ContourVegetation(z_contour = NaN),   # no contour — bypass mode
            Ck = 1.8,
            saturation_length = 5.0,
            dune_decay_length = 5.0,
            deposition_shape = :exponential),
        windshear = iwindshear == 1 ?
            WindShearConfig(kroy_alpha = 3.0, kroy_beta = 0.2,
                            mask_bathymetry = true,
                            lee_slope = lee_slope,
                            min_brink_drop = min_brink_drop) : nothing,
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes - 1); step_bc_window!(state, cfg, itime); end
    jm = state.jmax[1]
    return (
        label = label,
        x = state.xb[1:jm], z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        ust = state.ust[1:jm],
        tau_pert = state.tau_perturbation[1:jm],
        lee_zone = state.lee_zone[1:jm],
        qae = state.qae[1:jm],
    )
end

# Case A: no shear perturbation (lee_slope ignored when iwindshear=0)
case_A = run_case(label = "A. IWINDSHEAR=0 (uniform u*)",
                  iwindshear = 0)
# Case B: Kroy perturbation on, lee separation OFF (no brinks counted)
case_B = run_case(label = "B. IWINDSHEAR=1, Kroy only (no lee mask)",
                  iwindshear = 1, min_brink_drop = 1e6)
# Case C: full Kroy + lee separation bubble
case_C = run_case(label = "C. IWINDSHEAR=1, Kroy + lee bubble (slope=0.4)",
                  iwindshear = 1, lee_slope = 0.4)

cases = (case_A, case_B, case_C)

# ------------------------------------------------------------------
# Diagnostics
# ------------------------------------------------------------------
println("=== Wind-shear-over-topography test (Gaussian dune at x=150) ===")
println("u10 = 12 m/s onshore, 6 hr, no vegetation contour\n")
@printf("%-50s   %12s   %12s   %12s\n",
        "case", "max u*", "min u*", "max |Δz|")
println("─"^100)
for c in cases
    dz = c.zb_final .- c.z0
    @printf("%-50s   %10.3f   %10.3f   %+10.4f m\n",
            c.label, maximum(c.ust), minimum(c.ust), maximum(abs, dz))
end

println("\nu*(x) at three diagnostic locations:")
@printf("%-15s   %12s   %12s   %12s\n",
        "case", "stoss x=140", "crest x=150", "lee x=165")
for c in cases
    i_stoss = findfirst(xi -> xi >= 140.0, c.x)
    i_crest = findfirst(xi -> xi >= 150.0, c.x)
    i_lee   = findfirst(xi -> xi >= 165.0, c.x)
    @printf("%-15s   %12.4f   %12.4f   %12.4f\n",
            split(c.label, ".")[1], c.ust[i_stoss], c.ust[i_crest], c.ust[i_lee])
end

# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1500, 1100), backgroundcolor=:white)
xlo, xhi = 100.0, 220.0
case_colors = (:gray, :firebrick, :royalblue)

# Top: profile overlay
ax_p = CM.Axis(fig[1, 1]; ylabel = "z (m)",
               title = "Profile evolution — Gaussian dune (σ = 8 m, peak 4 m)")
mask = (x .>= xlo) .& (x .<= xhi)
CM.band!(ax_p, x[mask], fill(0.0, sum(mask)), z0[mask]; color=(:tan, 0.4))
CM.lines!(ax_p, x[mask], z0[mask]; color=:black, linewidth=1.5,
          linestyle=:dash, label = "initial")
for (i, c) in enumerate(cases)
    m = (c.x .>= xlo) .& (c.x .<= xhi)
    CM.lines!(ax_p, c.x[m], c.zb_final[m];
              color = case_colors[i], linewidth = 2.0, label = c.label)
end
CM.xlims!(ax_p, xlo, xhi)
CM.axislegend(ax_p; position = :lt, labelsize = 9)
CM.hidexdecorations!(ax_p; grid = false)

# Middle: τ/τ₀ + lee zone
ax_t = CM.Axis(fig[2, 1]; ylabel = "τ/τ₀",
               title = "Shear-stress perturbation (Case A flat, B Kroy only, C Kroy + lee)")
for (i, c) in enumerate(cases)
    m = (c.x .>= xlo) .& (c.x .<= xhi)
    CM.lines!(ax_t, c.x[m], c.tau_pert[m];
              color = case_colors[i], linewidth = 2.0, label = cases[i].label)
end
CM.hlines!(ax_t, [1.0]; color=:black, linewidth=0.4, linestyle=:dot)
# Highlight lee zone for case C
m_lee = case_C.lee_zone .& ((case_C.x .>= xlo) .& (case_C.x .<= xhi))
if any(m_lee)
    CM.scatter!(ax_t, case_C.x[m_lee], case_C.tau_pert[m_lee];
                color=:royalblue, markersize=8, marker=:diamond,
                label = "case C lee zone")
end
CM.xlims!(ax_t, xlo, xhi)
CM.axislegend(ax_t; position = :rt, labelsize = 8)
CM.hidexdecorations!(ax_t; grid = false)

# Bottom-left: u*(x)
ax_u = CM.Axis(fig[3, 1]; xlabel = "x (m)",
               ylabel = "u* (m/s)",
               title = "Friction velocity — speed-up over crest, shadow in lee")
for (i, c) in enumerate(cases)
    m = (c.x .>= xlo) .& (c.x .<= xhi)
    CM.lines!(ax_u, c.x[m], c.ust[m];
              color = case_colors[i], linewidth = 2.0, label = c.label)
end
CM.xlims!(ax_u, xlo, xhi)
CM.axislegend(ax_u; position = :lt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_wind_shear.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
