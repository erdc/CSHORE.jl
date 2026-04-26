#==============================================================================
10_shear_smoothing_aeolis.jl — Compare DUNA Kroy, AEOLIS Kroy, and smoothing

Three side-by-side configurations of the wind-shear-over-topography
solver on the same asymmetric Gaussian-bump dune used in 07_*:

  A. DUNA Kroy, no smoothing       (baseline; shows the spike issue)
  B. DUNA Kroy + Gaussian smooth σ=2 m  (filters Hilbert-transform spikes)
  C. AEOLIS-style Kroy with self-consistent (α, β) from L=20 m + smooth

Expected:
  - The bare Kroy output (A) has a sharp single-cell peak right at
    the brink — the discrete Hilbert transform amplifies grid-scale
    noise in ∂z/∂x.
  - With σ=2 m smoothing (B), the peak broadens slightly but the
    spurious sub-meter spikes are gone.
  - The AEOLIS-style (C) self-consistent (α, β) typically gives smaller
    α than DUNA's hardcoded 3.0, so the perturbation amplitude is
    different — a more principled value derived from feature scale L
    relative to roughness z0.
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

# Same asymmetric dune as 07_wind_shear_topography.jl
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

T_HRS = 1.0
ntimes = 2
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))

function run_case(; label::String, shear_cfg::WindShearConfig)
    Hrms0 = 0.05 / sqrt(2.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes), wangbc = fill(0.0, ntimes),
        w10    = fill(12.0, ntimes), wangle = fill(0.0, ntimes),
        options = OptionFlags(iprofl=1, iangle=0, iaeolian=1, iwind=0,
                              iwindshear = 1),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = ContourVegetation(z_contour = NaN),
            Ck = 1.8, saturation_length = 5.0,
            dune_decay_length = 5.0,
            deposition_shape = :exponential),
        windshear = shear_cfg,
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    step_bc_window!(state, cfg, 1)        # one step is enough for the τ field
    jm = state.jmax[1]
    return (
        label = label,
        x = state.xb[1:jm],
        z0 = z0[1:jm],
        tau_pert = state.tau_perturbation[1:jm],
        ust = state.ust[1:jm],
        lee_zone = state.lee_zone[1:jm],
    )
end

case_A = run_case(label = "A. DUNA Kroy (α=3.0, β=0.2), no smooth",
                  shear_cfg = WindShearConfig(
                      shear_method = :duna_kroy,
                      kroy_alpha = 3.0, kroy_beta = 0.2,
                      tau_smooth_sigma = 0.0,
                      lee_slope = 0.4))
case_B = run_case(label = "B. DUNA Kroy + smooth σ=2 m",
                  shear_cfg = WindShearConfig(
                      shear_method = :duna_kroy,
                      kroy_alpha = 3.0, kroy_beta = 0.2,
                      tau_smooth_sigma = 2.0,
                      lee_slope = 0.4))
case_C = run_case(label = "C. AEOLIS Kroy (self-consistent α, β; L=20 m) + smooth",
                  shear_cfg = WindShearConfig(
                      shear_method = :aeolis_kroy,
                      aeolis_length_scale = 20.0,
                      tau_smooth_sigma = 2.0,
                      lee_slope = 0.4))

cases = (case_A, case_B, case_C)
println("=== Wind-shear: smoothing + AEOLIS self-consistent (α,β) ===")
@printf("%-50s   %12s   %12s\n", "case", "max τ/τ₀", "min τ/τ₀")
println("─"^90)
for c in cases
    @printf("%-50s   %10.3f   %10.3f\n", c.label,
            maximum(c.tau_pert), minimum(c.tau_pert))
end

# Plot
fig = CM.Figure(size=(1500, 900), backgroundcolor=:white)
xlo, xhi = 100.0, 220.0
case_colors = (:firebrick, :royalblue, :darkgreen)

ax_p = CM.Axis(fig[1, 1]; ylabel = "z (m)", title = "Profile")
mask = (x .>= xlo) .& (x .<= xhi)
CM.band!(ax_p, x[mask], fill(0.0, sum(mask)), z0[mask]; color = (:tan, 0.4))
CM.lines!(ax_p, x[mask], z0[mask]; color = :black, linewidth = 1.8)
CM.xlims!(ax_p, xlo, xhi)
CM.hidexdecorations!(ax_p; grid = false)

ax_t = CM.Axis(fig[2, 1]; xlabel = "x (m)", ylabel = "τ/τ₀",
               title = "Shear-stress perturbation — three configurations")
for (i, c) in enumerate(cases)
    m = (c.x .>= xlo) .& (c.x .<= xhi)
    CM.lines!(ax_t, c.x[m], c.tau_pert[m];
              color = case_colors[i], linewidth = 1.8, label = c.label)
end
CM.hlines!(ax_t, [1.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_t, xlo, xhi)
CM.axislegend(ax_t; position = :rt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_shear_smooth_aeolis.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
