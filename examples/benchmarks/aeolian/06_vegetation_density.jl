#==============================================================================
06_vegetation_density.jl — Density-based vegetation capture (AEOLIS-style)

Compares `ContourVegetation` (Heaviside above z_contour) vs `DensityVegetation`
(continuous Raupach η = 1 - exp(-α·ρ_veg)). Two scenarios:

  Step:  ρ_veg = 0 below x = 100 m, then jumps to 0.5 — equivalent to
         a vegetation contour at x = 100 m. Should give nearly the same
         deposit pattern as ContourVegetation (sanity check).

  Ramp:  ρ_veg = 0 below x = 100 m, ramps linearly to 0.8 by x = 130 m.
         Continuous capture → smoother transition, deposition starts
         earlier (where ρ_veg first exceeds 0) and grows progressively.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, ContourVegetation, DensityVegetation
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

DX = 1.0
x = collect(0.0:DX:200.0)
function profile_z(xi)
    if xi <= 60.0;  return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0; return 1.5 * (xi - 60.0) / 20.0
    else; return 1.5 + 2.5 * (xi - 80.0) / 120.0
    end
end
z0 = [profile_z(xi) for xi in x]

T_HRS  = 12.0
ntimes = 13
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))

function run_case(; vegetation)
    Hrms0 = 0.05 / sqrt(2.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes), wangbc = fill(0.0, ntimes),
        w10    = fill(12.0, ntimes), wangle = fill(0.0, ntimes),
        options = OptionFlags(iprofl=1, iangle=0, iaeolian=1, iwind=0),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = vegetation,
            Ck = 1.8,
            saturation_length = 5.0,
            dune_decay_length = 5.0,
            deposition_shape = :exponential,    # uses per-cell η
        ),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes - 1); step_bc_window!(state, cfg, itime); end
    jm = state.jmax[1]
    return (
        x = state.xb[1:jm], z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        qae = state.qae[1:jm],
        loss_landward = state.ae_loss_landward,
    )
end

# Build the three vegetation configurations
i_contour_x = 100.0   # vegetation contour location for the contour case
nx_total = length(x)

# Step density: ρ = 0 for x < 100, ρ = 0.5 for x >= 100
vegrho_step = [xi >= i_contour_x ? 0.5 : 0.0 for xi in x]

# Ramp density: ρ = 0 for x < 100, linear ramp to 0.8 over 100 ≤ x ≤ 130, 0.8 thereafter
vegrho_ramp = [
    if xi < 100.0; 0.0
    elseif xi <= 130.0; 0.8 * (xi - 100.0) / 30.0
    else; 0.8
    end
    for xi in x]

# Find the elevation that x=100 corresponds to so ContourVegetation is comparable
i100 = findfirst(xi -> xi >= 100.0, x)
z_at_x100 = z0[i100]

cases = [
    (label = "ContourVegetation @ z = $(round(z_at_x100, digits=2)) m",
     result = run_case(vegetation = ContourVegetation(z_contour = z_at_x100))),
    (label = "VegDensity (step ρ=0.5)",
     result = run_case(vegetation = DensityVegetation(vegrho = vegrho_step, alpha = 4.0))),
    (label = "VegDensity (ramp 0→0.8 over 100-130 m)",
     result = run_case(vegetation = DensityVegetation(vegrho = vegrho_ramp, alpha = 4.0))),
]

# Diagnostics
println("=== DensityVegetation vs ContourVegetation ===")
println("12 hr at u10 = 12 m/s onshore, exponential deposition, α = 4.0\n")
@printf("%-50s   %12s   %12s   %12s\n", "vegetation model", "max erosion",
        "max deposit", "x_dep_peak")
println("─"^100)
for c in cases
    r = c.result
    dz = r.zb_final .- r.z0
    @printf("%-50s   %+10.4f m   %+10.4f m   %12.1f m\n",
            c.label, minimum(dz), maximum(dz), r.x[argmax(dz)])
end

# Plot
fig = CM.Figure(size=(1500, 1100), backgroundcolor=:white)
xlo, xhi = 50.0, 160.0

# Top: vegetation density profiles for context
ax_v = CM.Axis(fig[1, 1]; ylabel = "Vegetation density ρ",
               title = "Vegetation-model inputs")
mask = (x .>= xlo) .& (x .<= xhi)
CM.lines!(ax_v, x[mask], fill(0.5, sum(mask)); color = :black,
          linewidth = 1.5, linestyle = :dash, label = "ContourVegetation (Heaviside)")
CM.lines!(ax_v, x[mask], vegrho_step[mask]; color = :firebrick,
          linewidth = 2.0, label = "VegDensity step (ρ=0.5)")
CM.lines!(ax_v, x[mask], vegrho_ramp[mask]; color = :darkgreen,
          linewidth = 2.0, label = "VegDensity ramp (0 → 0.8)")
CM.vlines!(ax_v, [100.0]; color = :gray, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_v, xlo, xhi)
CM.axislegend(ax_v; position = :rt, labelsize = 8)
CM.hidexdecorations!(ax_v; grid = false)

# Middle: bed change comparison
ax_dz = CM.Axis(fig[2, 1]; ylabel = "Δzb (cm)",
                title = "Bed change after $(T_HRS) hr — three vegetation models")
case_colors = (:black, :firebrick, :darkgreen)
case_styles = (:dash, :solid, :solid)
for (i, c) in enumerate(cases)
    r = c.result
    m = (r.x .>= xlo) .& (r.x .<= xhi)
    dz = (r.zb_final .- r.z0) .* 100.0
    CM.lines!(ax_dz, r.x[m], dz[m]; color = case_colors[i],
              linewidth = 2.0, linestyle = case_styles[i],
              label = c.label)
end
CM.hlines!(ax_dz, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.vlines!(ax_dz, [100.0]; color = :gray, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_dz, xlo, xhi)
CM.axislegend(ax_dz; position = :rt, labelsize = 9)
CM.hidexdecorations!(ax_dz; grid = false)

# Bottom: aeolian flux profile
ax_q = CM.Axis(fig[3, 1]; xlabel = "x (m)", ylabel = "qae (m²/s)",
               title = "Aeolian flux — flux decay rate scales with η")
for (i, c) in enumerate(cases)
    r = c.result
    m = (r.x .>= xlo) .& (r.x .<= xhi)
    CM.lines!(ax_q, r.x[m], r.qae[m]; color = case_colors[i],
              linewidth = 2.0, linestyle = case_styles[i],
              label = c.label)
end
CM.vlines!(ax_q, [100.0]; color = :gray, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_q, xlo, xhi)
CM.axislegend(ax_q; position = :rt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_vegdensity.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
