#==============================================================================
02_veg_deposition_center.jl — Effect of the VegDepositionCenter offset

Mirrors the `VegDepositionCenter` parameter from the DRT MorphologyResolving
branch (https://github.com/erdc/dune-response-tool/tree/MorphologyResolving):
deposition is shifted landward of the vegetation contour by an additive
cross-shore offset. Cells between the contour and the offset position act
as a vegetation-protected bypass zone — wind passes through cleanly with
no entrainment and no deposition.

Sweep: vegetation contour fixed at z = 2 m (~ x = 84 m on the test profile).
       offset ∈ {0, 5, 10, 20} m landward.
Forcing: 12 hr at u10 = 12 m/s onshore, D50 = 0.3 mm sand.

Expected:
  - All four cases erode the same upwind saturation ramp (bare beach),
    because the active beach is unaffected by the offset.
  - The deposition footprint shifts landward by the offset; the cells
    between contour and (contour + offset) are bypass — flat Δz = 0.
  - Total deposited mass is identical across cases (mass conservation);
    only the LOCATION of the dune-toe deposit changes.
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
# Same profile as 01_dry_beach_buildup.jl
# ------------------------------------------------------------------
DX = 1.0
x = collect(0.0:DX:200.0)
function profile_z(xi)
    if xi <= 60.0;  return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0; return 1.5 * (xi - 60.0) / 20.0
    else; return 1.5 + 2.5 * (xi - 80.0) / 120.0
    end
end
z0 = [profile_z(xi) for xi in x]

T_HRS = 12.0
ntimes = 13
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))

function run_case(; veg_offset::Float64)
    Hrms0 = 0.05 / sqrt(2.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes), wangbc = fill(0.0, ntimes),
        w10    = fill(12.0, ntimes),
        wangle = fill(0.0, ntimes),       # 0 rad = onshore
        options = OptionFlags(iprofl=1, iangle=0, iaeolian=1, iwind=0),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = ContourVegetation(z_contour = 2.0),
            Ck = 1.8, runup_buffer = 0.05,
            saturation_length = 5.0,
            dune_decay_length = 5.0,
            veg_deposition_center = veg_offset,
        ),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes - 1); step_bc_window!(state, cfg, itime); end
    jm = state.jmax[1]
    return (
        offset = veg_offset,
        x = state.xb[1:jm], z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        qae = state.qae[1:jm],
        loss_landward = state.ae_loss_landward,
    )
end

offsets = (0.0, 5.0, 10.0, 20.0)
results = [run_case(veg_offset = off) for off in offsets]

# ------------------------------------------------------------------
# Diagnostics
# ------------------------------------------------------------------
println("=== VegDepositionCenter sweep — vegetation contour at z = 2 m ===")
println("12 hr at u10 = 12 m/s onshore, D50 = 0.3 mm sand")
println()
@printf("%-10s   %12s   %12s   %12s   %14s\n",
        "offset (m)", "max erosion", "max deposit", "x_dep_peak", "loss landward")
println("─"^85)
for r in results
    dz = r.zb_final .- r.z0
    i_ero = argmin(dz); i_dep = argmax(dz)
    @printf("%10.1f   %+10.4f   %+10.4f   %12.1f   %12.4f m³/m\n",
            r.offset, dz[i_ero], dz[i_dep], r.x[i_dep], r.loss_landward)
end

# Mass conservation diagnostic
println()
println("Mass balance (should be conserved within rounding):")
for r in results
    dz = r.zb_final .- r.z0
    sporo1 = 0.6
    eroded   = -sum(dz[dz .< 0]) * DX * sporo1   # m³/m of sand
    deposited = sum(dz[dz .> 0]) * DX * sporo1
    lost = r.loss_landward
    @printf("  offset = %4.1f m :  eroded = %.4f m³/m   deposited = %.4f m³/m   loss = %.4f m³/m   (e ≈ d + l)?  %.4f\n",
            r.offset, eroded, deposited, lost, eroded - (deposited + lost))
end

# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
xlo, xhi = 50.0, 140.0
fig = CM.Figure(size=(1500, 1000), backgroundcolor=:white)

# Top: profile
ax_p = CM.Axis(fig[1, 1:2]; ylabel = "z (m)",
               title = "Profile evolution — VegDepositionCenter sweep")
mask_init = (x .>= xlo) .& (x .<= xhi)
CM.band!(ax_p, x[mask_init], fill(-1.0, sum(mask_init)), z0[mask_init];
         color = (:tan, 0.4))
CM.lines!(ax_p, x[mask_init], z0[mask_init];
          color = :black, linewidth = 1.8, linestyle = :dash, label = "initial")
CM.hlines!(ax_p, [0.0]; color = :cyan, linewidth = 0.8, linestyle = :dot, label = "SWL")
CM.hlines!(ax_p, [2.0]; color = :forestgreen, linewidth = 0.8, linestyle = :dash,
           label = "veg contour")
colors = CM.cgrad(:plasma, length(offsets); categorical = true)
for (i, r) in enumerate(results)
    mask = (r.x .>= xlo) .& (r.x .<= xhi)
    CM.lines!(ax_p, r.x[mask], r.zb_final[mask];
              color = colors[i], linewidth = 2.0,
              label = @sprintf("offset = %.0f m", r.offset))
end
CM.xlims!(ax_p, xlo, xhi)
CM.axislegend(ax_p; position = :rb, labelsize = 9)
CM.hidexdecorations!(ax_p; grid = false)

# Middle: Δzb
ax_dz = CM.Axis(fig[2, 1:2]; ylabel = "Δzb (cm)",
                title = "Bed change — offset shifts deposit landward, beach erosion unchanged")
for (i, r) in enumerate(results)
    mask = (r.x .>= xlo) .& (r.x .<= xhi)
    dz = (r.zb_final .- r.z0) .* 100.0
    CM.lines!(ax_dz, r.x[mask], dz[mask];
              color = colors[i], linewidth = 2.0,
              label = @sprintf("offset = %.0f m", r.offset))
end
CM.hlines!(ax_dz, [0.0]; color = :black, linewidth = 0.5, linestyle = :dot)
# Mark vegetation contour x-position
i_veg = findfirst(z -> z >= 2.0, z0)
if i_veg !== nothing
    CM.vlines!(ax_dz, [x[i_veg]]; color = :forestgreen, linewidth = 1.0,
               linestyle = :dash)
    CM.text!(ax_dz, x[i_veg] + 0.5, 5.0;
             text = "veg contour", color = :forestgreen, fontsize = 8)
end
# Mark each offset's effective deposition start
for (i, r) in enumerate(results)
    if i_veg !== nothing && r.offset > 0
        x_dep = x[i_veg] + r.offset
        CM.vlines!(ax_dz, [x_dep]; color = colors[i], linewidth = 0.5,
                   linestyle = :dot)
    end
end
CM.xlims!(ax_dz, xlo, xhi)
CM.axislegend(ax_dz; position = :rt, labelsize = 9)
CM.hidexdecorations!(ax_dz; grid = false)

# Bottom: aeolian flux
ax_q = CM.Axis(fig[3, 1:2]; xlabel = "x (m)", ylabel = "qae (m²/s)",
               title = "Aeolian sand-flux profile — bypass band visible above contour")
for (i, r) in enumerate(results)
    mask = (r.x .>= xlo) .& (r.x .<= xhi)
    CM.lines!(ax_q, r.x[mask], r.qae[mask];
              color = colors[i], linewidth = 2.0,
              label = @sprintf("offset = %.0f m", r.offset))
end
if i_veg !== nothing
    CM.vlines!(ax_q, [x[i_veg]]; color = :forestgreen, linewidth = 0.5,
               linestyle = :dash)
end
CM.xlims!(ax_q, xlo, xhi)
CM.axislegend(ax_q; position = :rt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_veg_offset.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
