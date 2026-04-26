#==============================================================================
03_deposition_shape.jl — Compare deposition kernels (DRT MorphologyResolving)

Compares the three deposition footprints exposed via
`AeolianConfig.deposition_shape`:

  :exponential    — peak at seaward edge of deposition zone, exponential decay landward
                    (the simplest model, ~ DRT main-branch lumped behaviour)
  :triangular     — DRT MorphologyResolving Style 1: linear rise from 0 at
                    seaward edge to peak at L/3, linear fall to 0 at L
  :right_triangle — DRT Style 2: peak at seaward edge, linear fall to 0 at L
                    (geometrically similar to :exponential but with a hard
                    landward edge at L)

All three are mass-conserving. The triangle/right-triangle have a
hard landward edge at `dune_decay_length`; the exponential decays
asymptotically.

Setup: same profile + forcing as 02 (vegetation contour at 2 m, 12 hr
of u10 = 12 m/s onshore). One sweep with offset = 0, one with offset = 10 m
to confirm the shapes also follow the offset translation.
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

function run_case(; shape::Symbol, offset::Float64, L::Float64 = 15.0)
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
            vegetation = ContourVegetation(z_contour = 2.0),
            Ck = 1.8, runup_buffer = 0.05,
            saturation_length = 5.0,
            dune_decay_length = L,
            deposition_shape = shape,
            veg_deposition_center = offset,
        ),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes - 1); step_bc_window!(state, cfg, itime); end
    jm = state.jmax[1]
    return (
        shape = shape, offset = offset, L = L,
        x = state.xb[1:jm], z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        qae = state.qae[1:jm],
        loss_landward = state.ae_loss_landward,
    )
end

shapes = (:exponential, :triangular, :right_triangle, :gaussian)
offsets = (0.0, 10.0)
results = Dict{Tuple{Symbol,Float64}, Any}()
for sh in shapes, off in offsets
    results[(sh, off)] = run_case(shape = sh, offset = off, L = 15.0)
end

# ---- Diagnostics ----
println("=== Deposition-shape sweep (DRT MorphologyResolving) ===")
println("vegetation contour at z=2 m, dune_decay_length L = 15 m, 12 hr at u10=12 m/s")
println()
@printf("%-15s   %-7s   %12s   %12s   %12s   %14s\n",
        "shape", "offset", "max erosion", "max deposit", "x_dep_peak", "loss landward")
println("─"^100)
for sh in shapes, off in offsets
    r = results[(sh, off)]
    dz = r.zb_final .- r.z0
    @printf("%-15s   %5.1f m   %+10.4f m   %+10.4f m   %12.1f m   %12.4f m³/m\n",
            String(sh), off, minimum(dz), maximum(dz), r.x[argmax(dz)], r.loss_landward)
end

# Mass balance
println()
println("Mass balance (eroded should equal deposited + loss):")
for sh in shapes, off in offsets
    r = results[(sh, off)]
    dz = r.zb_final .- r.z0
    sporo1 = 0.6
    eroded   = -sum(min.(dz, 0.0)) * DX * sporo1
    deposit = sum(max.(dz, 0.0)) * DX * sporo1
    @printf("  %-15s offset=%.1f :  e=%.4f  d=%.4f  loss=%.4f  e-(d+l)=%+.5f m³/m\n",
            String(sh), off, eroded, deposit, r.loss_landward,
            eroded - (deposit + r.loss_landward))
end

# ---- Plot ----
xlo, xhi = 50.0, 145.0
fig = CM.Figure(size=(1500, 1100), backgroundcolor=:white)
shape_colors = Dict(:exponential => :royalblue, :triangular => :firebrick,
                    :right_triangle => :darkorange, :gaussian => :purple)

for (row, off) in enumerate(offsets)
    # Profile panel
    ax_p = CM.Axis(fig[row, 1]; xlabel = row == length(offsets) ? "x (m)" : "",
                   ylabel = "z (m)",
                   title = @sprintf("offset = %.0f m — final profile (initial dashed)", off),
                   titlesize = 11)
    mask = (x .>= xlo) .& (x .<= xhi)
    CM.band!(ax_p, x[mask], fill(-1.0, sum(mask)), z0[mask]; color=(:tan, 0.4))
    CM.lines!(ax_p, x[mask], z0[mask]; color=:black, linewidth=1.6,
              linestyle=:dash, label="initial")
    CM.hlines!(ax_p, [0.0]; color=:cyan, linewidth=0.8, linestyle=:dot)
    CM.hlines!(ax_p, [2.0]; color=:forestgreen, linewidth=0.8, linestyle=:dash)
    for sh in shapes
        r = results[(sh, off)]
        m = (r.x .>= xlo) .& (r.x .<= xhi)
        CM.lines!(ax_p, r.x[m], r.zb_final[m];
                  color=shape_colors[sh], linewidth=2.0, label=String(sh))
    end
    CM.xlims!(ax_p, xlo, xhi)
    if row == 1; CM.axislegend(ax_p; position=:rb, labelsize=8); end

    # Δzb panel
    ax_dz = CM.Axis(fig[row, 2]; xlabel = row == length(offsets) ? "x (m)" : "",
                    ylabel = "Δzb (cm)",
                    title = @sprintf("offset = %.0f m — bed change", off),
                    titlesize = 11)
    for sh in shapes
        r = results[(sh, off)]
        m = (r.x .>= xlo) .& (r.x .<= xhi)
        dz = (r.zb_final .- r.z0) .* 100.0
        CM.lines!(ax_dz, r.x[m], dz[m];
                  color=shape_colors[sh], linewidth=2.0, label=String(sh))
    end
    CM.hlines!(ax_dz, [0.0]; color=:black, linewidth=0.4, linestyle=:dot)
    # Mark vegetation contour and offset deposition start
    i_veg = findfirst(z -> z >= 2.0, z0)
    if i_veg !== nothing
        CM.vlines!(ax_dz, [x[i_veg]]; color=:forestgreen, linewidth=0.8, linestyle=:dash)
        if off > 0
            CM.vlines!(ax_dz, [x[i_veg] + off]; color=:gray, linewidth=0.5, linestyle=:dot)
        end
        # Mark end of triangle base
        L_dep = 15.0
        CM.vlines!(ax_dz, [x[i_veg] + off + L_dep];
                   color=:gray, linewidth=0.3, linestyle=:dot)
    end
    CM.xlims!(ax_dz, xlo, xhi)
    if row == 1; CM.axislegend(ax_dz; position=:rt, labelsize=8); end

    # qae panel
    ax_q = CM.Axis(fig[row, 3]; xlabel = row == length(offsets) ? "x (m)" : "",
                   ylabel = "qae (m²/s)",
                   title = @sprintf("offset = %.0f m — flux profile", off),
                   titlesize = 11)
    for sh in shapes
        r = results[(sh, off)]
        m = (r.x .>= xlo) .& (r.x .<= xhi)
        CM.lines!(ax_q, r.x[m], r.qae[m];
                  color=shape_colors[sh], linewidth=2.0, label=String(sh))
    end
    if i_veg !== nothing
        CM.vlines!(ax_q, [x[i_veg]]; color=:forestgreen, linewidth=0.4, linestyle=:dash)
        if off > 0
            CM.vlines!(ax_q, [x[i_veg] + off]; color=:gray, linewidth=0.4, linestyle=:dot)
        end
    end
    CM.xlims!(ax_q, xlo, xhi)
    if row == 1; CM.axislegend(ax_q; position=:rt, labelsize=8); end
end

CM.rowgap!(fig.layout, 5)
CM.colgap!(fig.layout, 6)
outpath = joinpath(OUTDIR, "benchmark_aeolian_deposition_shape.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
