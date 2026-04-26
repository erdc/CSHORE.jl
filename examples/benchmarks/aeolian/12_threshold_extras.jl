#==============================================================================
12_threshold_extras.jl — AEOLIS-style threshold modifiers (sheltering, bed slope)

Validates two new threshold modifiers added on top of the Belly-Johnson
moisture form:

  - Raupach (1993) sheltering. Coarse non-erodible fractions in the
    same cell raise the threshold for the erodible (fine) fractions:
        u*_t,k' = u*_t,k · √(1 + m·σ·λ)
    where λ = Σ (active_frac of non-erodible fractions). The "non-erodible"
    set is determined dynamically per-cell as fractions whose base
    threshold exceeds the local u*. This is a feedback that strengthens
    armouring beyond simple availability gating.

  - Dyer (1986) bed-slope correction. Bed slope modifies the threshold:
        u*_t,k' = u*_t,k · √(cos α · (1 ± tan α / tan φ_r))
    The sign depends on whether the slope opposes (+) or supports (−)
    the wind direction. Becomes meaningful on dune slip-faces / bank-
    failure scarps.

Tests use the same 50/50 sand+gravel mix as 04_multifraction_armouring,
24 hr at u10 = 14 m/s onshore. Compare:

  A. baseline (sheltering OFF, bedslope OFF)        — already tested in 04
  B. sheltering ON                                   — fines should be
                                                       harder to deflate as
                                                       gravel cover grows
  C. sheltering + bedslope ON                        — slip-face cells
                                                       (downhill = wind dir)
                                                       deflate easier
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
x = collect(0.0:DX:300.0)
function profile_z(xi)
    if xi <= 60.0;  return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0; return 1.5 * (xi - 60.0) / 20.0
    else; return 1.5 + 0.5 * (xi - 80.0) / 220.0
    end
end
z0 = [profile_z(xi) for xi in x]

D_SAND   = 0.20e-3
D_GRAVEL = 4.0e-3
U10      = 14.0

T_HRS = 24.0
ntimes = 25
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))

function run_case(; label::String, sheltering::Bool, bedslope::Bool)
    Hrms0 = 0.05 / sqrt(2.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes), wangbc = fill(0.0, ntimes),
        w10    = fill(U10, ntimes), wangle = fill(0.0, ntimes),
        options = OptionFlags(iprofl=1, iangle=0, iaeolian=1, iwind=0),
        sediment = make_sediment(d50 = D_SAND),
        multifraction = MultifractionConfig(
            grain_sizes = [D_SAND, D_GRAVEL], nlayers = 5,
            layer_thickness = 0.10, porosity = 0.4,
            initial_fractions = [0.5, 0.5],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = ContourVegetation(z_contour = NaN),
            Ck = 1.8, saturation_length = 5.0, dune_decay_length = 5.0,
            deposition_shape = :exponential,
            iuth_sheltering = sheltering,
            iuth_bedslope   = bedslope,
            sheltering_msigma = 1.0,
        ),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    snap_t = Float64[0.0]
    snap_active_frac = Vector{Matrix{Float64}}([copy(state.active_frac[1:state.jmax[1], :])])
    for itime in 1:(ntimes - 1)
        step_bc_window!(state, cfg, itime)
        if itime % 4 == 0 || itime == ntimes - 1
            push!(snap_t, state.time / 3600)
            push!(snap_active_frac, copy(state.active_frac[1:state.jmax[1], :]))
        end
    end
    jm = state.jmax[1]
    return (
        label = label, sheltering = sheltering, bedslope = bedslope,
        x = state.xb[1:jm], z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        active_frac_final = state.active_frac[1:jm, :],
        snap_t = snap_t,
        snap_active_frac = snap_active_frac,
        loss_landward = state.ae_loss_landward,
    )
end

cases = [
    run_case(label = "A. baseline (no modifiers)",       sheltering = false, bedslope = false),
    run_case(label = "B. sheltering ON",                 sheltering = true,  bedslope = false),
    run_case(label = "C. sheltering + bedslope ON",      sheltering = true,  bedslope = true),
]

println("=== Threshold extras: sheltering & bed-slope ===\n")
for c in cases
    dz = c.zb_final .- c.z0
    @printf("%-40s   max|Δz| = %+.4f m   loss = %.3f m³/m\n",
            c.label, maximum(abs, dz), c.loss_landward)
end

# Probe: surface fraction time series at saturation-zone cell
i_probe = findfirst(xi -> xi >= 62.0, cases[1].x)
println()
@printf("Surface sand fraction at probe x = 62 m (saturation zone, fines should armour faster without sheltering):\n")
@printf("  %-7s   %-12s   %-12s   %-12s\n", "t (hr)", "A baseline", "B shelter",  "C shelter+slope")
println("  " * "─"^60)
for ti in 1:length(cases[1].snap_t)
    t = cases[1].snap_t[ti]
    @printf("  %7.1f   %12.4f   %12.4f   %12.4f\n",
            t,
            cases[1].snap_active_frac[ti][i_probe, 1],
            cases[2].snap_active_frac[ti][i_probe, 1],
            cases[3].snap_active_frac[ti][i_probe, 1])
end

# Plot
fig = CM.Figure(size=(1300, 900), backgroundcolor=:white)
case_colors = (:gray, :firebrick, :darkblue)

ax_dz = CM.Axis(fig[1, 1]; ylabel = "Δzb (cm)", xlabel = "x (m)",
                title = "Bed change after 24 hr — three threshold-modifier combos")
for (i, c) in enumerate(cases)
    dz = (c.zb_final .- c.z0) .* 100.0
    CM.lines!(ax_dz, c.x, dz; color = case_colors[i], linewidth = 2.0,
              label = c.label)
end
CM.hlines!(ax_dz, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_dz, 50, 200)
CM.axislegend(ax_dz; position = :rt, labelsize = 9)

ax_f = CM.Axis(fig[2, 1]; xlabel = "Time (hr)", ylabel = "Surface sand fraction",
               title = @sprintf("Surface composition at probe x = %.0f m (saturation zone)", cases[1].x[i_probe]))
for (i, c) in enumerate(cases)
    fsand = [af[i_probe, 1] for af in c.snap_active_frac]
    CM.lines!(ax_f, c.snap_t, fsand;
              color = case_colors[i], linewidth = 2.0, label = c.label)
end
CM.hlines!(ax_f, [0.5]; color = :gray, linewidth = 0.4, linestyle = :dot)
CM.ylims!(ax_f, 0.0, 1.0)
CM.axislegend(ax_f; position = :rt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_threshold_extras.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
