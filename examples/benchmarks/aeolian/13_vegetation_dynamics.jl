#==============================================================================
13_vegetation_dynamics.jl — Burial / regrowth feedback on vegetation cover

Validates the new `DensityVegetation.dynamics_enabled` path. Two
configurations on the same beach + wind, run for 5 years:

  A. Static vegetation     — vegrho is fixed; capture behaviour is what we
                             validated in 06_vegetation_density.jl.

  B. Dynamic vegetation    — vegrho evolves with regrowth (τ = 1 yr)
                             toward an equilibrium ρ_eq = vegrho_init,
                             minus burial-driven loss (k = 5/m of bed
                             accumulation rate).

The test geometry has a vegetation cover that ramps from 0 (bare
beach) to 0.8 over 100-130 m (same as benchmark 06). Onshore wind
deposits sand on the seaward edge of the vegetated zone. In the
dynamic case, the buried cells lose vegetation cover over time; the
capture efficiency drops there, more sand passes downwind, deposition
shifts landward, and vegetation regrows on the now-bare seaward edge.

This is a cartoon of the real "blowout / dune recovery" cycle.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, DensityVegetation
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

# Vegetation ramps 0 → 0.8 over 100-130 m (then plateau 0.8 to landward)
function build_vegrho()
    rho = zeros(length(x))
    for (j, xj) in enumerate(x)
        if xj < 100.0
            rho[j] = 0.0
        elseif xj <= 130.0
            rho[j] = 0.8 * (xj - 100.0) / 30.0
        else
            rho[j] = 0.8
        end
    end
    return rho
end

T_HRS = 5 * 365 * 24.0          # 5 years (hours)
ntimes = 5 * 365 + 1            # daily cadence
SECONDS_PER_DAY = 86400.0
timebc = collect(0.0:SECONDS_PER_DAY:(T_HRS * 3600.0))
ntimes = length(timebc)

# Strong steady onshore wind to drive a clear burial signal
u10_series    = fill(12.0, ntimes)
wangle_series = fill(0.0,  ntimes)
hrms_series   = fill(0.0,  ntimes)
tp_series     = fill(8.0,  ntimes)
swl_series    = fill(0.0,  ntimes)
wangbc_series = fill(0.0,  ntimes)

function run_case(; label::String, dynamics::Bool)
    vegrho_init = build_vegrho()
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = tp_series,   hrmsbc = hrms_series,
        swlbc  = swl_series,  wangbc = wangbc_series,
        w10    = u10_series,  wangle = wangle_series,
        options = OptionFlags(iprofl=1, iangle=0, iaeolian=1, iwind=0),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 5,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = DensityVegetation(
                vegrho = copy(vegrho_init),
                alpha = 4.0,
                dynamics_enabled = dynamics,
                vegrho_eq = copy(vegrho_init),
                tau_growth = 1.0 * 365 * 86400.0,    # 1 yr
                k_burial = 5.0,                       # per m of dz
            ),
            Ck = 1.8, saturation_length = 5.0,
            dune_decay_length = 5.0,
            deposition_shape = :exponential,
        ),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    snap_t = Float64[0.0]
    snap_zb     = Vector{Vector{Float64}}([copy(state.zb[1:state.jmax[1], 1])])
    snap_vegrho = Vector{Vector{Float64}}([copy(cfg.aeolian.vegetation.vegrho)])
    for itime in 1:(ntimes - 1)
        step_bc_window!(state, cfg, itime)
        if itime % 73 == 0       # every ~10 weeks
            push!(snap_t, state.time / (365 * 86400))
            push!(snap_zb, copy(state.zb[1:state.jmax[1], 1]))
            push!(snap_vegrho, copy(cfg.aeolian.vegetation.vegrho))
        end
    end
    jm = state.jmax[1]
    return (
        label = label, dynamics = dynamics,
        x = state.xb[1:jm], z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        vegrho_init = vegrho_init,
        vegrho_final = copy(cfg.aeolian.vegetation.vegrho),
        snap_t = snap_t,
        snap_zb = snap_zb,
        snap_vegrho = snap_vegrho,
        loss_landward = state.ae_loss_landward,
    )
end

case_static  = run_case(label = "A. Static vegrho",  dynamics = false)
case_dynamic = run_case(label = "B. Dynamic vegrho (regrowth + burial)",
                        dynamics = true)

println("=== Vegetation dynamics test (5 yr, u10 = 12 m/s onshore) ===\n")
for c in (case_static, case_dynamic)
    dz = c.zb_final .- c.z0
    @printf("%-50s  max|Δz| = %+.3f m   loss = %.2f m³/m\n",
            c.label, maximum(abs, dz), c.loss_landward)
end

# Vegetation cover at the peak-deposition cell, time series
i_dep_peak = argmax(case_static.zb_final .- case_static.z0)
println()
@printf("Vegetation cover at peak-deposition cell (x = %.1f m):\n",
        case_static.x[i_dep_peak])
@printf("  %-7s   %-12s   %-12s\n", "year", "static ρ", "dynamic ρ")
println("  " * "─"^40)
for ti in 1:length(case_static.snap_t)
    @printf("  %7.2f   %12.4f   %12.4f\n",
            case_static.snap_t[ti],
            case_static.snap_vegrho[ti][i_dep_peak],
            case_dynamic.snap_vegrho[ti][i_dep_peak])
end

# Plot
fig = CM.Figure(size=(1300, 1100), backgroundcolor=:white)

ax_p = CM.Axis(fig[1, 1]; ylabel = "z (m)",
               title = "Profile after 5 years (initial dashed)")
mask = (x .>= 50) .& (x .<= 200)
CM.lines!(ax_p, x[mask], z0[mask]; color = :black, linewidth = 1.6,
          linestyle = :dash, label = "initial")
CM.lines!(ax_p, case_static.x, case_static.zb_final;
          color = :firebrick, linewidth = 1.8, label = "static")
CM.lines!(ax_p, case_dynamic.x, case_dynamic.zb_final;
          color = :darkblue, linewidth = 1.8, label = "dynamic")
CM.xlims!(ax_p, 50, 200)
CM.axislegend(ax_p; position = :rb, labelsize = 9)
CM.hidexdecorations!(ax_p; grid = false)

ax_v = CM.Axis(fig[2, 1]; ylabel = "ρ_veg",
               title = "Final vegetation density profile")
CM.lines!(ax_v, x, case_static.vegrho_init; color = :black, linewidth = 1.6,
          linestyle = :dash, label = "initial / static")
CM.lines!(ax_v, x, case_dynamic.vegrho_final; color = :darkblue, linewidth = 1.8,
          label = "dynamic (final)")
CM.hlines!(ax_v, [0.0]; color = :gray, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_v, 50, 200)
CM.ylims!(ax_v, -0.05, 1.0)
CM.axislegend(ax_v; position = :rt, labelsize = 9)
CM.hidexdecorations!(ax_v; grid = false)

ax_t = CM.Axis(fig[3, 1]; xlabel = "x (m)", ylabel = "ρ_veg",
               title = "Dynamic ρ_veg(x) snapshots — burial → loss → regrowth")
colors = CM.cgrad(:viridis, length(case_dynamic.snap_vegrho); categorical = true)
for (i, snap) in enumerate(case_dynamic.snap_vegrho)
    CM.lines!(ax_t, x, snap; color = colors[i], linewidth = 1.0,
              label = i == 1 ? "year 0" :
                       i == length(case_dynamic.snap_vegrho) ? "year 5" : nothing)
end
CM.xlims!(ax_t, 50, 200)
CM.ylims!(ax_t, -0.05, 1.0)
CM.axislegend(ax_t; position = :rt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_vegetation_dynamics.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
