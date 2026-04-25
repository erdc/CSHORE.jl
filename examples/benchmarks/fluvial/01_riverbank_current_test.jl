#==============================================================================
01_riverbank_current_test.jl — Sensitivity test, current ± waves

Idealised cross-section perpendicular to a river / tidal channel. Sweeps four
forcing combinations on identical bathymetry:

   A. No waves,   no current      (control — bed should be steady)
   B. No waves,   V = 1.5 m/s     (river only — Gap A test)
   C. Hm0 = 0.5 m, V = 0          (waves only — sanity check)
   D. Hm0 = 0.5 m, V = 1.5 m/s    (waves + current)

PURPOSE:
  After the wave-bypass quadratic-friction longshore closure was added,
  case B should now produce a non-zero V profile (Gap A closed).
  But the bed will likely NOT evolve in case B (Gap B still open) because
  the existing 1D cross-shore transport kernels use the cross-shore mean
  current `umean` and the wave RMS orbital velocity `ustd` — they do NOT
  read `vmean`. So even a 1.5 m/s alongshore current produces ~zero
  cross-shore transport. This benchmark demonstrates that gap.

  Cases C and D test that adding waves on top of the current at least
  exercises the existing transport machinery. The C-vs-D comparison
  isolates any indirect contribution of the alongshore current (via the
  cross-shore momentum balance and the new IWCINT_ALONG path if enabled).

PROFILE (CSHORE convention: deepest at j=1, shallowest landward):
  100 m wide cross-section, 1 m grid:
    x = 0 m  : channel center (-3 m, depth = 3 m at SWL=0)
    x = 75 m : waterline (z = 0)
    x = 100 m: bank top (+1 m, exposed)
  D50 = 0.5 mm sand, fb2 = 0.003.

This is *not* a realistic riverbank simulation (the model is still 1D
cross-shore and assumes alongshore homogeneity). It is a process-
diagnostic test for the new ICURRENT=1 / wave-bypass machinery.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              CurrentInput
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# 1. River-bank half-section (CSHORE convention: deepest at j=1)
# ------------------------------------------------------------------
DX = 1.0
x  = collect(0.0:DX:100.0)
zbed_min  = -3.0                # -3 m thalweg at offshore boundary
zflat_end = 75.0                # x where bed crosses SWL=0
zbank_top = 1.0                 # +1 m bank crest at landward end
# 0..50 m: flat channel bottom at z = -3
# 50..75 m: linear ramp from -3 up to 0 (bank toe)
# 75..100 m: linear ramp from 0 up to +1 (bank face, exposed)
function bank_z(xi)
    if xi <= 50.0
        return zbed_min
    elseif xi <= zflat_end
        s = (xi - 50.0) / 25.0
        return zbed_min + s * (0.0 - zbed_min)
    else
        s = (xi - zflat_end) / 25.0
        return 0.0 + s * (zbank_top - 0.0)
    end
end
z0 = [bank_z(xi) for xi in x]

println("=== Riverbank cross-section (half) ===")
@printf("Grid: %d nodes, dx = %.1f m, extent %.0f → %.0f m\n",
        length(x), DX, x[1], x[end])
@printf("Profile: thalweg %.1f m at j=1 → waterline at x=%.0f m → bank top +%.1f m\n",
        zbed_min, zflat_end, zbank_top)

# ------------------------------------------------------------------
# 2. Run a single case
# ------------------------------------------------------------------
T_HRS  = 6.0
ntimes = 13                         # 30-min BC windows
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))

function run_case(; label::String, Hm0::Float64, vbc::Float64)
    Hrms0 = Hm0 / sqrt(2.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes),
        hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes),
        wangbc = fill(0.0, ntimes),
        options = OptionFlags(
            iprofl = 1, iangle = 1,
            icurrent = vbc != 0 ? 1 : 0,
        ),
        sediment = make_sediment(d50 = 0.5e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.5e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive,
        ),
        current = vbc != 0 ?
                  CurrentInput(time = [timebc[1], timebc[end]], vbc = [vbc, vbc]) :
                  nothing,
    )
    state = initialize_state(cfg)
    apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    # Snapshots every hour
    snap_times = Float64[0.0]
    snap_zb = [copy(z0)]

    for itime in 1:(ntimes - 1)
        step_bc_window!(state, cfg, itime)
        if itime % 2 == 0 || itime == ntimes - 1
            push!(snap_times, state.time / 3600)
            push!(snap_zb, copy(state.zb[1:state.jmax[1], 1]))
        end
    end

    jm = state.jmax[1]
    return (
        label = label,
        Hm0 = Hm0, vbc = vbc,
        x  = state.xb[1:jm],
        h  = state.h[1:jm],
        hrms  = state.hrms[1:jm],
        umean = state.umean[1:jm],
        vmean = state.vmean[1:jm],
        ustd  = state.ustd[1:jm],
        zb_final = state.zb[1:jm, 1],
        snap_times = snap_times,
        snap_zb = snap_zb,
        detady = state.detady_now,
    )
end

cases = [
    run_case(label = "A. No waves, no current",       Hm0 = 0.0, vbc = 0.0),
    run_case(label = "B. No waves, V = +1.5 m/s",     Hm0 = 0.0, vbc = 1.5),
    run_case(label = "C. Hm0 = 0.5 m, no current",    Hm0 = 0.5, vbc = 0.0),
    run_case(label = "D. Hm0 = 0.5 m, V = +1.5 m/s",  Hm0 = 0.5, vbc = 1.5),
]

# ------------------------------------------------------------------
# 3. Diagnostics
# ------------------------------------------------------------------
println()
println("=== After $(T_HRS) hr simulation (D50=0.5mm sand, transport_formula=:size_adaptive) ===")
@printf("%-35s   %12s   %12s   %12s   %s\n",
        "Case", "max |V|", "max |U|", "max |Δz|", "DETADY")
println("─"^110)
for c in cases
    dz = c.zb_final .- z0[1:length(c.zb_final)]
    @printf("%-35s   %+10.3f   %+10.3f   %+10.5f   %+10.3e\n",
            c.label,
            maximum(abs, c.vmean),
            maximum(abs, c.umean),
            maximum(abs, dz),
            c.detady)
end

println()
println("Bed change details (max + location):")
for c in cases
    dz = c.zb_final .- z0[1:length(c.zb_final)]
    if maximum(abs, dz) < 1e-8
        @printf("  %-35s : essentially zero bed change\n", c.label)
    else
        i_ero = argmin(dz); i_dep = argmax(dz)
        @printf("  %-35s : Δz_min = %+.4f m at x=%5.1f m | Δz_max = %+.4f m at x=%5.1f m\n",
                c.label, dz[i_ero], c.x[i_ero], dz[i_dep], c.x[i_dep])
    end
end

# ------------------------------------------------------------------
# 4. Plot
# ------------------------------------------------------------------
fig = CM.Figure(size = (1300, 1100), backgroundcolor=:white)

# Top row: V and U profiles
ax_V = CM.Axis(fig[1, 1]; ylabel = "V (m/s)",
               title = "Alongshore current V (after Gap A wave-bypass closure)")
for c in cases
    CM.lines!(ax_V, c.x, c.vmean; linewidth = 1.8, label = c.label)
end
CM.hlines!(ax_V, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.axislegend(ax_V; position = :lb, labelsize = 9)
CM.hidexdecorations!(ax_V; grid = false)

ax_U = CM.Axis(fig[2, 1]; ylabel = "U_cross (m/s) / Hrms (m)",
               title = "Cross-shore current U and wave height Hrms (drives existing transport)")
for c in cases
    CM.lines!(ax_U, c.x, c.umean; linewidth = 1.5,
              linestyle = :solid, label = "U: $(c.label)")
    CM.lines!(ax_U, c.x, c.hrms; linewidth = 1.5,
              linestyle = :dot)
end
CM.axislegend(ax_U; position = :lb, labelsize = 8, nbanks=2)
CM.hidexdecorations!(ax_U; grid = false)

# Bed change
ax_bed = CM.Axis(fig[3, 1]; ylabel = "Δzb (m)",
                 title = "Bed change after $(T_HRS) hours")
for c in cases
    dz = c.zb_final .- z0[1:length(c.zb_final)]
    CM.lines!(ax_bed, c.x, dz; linewidth = 1.8, label = c.label)
end
CM.hlines!(ax_bed, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.axislegend(ax_bed; position = :lb, labelsize = 9)
CM.hidexdecorations!(ax_bed; grid = false)

# Profile
ax_prof = CM.Axis(fig[4, 1]; xlabel = "Cross-section x (m)",
                  ylabel = "Elevation (m)",
                  title = "Initial cross-section + final profiles")
CM.lines!(ax_prof, x, z0; color=:black, linewidth=2.5,
          linestyle=:dash, label="Initial")
CM.lines!(ax_prof, x, fill(0.0, length(x));
          color=:cyan, linewidth=1, linestyle=:dot, label="Water surface")
for c in cases
    CM.lines!(ax_prof, c.x, c.zb_final; linewidth = 1.5, label = "Final: $(c.label)")
end
CM.axislegend(ax_prof; position = :rt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_fluvial_riverbank_current_test.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
