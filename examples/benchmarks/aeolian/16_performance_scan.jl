#==============================================================================
16_performance_scan.jl — Aeolian kernel performance benchmark

Concrete runtime measurements across grid resolution and feature-flag
combinations, on the same hypothetical Arctic profile as 14_*. Useful
to plan runs, identify expensive features, and document the
DiffusionConfig-CFL surprise (the wave-driven default `max_diffusivity
= 1000 m²/day` produces ~2000 sub-steps per daily BC window on a 1 m
grid — found accidentally during 14_arctic_composite development).

Each row of the scan runs a 30-day simulation (short enough to be
quick, long enough that JIT warmup is amortized) and reports
**μs per cell-step**. JIT warmup is done by an unmeasured first call
before the timing starts.

The scan covers:

  - Grid sizes:        N ∈ {50, 100, 300, 1000} cells
  - Feature combos:    7 progressively-richer configurations:
      C0 — no aeolian (control)
      C1 — minimal aeolian (no shear, no diffusion)
      C2 — + IWINDSHEAR=1
      C3 — + threshold extras (sheltering + bedslope)
      C4 — + dynamic moisture
      C5 — + DiffusionConfig (default max_diffusivity=1000 — slow)
      C6 — + DiffusionConfig (tuned max_diffusivity=1.0 — fast)

The C5 vs C6 comparison documents the diffusion-CFL pitfall.

Output: a table of μs/cell-step + a heatmap.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, ContourVegetation, WindShearConfig, DiffusionConfig
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# Profile builder — flat back-beach with vegetation contour at the
# landward end, scaled to whatever grid extent we choose.
# ------------------------------------------------------------------
function build_profile(N::Int, DX::Float64)
    x = collect(0.0:DX:((N - 1) * DX))
    L = (N - 1) * DX
    function pz(xi)
        # Three zones scaled to L
        if xi < 0.2 * L; return -3.0 + 3.0 * (xi / (0.2 * L))      # shoreface
        elseif xi < 0.27 * L; return 1.5 * (xi - 0.2*L) / (0.07*L)  # ramp
        elseif xi < 0.93 * L; return 1.5                            # back-beach
        else; return 1.5 + 2.5 * (xi - 0.93*L) / (0.07*L)           # bluff
        end
    end
    return x, [pz(xi) for xi in x]
end

# ------------------------------------------------------------------
# Build a simulation with a feature combo, run the timing
# ------------------------------------------------------------------
function run_combo(; combo::Symbol, N::Int)
    DX = 1.0
    x, z0 = build_profile(N, DX)
    n_days = 30
    SEC_PER_DAY = 86400.0
    timebc = collect(0.0:SEC_PER_DAY:(n_days * SEC_PER_DAY))
    ntimes = length(timebc)

    use_aeolian = combo != :C0
    use_shear   = combo in (:C2, :C3, :C4, :C5, :C6)
    use_extras  = combo in (:C3, :C4, :C5, :C6)
    use_moist   = combo in (:C4, :C5, :C6)
    use_diff    = combo in (:C5, :C6)
    diff_tuned  = combo == :C6

    Hrms0 = 0.05 / sqrt(2.0)
    cfg_kwargs = (
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes), wangbc = fill(0.0, ntimes),
        w10    = fill(12.0, ntimes), wangle = fill(0.0, ntimes),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
    )
    options = OptionFlags(
        iprofl = 1, iangle = 0,
        iaeolian = use_aeolian ? 1 : 0,
        iwindshear = use_shear ? 1 : 0,
        iwind = 0)
    aeolian = use_aeolian ? AeolianConfig(
        vegetation = ContourVegetation(z_contour = 1.5),
        Ck = 1.8, saturation_length = 5.0,
        dune_decay_length = 8.0,
        deposition_shape = :triangular,
        iuth_sheltering = use_extras,
        iuth_bedslope   = use_extras,
        sheltering_msigma = 1.5,
        moisture = use_moist ? 0.10 : 0.0,
        dry_time = use_moist ? (6 * 3600.0) : 0.0,
        moisture_dry = 0.0,
    ) : nothing
    windshear = use_shear ? WindShearConfig(
        kroy_alpha = 3.0, kroy_beta = 0.2,
        tau_smooth_sigma = 2.0,
        mask_bathymetry = true, lee_slope = 0.4,
    ) : nothing
    diffusion = use_diff ?
        DiffusionConfig(D_base = 0.005,
                        max_diffusivity = diff_tuned ? 1.0 : 1000.0,
                        thermal_control = false) : nothing

    cfg = build_config(; cfg_kwargs...,
                        options = options,
                        aeolian = aeolian,
                        windshear = windshear,
                        diffusion = diffusion)

    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    # Warmup: run 2 steps (un-timed) to force JIT compilation.
    for itime in 1:min(2, ntimes - 1)
        step_bc_window!(state, cfg, itime)
    end
    # Reset state to a fresh instance for the timed run.
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    # Timed run
    n_steps = ntimes - 1
    t0 = time()
    for itime in 1:n_steps
        step_bc_window!(state, cfg, itime)
    end
    elapsed = time() - t0
    cell_steps = n_steps * N
    return (
        combo = combo, N = N,
        elapsed_s = elapsed,
        n_steps = n_steps,
        ms_per_step = 1000 * elapsed / n_steps,
        us_per_cell_step = 1e6 * elapsed / cell_steps,
    )
end

# ------------------------------------------------------------------
# Run scan
# ------------------------------------------------------------------
combos = (:C0, :C1, :C2, :C3, :C4, :C5, :C6)
combo_labels = Dict(
    :C0 => "C0 baseline (no aeolian)",
    :C1 => "C1 aeolian only",
    :C2 => "C2 + windshear",
    :C3 => "C3 + threshold extras",
    :C4 => "C4 + dynamic moisture",
    :C5 => "C5 + diffusion (default 1000)",
    :C6 => "C6 + diffusion (tuned 1)",
)
sizes = (50, 100, 300, 1000)

println("=== Aeolian kernel performance scan ===")
println("30-day BC window, dx = 1 m, single grain, varying N and feature combo.")
println()
@printf("%-35s | %s\n", "feature combo", join([@sprintf("N=%4d", N) for N in sizes], "  "))
println("─" ^ 80)

results = Dict{Tuple{Symbol, Int}, NamedTuple}()
for combo in combos
    row = ""
    for N in sizes
        r = run_combo(combo = combo, N = N)
        results[(combo, N)] = r
        row *= @sprintf("  %6.2f", r.us_per_cell_step)
    end
    @printf("%-35s |  μs/cell-step:%s\n", combo_labels[combo], row)
end

# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1300, 800), backgroundcolor=:white)

ax = CM.Axis(fig[1, 1]; xlabel = "Grid size N", ylabel = "μs / cell-step (timed)",
             title = "Per-cell-step cost vs grid size",
             xscale = log10, yscale = log10)
combo_colors = (:gray, :royalblue, :darkblue, :purple,
                :darkorange, :firebrick, :darkgreen)
for (i, combo) in enumerate(combos)
    ys = [results[(combo, N)].us_per_cell_step for N in sizes]
    CM.lines!(ax, collect(sizes), ys; color = combo_colors[i], linewidth = 1.8,
              label = combo_labels[combo])
    CM.scatter!(ax, collect(sizes), ys; color = combo_colors[i], markersize = 8)
end
CM.axislegend(ax; position = :rt, labelsize = 9)

ax2 = CM.Axis(fig[1, 2]; xlabel = "Grid size N", ylabel = "ms / BC-window step",
              title = "Total ms per BC window (per simulation step)",
              xscale = log10, yscale = log10)
for (i, combo) in enumerate(combos)
    ys = [results[(combo, N)].ms_per_step for N in sizes]
    CM.lines!(ax2, collect(sizes), ys; color = combo_colors[i], linewidth = 1.8,
              label = combo_labels[combo])
    CM.scatter!(ax2, collect(sizes), ys; color = combo_colors[i], markersize = 8)
end
CM.axislegend(ax2; position = :rb, labelsize = 9)

CM.colgap!(fig.layout, 8)
outpath = joinpath(OUTDIR, "benchmark_aeolian_performance.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
