#==============================================================================
q2d_jetty_longshore_drift.jl — Jetty blocking longshore drift (Q2D demo).

Demonstrates the CSHORE.jl quasi-2D transect-grid framework for a classic
coastal-engineering scenario: a jetty (groyne) that blocks longshore sediment
transport on a straight beach with persistent oblique waves.

Physics:
  - Planar beach, slope = 0.02, offshore depth = 5 m, dx = 2 m
  - N = 20 cross-shore transects at DY = 200 m spacing (4 km total)
  - Jetty at transect i_jetty = 14 (y = 2600 m)
  - Waves: Hrms = 1.3 m, Tp = 10 s, angle = 25° (transport in +y direction)
  - Simulation: 60 days, hourly BC windows, snapshot every 6 hours

Jetty implementation:
  The domain is split into two sub-grids at the jetty face:
    - Left sub-grid  (transects 1..14): open left BC, Qby_right=0 (jetty)
    - Right sub-grid (transects 15..20): Qby_left=0 (jetty), open right BC

  This cleanly enforces zero longshore flux through the jetty without any
  post-hoc correction; the y-Exner in each sub-grid sees the correct boundary.

Output:
  q2d_jetty_animation.gif  — 3-panel animated evolution
  q2d_jetty_hovmoller.png  — Hovmöller diagram of shoreline change
==============================================================================#

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."), io=devnull)

using CSHORE
import BasicModelInterface as BMI
using Printf
using CairoMakie

# ============================================================================
# Parameters
# ============================================================================

const DX         = 2.0          # cross-shore grid spacing (m)
const N          = 20           # number of transects
const DY         = 200.0        # transect spacing (m)
const I_JETTY    = 14           # transect index of jetty (1-based)
const SLOPE      = 0.02         # beach slope
const DEPTH_OFF  = 5.0          # offshore depth (m)
const HRMS       = 1.3          # offshore Hrms (m)
const TP         = 10.0         # peak period (s)
const WANGLE_DEG = 25.0         # wave angle (degrees from shore-normal, +y transport)
const SWL        = 0.0          # still water level (m)
const T_DAYS     = 60.0         # simulation duration (days)
const DT_BC_H    = 1.0          # BC window (hours)
const SNAP_EVERY = 6            # snapshot every N BC windows (6 h)

# ============================================================================
# Build a single transect config
# ============================================================================

"""
    build_transect(t_bc, n_bc) -> CshoreConfig

Build one cross-shore transect config on a planar beach with oblique waves.
`t_bc` is the boundary-condition time series (s), `n_bc` is its length.
"""
function build_transect(t_bc::Vector{Float64}, n_bc::Int)
    xi_base, zi_base = planar_beach(offshore_depth=DEPTH_OFF, slope=SLOPE, dx=DX)
    # Replace the profile with a full beach+berm using beach_dune_profile so that
    # there are nodes above SWL for proper shoreline tracking.
    xi, zi = beach_dune_profile(
        offshore_depth  = DEPTH_OFF,
        offshore_dist   = DEPTH_OFF / SLOPE,     # = 250 m, matches planar slope
        beach_slope     = SLOPE,
        beach_width     = 40.0,                  # 40 m beach face
        dune_height     = 2.0,                   # 2 m dune
        dune_width      = 20.0,
        dx              = DX,
    )
    return build_config(
        bathymetry_x = xi,
        bathymetry_z = zi,
        dx           = DX,
        timebc       = t_bc,
        hrmsbc       = fill(HRMS,       n_bc),
        tpbc         = fill(TP,         n_bc),
        swlbc        = fill(SWL,        n_bc),
        wangbc       = fill(deg2rad(WANGLE_DEG), n_bc),
        options      = OptionFlags(iprofl=1, iangle=1, iroll=1, ismooth=1),
        sediment     = make_sediment(d50=0.3e-3),
        gamma        = 0.55,
    )
end

# ============================================================================
# Shoreline detection helper
# ============================================================================

"""
    find_shoreline_x(m) -> Float64

Return the x-coordinate of the still-water-level (SWL) intersection for
transect `m` using `state.jswl`.  Falls back to the seaward end if jswl == 0.
"""
function find_shoreline_x(m::CshoreBMI)
    jsl = m.state.jswl[1]
    jsl >= 2 && return m.state.xb[jsl]
    # fallback: first node with zb ≥ 0
    for j in 1:m.state.jmax[1]
        m.state.zb[j, 1] >= 0.0 && return m.state.xb[j]
    end
    return m.state.xb[m.state.jmax[1]]
end

# ============================================================================
# Cross-shore node nearest a given depth target
# ============================================================================

"""
    find_depth_node(m, z_target) -> Int

Return the index of the cross-shore node whose initial bed elevation is
closest to `z_target` (m, signed).  Used to pick a representative mid-surf
node for bed-change time series.
"""
function find_depth_node(m::CshoreBMI, z_target::Float64)
    nn = m.state.jmax[1]
    zb0 = [m.state.zb[j, 1] for j in 1:nn]
    _, idx = findmin(abs.(zb0 .- z_target))
    return idx
end

# ============================================================================
# Main simulation function
# ============================================================================

function run_jetty_demo()

    println("=" ^ 72)
    println("Q2D Jetty Longshore-Drift Demo")
    println("=" ^ 72)

    # ── Time vector ──────────────────────────────────────────────────────────
    t_end  = T_DAYS * 86400.0
    dt_bc  = DT_BC_H * 3600.0
    t_bc   = collect(0.0 : dt_bc : t_end)
    n_bc   = length(t_bc)
    n_steps = n_bc - 1

    @printf("Duration: %.0f days  |  BC windows: %d  |  Snapshot every %d windows\n",
            T_DAYS, n_steps, SNAP_EVERY)

    # ── Alongshore coordinate ─────────────────────────────────────────────────
    y = [(i - 1) * DY for i in 1:N]     # 0, 200, 400, …, 3800 m
    y_left  = y[1:I_JETTY]              # left sub-grid positions
    y_right = y[I_JETTY+1:end]          # right sub-grid positions

    # ── Build all transects ───────────────────────────────────────────────────
    println("Building $N transects …")
    all_cfgs = [build_transect(t_bc, n_bc) for _ in 1:N]
    transects = [CshoreBMI(cfg) for cfg in all_cfgs]

    # ── Create two sub-grids (left and right of jetty) ───────────────────────
    # Left sub-grid: updrift of jetty → Qby_right = 0 blocks sediment escaping
    left_grid = TransectGrid(
        transects[1:I_JETTY],
        Float64.(y_left);
        lsbc       = LongshoreBoundary(Qby_left=NaN, Qby_right=0.0),
        angle_mode = WaveAngleShoreline,
        wave_angle_0 = WANGLE_DEG * (π / 180.0),
    )

    # Right sub-grid: downdrift of jetty → Qby_left = 0 blocks incoming supply
    right_grid = TransectGrid(
        transects[I_JETTY+1:end],
        Float64.(y_right);
        lsbc       = LongshoreBoundary(Qby_left=0.0, Qby_right=NaN),
        angle_mode = WaveAngleShoreline,
        wave_angle_0 = WANGLE_DEG * (π / 180.0),
    )

    # ── Snapshot storage ─────────────────────────────────────────────────────
    n_snaps = length(SNAP_EVERY : SNAP_EVERY : n_steps)   # number of callback calls
    snap_times  = Float64[]          # simulation time (s) of each snapshot
    # Shoreline position x_sl(y, t): (N, n_snaps)
    # Longshore flux Qby at surf-zone mid-point: (N, n_snaps)
    x_sl_all  = Vector{Vector{Float64}}()    # list of N-vectors
    qby_all   = Vector{Vector{Float64}}()    # list of N-vectors (depth-integrated)
    dzb_surf_all = Vector{Vector{Float64}}() # list of N-vectors (mid-surf Δzb)

    # Initial shoreline position (will be subtracted to get change)
    x_sl0 = [find_shoreline_x(m) for m in transects]

    # Initial bed elevation at mid-surf node (z ≈ -1 m), one per transect
    j_surf = [find_depth_node(m, -1.0) for m in transects]
    zb0_surf = [transects[i].state.zb[j_surf[i], 1] for i in 1:N]

    println("Initial shoreline x_sl (same for all transects) ≈ $(round(x_sl0[1], digits=1)) m")
    println("Mid-surf node index ≈ $(j_surf[1])  (z ≈ -1 m)")

    # ── Step function: advance BOTH sub-grids one window ─────────────────────
    function dual_step!(itime::Int)
        step_transect_grid!(left_grid,  itime)
        step_transect_grid!(right_grid, itime)
    end

    # ── Callback: collect snapshots ───────────────────────────────────────────
    function snapshot!(itime::Int)
        push!(snap_times, t_bc[itime + 1])

        # Shoreline positions
        x_sl_now = [find_shoreline_x(m) for m in transects]
        push!(x_sl_all, x_sl_now)

        # Depth-integrated Qby at mid-surf node (average across transect)
        qby_now = Vector{Float64}(undef, N)
        for i in 1:N
            m = transects[i]
            bmi_compute_qby_total!(m)
            j = min(j_surf[i], m.state.jmax[1])
            qby_now[i] = m.state.qby_total[j]
        end
        push!(qby_all, qby_now)

        # Bed change at mid-surf node
        dzb_now = [transects[i].state.zb[j_surf[i], 1] - zb0_surf[i] for i in 1:N]
        push!(dzb_surf_all, dzb_now)
    end

    # ── Main time loop ────────────────────────────────────────────────────────
    println("Running simulation …")
    t_wall0 = time()
    for itime in 1:n_steps
        dual_step!(itime)
        if itime % SNAP_EVERY == 0 || itime == n_steps
            snapshot!(itime)
        end
        # Progress
        if itime % (n_steps ÷ 10) == 0
            pct = 100.0 * itime / n_steps
            @printf("  %5.1f%%  t = %.1f days  x_sl updrift = %.2f m  x_sl downdrift = %.2f m\n",
                    pct,
                    t_bc[itime + 1] / 86400.0,
                    find_shoreline_x(transects[I_JETTY])   - x_sl0[I_JETTY],
                    find_shoreline_x(transects[I_JETTY+1]) - x_sl0[I_JETTY+1])
        end
    end
    t_wall = time() - t_wall0
    @printf("Simulation finished in %.1f s\n", t_wall)

    # ── Convert snapshots to matrices ─────────────────────────────────────────
    n_snaps = length(snap_times)
    # x_sl_mat[i, k] = shoreline position of transect i at snapshot k
    x_sl_mat  = hcat(x_sl_all...)'  |> collect   # (n_snaps, N)
    qby_mat   = hcat(qby_all...)'   |> collect   # (n_snaps, N)
    dzb_mat   = hcat(dzb_surf_all...)' |> collect # (n_snaps, N)

    # Shoreline CHANGE in CSHORE coords (x increases landward, offshore boundary = x=0).
    # Positive raw Δx_sl = landward retreat (erosion).
    # We flip sign so that Δx_sl_plot > 0 = seaward advance (accretion), matching
    # the standard coastal-engineering convention.
    dx_sl_raw = x_sl_mat .- reshape(x_sl0, 1, N)  # raw: +ve = landward
    dx_sl_mat = -dx_sl_raw                           # plot: +ve = seaward (accretion)

    t_days_snaps = snap_times ./ 86400.0
    y_km = y ./ 1000.0

    jetty_y_km = y[I_JETTY] / 1000.0   # y coordinate of jetty in km

    # ── Diagnostics ──────────────────────────────────────────────────────────
    println("\nFinal shoreline change (last snapshot, +ve = seaward / accretion):")
    for i in [I_JETTY-2, I_JETTY-1, I_JETTY, I_JETTY+1, I_JETTY+2]
        1 <= i <= N || continue
        side = i <= I_JETTY ? "updrift " : "downdrift"
        @printf("  Transect %2d (y=%.0fm, %s): Δx_sl = %+.2f m\n",
                i, y[i], side, dx_sl_mat[end, i])
    end

    # ============================================================================
    # Animation: 3-panel
    # ============================================================================

    println("\nRendering animation …")
    outdir = @__DIR__
    anim_path = joinpath(outdir, "q2d_jetty_animation.gif")

    # Color range for Δx_sl
    dx_max = max(maximum(abs, dx_sl_mat), 0.1)

    fig_anim = Figure(size=(900, 950), backgroundcolor=:white)

    # Panel 1: Shoreline position x_sl(y)
    ax1 = Axis(fig_anim[1, 1];
        xlabel = "Alongshore position y (km)",
        ylabel = "Shoreline position x (m)",
        title  = "Shoreline x_sl(y, t)",
    )

    # Panel 2: Longshore flux Qby(y)
    ax2 = Axis(fig_anim[2, 1];
        xlabel = "Alongshore position y (km)",
        ylabel = "Longshore flux Qby (m²/s)",
        title  = "Depth-integrated longshore flux at mid-surf node",
    )

    # Panel 3: Cumulative Δzb at mid-surf node across time for all transects
    ax3 = Axis(fig_anim[3, 1];
        xlabel = "Time (days)",
        ylabel = "Bed change Δzb (m)",
        title  = "Cumulative bed change — mid-surf node (~z = -1 m)",
    )

    rowgap!(fig_anim.layout, 12)

    # Jetty vertical lines on panels 1 and 2
    for ax in (ax1, ax2)
        vlines!(ax, [jetty_y_km];
                color=:black, linewidth=2.5, linestyle=:dot)
        text!(ax, jetty_y_km + 0.02, 0.95;
              text="Jetty", space=:relative,
              align=(:left, :top), fontsize=10, color=:black)
    end

    # Pre-draw the Δzb(t) lines for all transects on panel 3 (static background)
    colors_transects = cgrad(:viridis, N; categorical=true)
    for i in 1:N
        alpha = (i == I_JETTY || i == I_JETTY+1) ? 1.0 : 0.4
        lw    = (i == I_JETTY || i == I_JETTY+1) ? 2.5 : 1.0
        lines!(ax3, t_days_snaps, dzb_mat[:, i];
               color     = (colors_transects[i], alpha),
               linewidth = lw,
               label     = (i == I_JETTY   ? "Updrift (i=$i)"   :
                            i == I_JETTY+1 ? "Downdrift (i=$i)" : nothing))
    end
    axislegend(ax3; position=:lt, labelsize=9)

    # Observable for current snapshot index
    snap_obs = Observable(1)

    # Panel 1 animated line — shoreline profile at snapshot k
    x_sl_obs = @lift(x_sl_mat[$snap_obs, :])
    lines!(ax1, y_km, x_sl_obs; color=:royalblue, linewidth=2.0)
    scatter!(ax1, [jetty_y_km], @lift([$x_sl_obs[I_JETTY]]);
             color=:black, markersize=10, marker=:diamond)

    # Panel 2 animated bars — Qby(y) at snapshot k
    qby_obs = @lift(qby_mat[$snap_obs, :])
    barplot!(ax2, y_km, qby_obs;
             color=@lift([qi >= 0 ? :steelblue : :firebrick for qi in $qby_obs]),
             strokewidth=0, gap=0.0)

    # Time indicator line on panel 3
    t_line_obs = @lift([t_days_snaps[$snap_obs]])
    vlines!(ax3, t_line_obs; color=:black, linewidth=1.5, linestyle=:dash)

    # Title with current time
    Label(fig_anim[0, 1];
          text     = @lift(@sprintf("Jetty Longshore-Drift Demo — t = %.1f days",
                                   t_days_snaps[$snap_obs])),
          fontsize = 14, font = :bold)

    # Set axis limits
    sl_range = extrema(x_sl_mat)
    sl_pad = max(0.5 * (sl_range[2] - sl_range[1]), 1.0)
    ylims!(ax1, sl_range[1] - sl_pad, sl_range[2] + sl_pad)

    qby_range = extrema(filter(isfinite, qby_mat))
    q_pad = max(0.1 * (qby_range[2] - qby_range[1]), 1e-6)
    ylims!(ax2, qby_range[1] - q_pad, qby_range[2] + q_pad)

    dzb_range = extrema(filter(isfinite, dzb_mat))
    d_pad = max(0.1 * (dzb_range[2] - dzb_range[1]), 0.01)
    ylims!(ax3, dzb_range[1] - d_pad, dzb_range[2] + d_pad)

    xlims!(ax1, minimum(y_km) - 0.1, maximum(y_km) + 0.1)
    xlims!(ax2, minimum(y_km) - 0.1, maximum(y_km) + 0.1)

    # Record animation — every other snapshot (≈ 12-h intervals)
    frame_indices = vcat(1:2:n_snaps, fill(n_snaps, 5))  # linger on final frame
    record(fig_anim, anim_path, frame_indices; framerate=8) do k
        snap_obs[] = k
    end
    println("Saved animation: $anim_path")

    # ============================================================================
    # Hovmöller diagram: Δx_sl(y, t)
    # ============================================================================

    println("Rendering Hovmöller diagram …")
    hov_path = joinpath(outdir, "q2d_jetty_hovmoller.png")

    fig_hov = Figure(size=(800, 500), backgroundcolor=:white)
    ax_hov = Axis(fig_hov[1, 1];
        xlabel = "Alongshore position y (km)",
        ylabel = "Time (days)",
        title  = "Hovmöller: Shoreline change Δx_sl (m)  [blue=accretion, red=erosion]",
    )

    # heatmap!(ax, x, y, z) where z is (length(x), length(y))
    # dx_sl_mat is (n_snaps, N) → transpose to (N, n_snaps)
    hm = heatmap!(ax_hov,
        y_km,
        t_days_snaps,
        dx_sl_mat';
        colormap   = :RdBu,
        colorrange = (-dx_max, dx_max),
    )
    Colorbar(fig_hov[1, 2], hm; label="Δx_sl (m)  [+ve = seaward]", width=15)

    # Jetty line
    vlines!(ax_hov, [jetty_y_km];
            color=:black, linewidth=2.5, linestyle=:dot)
    text!(ax_hov, jetty_y_km + 0.02, T_DAYS * 0.97;
          text="Jetty", align=(:left, :top), fontsize=11, color=:black)

    save(hov_path, fig_hov; px_per_unit=2)
    println("Saved Hovmöller: $hov_path")

    # ============================================================================
    # Final summary
    # ============================================================================

    println("\n" * "=" ^ 72)
    println("Summary of jetty effect at end of simulation:")
    println("  Updrift accretion  (transect $I_JETTY,   y=$(y[I_JETTY]) m):   " *
            @sprintf("Δx_sl = %+.2f m  (+ve = seaward)", dx_sl_mat[end, I_JETTY]))
    println("  Downdrift erosion  (transect $(I_JETTY+1), y=$(y[I_JETTY+1]) m): " *
            @sprintf("Δx_sl = %+.2f m  (-ve = landward)", dx_sl_mat[end, I_JETTY+1]))
    println("  Max accretion anywhere: " *
            @sprintf("%+.2f m", maximum(dx_sl_mat[end, :])))
    println("  Max erosion anywhere:   " *
            @sprintf("%+.2f m", minimum(dx_sl_mat[end, :])))
    println("=" ^ 72)
    println("Done.")

    return (; x_sl_mat, dx_sl_mat, qby_mat, dzb_mat, t_days_snaps, y_km, jetty_y_km)
end

# ============================================================================
# Entry point
# ============================================================================

result = run_jetty_demo()
