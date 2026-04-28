#!/usr/bin/env julia
#==============================================================================
q2d_oblique_wave_evolution.jl
Quasi-2D coastal evolution: oblique waves reshaping a beach with a mid-coast
nourishment mound.

Setup
-----
  - 20 cross-shore transects, 250 m apart (5 km total alongshore extent)
  - Planar beach; nourishment is modelled by shifting each transect's profile
    seaward (Gaussian excess beach width centred at y = 2.5 km, max = 40 m)
  - Persistent oblique waves (Hrms ≈ 1.06 m, Tp = 10 s, θ = 15°)
    drive a net longshore transport in the +y direction
  - The nourishment diffuses and migrates downdrift — textbook
    Pelnard-Considère coastal diffusion

Output
------
  - q2d_plan_form_animation.gif   : animated plan-form (shoreline + Qby)
  - q2d_hovmoller_shoreline.png   : Hovmöller Δx_sl(y,t)

Run
---
  julia --project examples/q2d_oblique_wave_evolution.jl
==============================================================================#

using CSHORE
using CairoMakie
using Printf
import BasicModelInterface as BMI

# ─── parameters ──────────────────────────────────────────────────────────────
const N_TR   = 20          # number of transects
const DY     = 250.0       # alongshore spacing (m)
const DX     = 2.0         # cross-shore grid spacing (m)

const H_DEEP = 6.0         # offshore depth (m)
const SLOPE  = 0.02        # beach slope
const X_SL0  = H_DEEP / SLOPE  # baseline shoreline position (m) = 300

const NOURISH_AMP   = 40.0    # max extra beach width at nourishment centre (m)
const NOURISH_SIGMA = 1500.0  # Gaussian half-width (m)
const Y_NOURISH     = (N_TR - 1) * DY / 2.0   # centre of nourishment (m)

const HRMS0  = 1.06            # offshore Hrms (m) ≈ Hs=1.5 m / √2
const TP     = 10.0
const THETA  = deg2rad(15.0)   # 15° oblique — transport in +y direction
const SWL    = 0.0

const DT_BC_H   = 1.0          # BC window width (hours)
const DAYS      = 30           # total simulation (days)
const N_BC      = floor(Int, DAYS * 24 / DT_BC_H) + 1
const T_BC      = collect(range(0.0, DAYS * 86400.0; length=N_BC))
const OUT_EVERY = 12           # snapshot every 12 h

# ─── build transects ─────────────────────────────────────────────────────────
function build_transects()
    y_pos = collect(range(0.0, (N_TR - 1) * DY; length=N_TR))
    transects = CshoreBMI[]

    println("Building $N_TR transects …")
    for i in 1:N_TR
        yi = y_pos[i]

        # Nourishment: Gaussian extra beach width → shifts shoreline seaward
        extra = NOURISH_AMP * exp(-0.5 * ((yi - Y_NOURISH) / NOURISH_SIGMA)^2)

        # Nourished profile: shift the whole profile seaward by `extra`.
        # The SWL crossing (zb = 0) is at x = X_SL0 + extra.
        # Use zb = -H_DEEP + SLOPE*(x - extra) so zb=0 at x = X_SL0 + extra.
        x_end = X_SL0 + extra + 100.0   # 100 m dry backshore
        xp    = collect(0.0:DX:x_end)
        zp    = Float64[-H_DEEP + SLOPE * max(0.0, xi - extra) for xi in xp]
        # Dry backshore: flat at ~0 m elevation
        x_sl  = X_SL0 + extra
        for (k, xi) in enumerate(xp)
            xi > x_sl && (zp[k] = 0.0)
        end

        cfg = build_config(
            bathymetry_x = xp,
            bathymetry_z = zp,
            dx           = DX,
            timebc       = T_BC,
            hrmsbc       = fill(HRMS0, N_BC),
            tpbc         = fill(TP,    N_BC),
            swlbc        = fill(SWL,   N_BC),
            wangbc       = fill(THETA, N_BC),
            options      = OptionFlags(
                iprofl = 1,
                iangle = 1,
                iroll  = 1,
                ismooth= 1,
            ),
            gamma = 0.55,
        )
        push!(transects, CshoreBMI(cfg))
        print("\r  $i / $N_TR")
    end
    println()
    return y_pos, transects
end

# ─── shoreline position helper ───────────────────────────────────────────────
function shoreline_x(m::CshoreBMI)::Float64
    jsl = m.state.jswl[1]
    jsl >= 2 && return m.state.xb[jsl]
    # fallback: first node with zb ≥ 0
    for j in 1:m.state.jmax[1]
        m.state.zb[j, 1] >= 0.0 && return m.state.xb[j]
    end
    return m.state.xb[m.state.jmax[1]]
end

# ─── run Q2D simulation ───────────────────────────────────────────────────────
function run_q2d()
    y_pos, transects = build_transects()

    grid = TransectGrid(transects, y_pos;
        angle_mode   = WaveAngleShoreline,
        wave_angle_0 = THETA,
        lsbc = LongshoreBoundary(),   # open lateral boundaries
    )

    xsl0 = [shoreline_x(m) for m in transects]
    println("Initial shoreline:  min=$(round(minimum(xsl0),digits=1)) m, " *
            "max=$(round(maximum(xsl0),digits=1)) m, " *
            "excess=$(round(maximum(xsl0)-minimum(xsl0),digits=1)) m")

    # Pre-allocate snapshot storage
    n_steps  = N_BC - 1
    snaps_at = vcat(0, collect(OUT_EVERY:OUT_EVERY:n_steps), n_steps) |> unique |> sort
    n_snap   = length(snaps_at)

    xsl_hist = Matrix{Float64}(undef, N_TR, n_snap)
    qby_hist = Matrix{Float64}(undef, N_TR, n_snap)
    t_hist   = Vector{Float64}(undef, n_snap)

    # Record initial state (itime=0)
    snap_idx = Dict(s => i for (i, s) in enumerate(snaps_at))
    function record!(itime)
        si = snap_idx[itime]
        for i in 1:N_TR
            xsl_hist[i, si] = shoreline_x(transects[i])
            m  = transects[i]
            nn = m.state.jmax[1]
            bmi_compute_qby_total!(m)
            qby_hist[i, si] = m.state.qby_total[clamp(nn ÷ 2, 1, nn)]
        end
        t_hist[si] = itime == 0 ? 0.0 : T_BC[itime + 1]
    end

    record!(0)

    println("Running $(n_steps) BC windows …")
    for itime in 1:n_steps
        step_transect_grid!(grid, itime)
        itime ∈ snaps_at && record!(itime)
        if itime % (OUT_EVERY * 4) == 0
            pct = round(100itime / n_steps, digits=1)
            t_d = round(T_BC[itime+1] / 86400, digits=1)
            print("\r  $(pct)% — day $t_d")
        end
    end
    println("\nDone. $(n_snap) snapshots.")

    return y_pos, xsl0, xsl_hist, qby_hist, t_hist
end

# ─── main ────────────────────────────────────────────────────────────────────
y_pos, xsl0, xsl_hist, qby_hist, t_hist = run_q2d()

dxsl  = xsl_hist .- xsl0       # change relative to initial (CSHORE coords: +ve = landward)
# Note: in CSHORE, x=0 is the offshore boundary and x increases onshore.
# So seaward advance (accretion) gives NEGATIVE dxsl; landward retreat (erosion) gives POSITIVE.
# For plotting we negate so that: +ve = seaward/accretion (blue), -ve = erosion (red).
dxsl_plot = -dxsl   # sign-flipped for intuitive coastal-engineering convention
t_day = t_hist ./ 86400.0
n_snap = length(t_hist)

println("\nFinal shoreline change:")
println("  min = $(round(minimum(dxsl_plot[:,end]),digits=2)) m  (−ve = erosion)")
println("  max = $(round(maximum(dxsl_plot[:,end]),digits=2)) m  (+ve = accretion)")

# ─── Hovmöller (static) ──────────────────────────────────────────────────────
println("Saving Hovmöller …")
fig_h = Figure(size=(760, 420), fontsize=13)
ax_h  = Axis(fig_h[1, 1];
    xlabel = "Alongshore position y (km)",
    ylabel = "Time (days)",
    title  = "Shoreline change (m)  [blue = accretion, red = erosion]",
)
clim  = max(maximum(abs.(dxsl_plot)), 0.1)
hm    = heatmap!(ax_h, y_pos ./ 1e3, t_day, dxsl_plot';
    colormap=:RdBu, colorrange=(-clim, clim))
Colorbar(fig_h[1, 2], hm; label="Δx_sl (m)  [+ve = seaward]")
vlines!(ax_h, [Y_NOURISH / 1e3]; color=:black, linestyle=:dash,
        linewidth=1.5, label="Nourishment centre")
axislegend(ax_h; position=:rt, framevisible=false)
hov_path = joinpath(@__DIR__, "q2d_hovmoller_shoreline.png")
save(hov_path, fig_h; px_per_unit=2)
println("  → $hov_path")

# ─── Plan-form animation ──────────────────────────────────────────────────────
println("Building animation …")
fig = Figure(size=(1050, 460), fontsize=13)

ax1 = Axis(fig[1, 1];
    xlabel = "Alongshore position y (km)",
    ylabel = "Shoreline position x_sl (m)",
    title  = "Plan-form shoreline evolution")

ax2 = Axis(fig[1, 2];
    xlabel = "Alongshore position y (km)",
    ylabel = "Longshore flux Qby (m²/s)",
    title  = "Mid-transect longshore transport")

# Static elements
y_km = y_pos ./ 1e3
lines!(ax1, y_km, xsl0; color=(:gray40, 0.7), linestyle=:dash,
       linewidth=1.5, label="t = 0 (initial)")
hlines!(ax2, [0.0]; color=(:gray60, 0.6), linewidth=1.0)
vlines!(ax1, [Y_NOURISH / 1e3]; color=(:black, 0.4), linestyle=:dot, linewidth=1.2)
vlines!(ax2, [Y_NOURISH / 1e3]; color=(:black, 0.4), linestyle=:dot, linewidth=1.2)

# Observables
xsl_obs = Observable(xsl_hist[:, 1])
qby_obs = Observable(qby_hist[:, 1])
txt     = Label(fig[2, :], "t = 0.0 days"; halign=:center, fontsize=15, font=:bold)

# Dynamic lines
lines!(ax1, y_km, xsl_obs; color=:royalblue, linewidth=2.5, label="Current")
band!(ax1, y_km, Observable(xsl0), xsl_obs; color=(:royalblue, 0.20))
axislegend(ax1; position=:lt, framevisible=false)

lines!(ax2, y_km, qby_obs; color=:darkorange, linewidth=2.5)

# Fix axis limits
Qmax = max(maximum(abs.(qby_hist)), 1e-9)
xlims!(ax1, y_km[1], y_km[end])
xlims!(ax2, y_km[1], y_km[end])
ylims!(ax1, minimum(xsl0) - 15, maximum(xsl0) + 25)
ylims!(ax2, -Qmax * 1.2, Qmax * 1.2)

gif_path = joinpath(@__DIR__, "q2d_plan_form_animation.gif")
record(fig, gif_path, 1:n_snap; framerate=8) do si
    xsl_obs[] = xsl_hist[:, si]
    qby_obs[] = qby_hist[:, si]
    txt.text[] = @sprintf("t = %.1f days  (θ = 15°, +y transport)", t_day[si])
end
println("  → $gif_path")
println("\nAll outputs saved.")
