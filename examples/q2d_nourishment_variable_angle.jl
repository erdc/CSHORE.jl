#!/usr/bin/env julia
#==============================================================================
q2d_nourishment_variable_angle.jl
Quasi-2D coastal evolution: beach nourishment under variable wave direction.

Demonstrates Pelnard-Considère (1956) diffusion of a nourishment mound when
wave direction alternates (seasonal / storm variability) rather than being
constant.  Variable wave direction produces net diffusion that is symmetric
(spreading without net drift) when the mean angle is zero, or asymmetric
(diffusion + migration) when the mean is non-zero.

Setup
-----
  - 30 cross-shore transects, 300 m apart (8.7 km total alongshore extent)
  - Planar beach (slope 0.02, offshore depth 6 m)
  - Nourishment: Gaussian seaward shift centred at y = 4.35 km (domain mid)
    with amplitude 50 m and σ = 1.2 km
  - Wave forcing: Hrms = 1.8 m, Tp = 12 s, θ₀ = 0° mean with time-variable
    oscillation of ±25° (seasonal cycle, period 30 days) PLUS a persistent
    +10° bias (net longshore drift toward +y).
  - 120-day simulation, hourly BC windows, snapshot every 24 h

Output
------
  q2d_nourishment_va_animation.gif  — plan-form shoreline + Qby animation
  q2d_nourishment_va_hovmoller.png  — Hovmöller Δx_sl(y, t)
  q2d_nourishment_va_volume.png     — cumulative nourishment volume balance

Run
---
  julia --project examples/q2d_nourishment_variable_angle.jl
==============================================================================#

using CSHORE
using CairoMakie
using Printf
import BasicModelInterface as BMI

# ─── parameters ──────────────────────────────────────────────────────────────
const N_TR     = 30            # number of transects
const DY       = 300.0         # alongshore spacing (m)
const DX       = 2.0           # cross-shore grid spacing (m)

const H_DEEP   = 6.0           # offshore depth (m)
const SLOPE    = 0.02          # beach slope
const X_SL0    = H_DEEP / SLOPE  # baseline shoreline (m) = 300

const NOURISH_AMP   = 50.0     # max extra beach width at nourishment centre (m)
const NOURISH_SIGMA = 1200.0   # Gaussian σ (m)

const HRMS0    = 1.8           # offshore Hrms (m)  (≈ Hs = 2.5 m / √2)
const TP       = 12.0          # peak period (s)
const SWL      = 0.0

# Wave direction: seasonal oscillation ±25° with +10° persistent bias
const THETA_BIAS = 10.0        # persistent bias (degrees, +y transport)
const THETA_AMP  = 25.0        # seasonal amplitude (degrees)
const THETA_PERIOD = 30.0      # oscillation period (days)

const DAYS     = 120           # total simulation duration
const DT_BC_H  = 1.0           # BC window (hours)
const N_BC     = floor(Int, DAYS * 24 / DT_BC_H) + 1
const T_BC     = collect(range(0.0, DAYS * 86400.0; length=N_BC))

# Snapshot every 24 h
const SNAP_EVERY_H = 24
const SNAP_EVERY   = floor(Int, SNAP_EVERY_H / DT_BC_H)

# ─── time-varying wave angle ──────────────────────────────────────────────────
# θ(t) = θ_bias + θ_amp · sin(2π t / T_period)   [degrees → radians]
const T_PERIOD_S = THETA_PERIOD * 86400.0
const WANGBC = @. deg2rad(THETA_BIAS + THETA_AMP * sin(2π * T_BC / T_PERIOD_S))

# ─── build transects ─────────────────────────────────────────────────────────
function build_transects()
    y_pos = collect(range(0.0, (N_TR - 1) * DY; length=N_TR))
    y_nourish = (N_TR - 1) * DY / 2.0  # centre of domain

    transects = CshoreBMI[]
    println("Building $N_TR transects …")

    for i in 1:N_TR
        yi  = y_pos[i]
        extra = NOURISH_AMP * exp(-0.5 * ((yi - y_nourish) / NOURISH_SIGMA)^2)

        # Nourished profile: shift seaward so SWL crossing at x = X_SL0 + extra
        x_end = X_SL0 + extra + 120.0
        xp    = collect(0.0:DX:x_end)
        # zb = -H_DEEP + SLOPE*(x - extra)  →  zb=0 at x = X_SL0 + extra
        zp = Float64[-H_DEEP + SLOPE * max(0.0, xi - extra) for xi in xp]
        x_sl = X_SL0 + extra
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
            wangbc       = copy(WANGBC),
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

# ─── shoreline helper ────────────────────────────────────────────────────────
function shoreline_x(m::CshoreBMI)::Float64
    jsl = m.state.jswl[1]
    jsl >= 2 && return m.state.xb[jsl]
    for j in 1:m.state.jmax[1]
        m.state.zb[j, 1] >= 0.0 && return m.state.xb[j]
    end
    return m.state.xb[m.state.jmax[1]]
end

# ─── run simulation ───────────────────────────────────────────────────────────
function run_sim()
    y_pos, transects = build_transects()
    y_nourish = (N_TR - 1) * DY / 2.0

    grid = TransectGrid(
        transects, y_pos;
        angle_mode   = WaveAngleShoreline,
        wave_angle_0 = deg2rad(THETA_BIAS),   # baseline angle for feedback
        lsbc         = LongshoreBoundary(),    # open lateral BCs
    )

    xsl0 = [shoreline_x(m) for m in transects]
    println("Initial shoreline: min=$(round(minimum(xsl0);digits=1)) m  " *
            "max=$(round(maximum(xsl0);digits=1)) m  " *
            "nourishment peak=$(round(maximum(xsl0)-minimum(xsl0);digits=1)) m extra")

    # ── Snapshot storage ──────────────────────────────────────────────────────
    n_steps  = N_BC - 1
    snaps_at = vcat(0, collect(SNAP_EVERY:SNAP_EVERY:n_steps), n_steps) |> unique |> sort
    n_snap   = length(snaps_at)

    xsl_hist  = Matrix{Float64}(undef, N_TR, n_snap)
    qby_hist  = Matrix{Float64}(undef, N_TR, n_snap)
    theta_hist = Vector{Float64}(undef, n_snap)   # mean wave angle at this time
    t_hist    = Vector{Float64}(undef, n_snap)

    snap_idx = Dict(s => i for (i, s) in enumerate(snaps_at))

    function record!(itime)
        si = snap_idx[itime]
        for i in 1:N_TR
            xsl_hist[i, si] = shoreline_x(transects[i])
            m  = transects[i]
            nn = m.state.jmax[1]
            bmi_compute_qby_total!(m)
            jmid = clamp(nn ÷ 2, 1, nn)
            qby_hist[i, si] = m.state.qby_total[jmid]
        end
        t_hist[si]     = itime == 0 ? 0.0 : T_BC[itime + 1]
        theta_hist[si] = itime == 0 ? WANGBC[1] : WANGBC[min(itime + 1, N_BC)]
    end

    record!(0)

    println("Running $n_steps BC windows …")
    t0 = time()
    for itime in 1:n_steps
        step_transect_grid!(grid, itime)
        itime ∈ snaps_at && record!(itime)
        if itime % (SNAP_EVERY * 7) == 0
            pct = round(100itime / n_steps; digits=1)
            t_d = round(T_BC[itime + 1] / 86400; digits=1)
            θ_d = round(rad2deg(WANGBC[min(itime+1, N_BC)]); digits=1)
            print("\r  $(pct)% — day $t_d  θ=$(θ_d)°")
        end
    end
    println("\nDone ($(round(time()-t0;digits=1)) s).  $(n_snap) snapshots.")

    return y_pos, xsl0, xsl_hist, qby_hist, theta_hist, t_hist, y_nourish
end

# ─── main ────────────────────────────────────────────────────────────────────
y_pos, xsl0, xsl_hist, qby_hist, theta_hist, t_hist, y_nourish =
    run_sim()

# CSHORE convention: x=0 at offshore, x increases landward.
# Seaward advance (accretion) → x_sl decreases → raw dxsl < 0.
# We negate for plotting so +ve = seaward (accretion), matching coastal convention.
dxsl_raw = xsl_hist .- xsl0   # raw: +ve = landward retreat
dxsl     = -dxsl_raw           # plot: +ve = seaward advance (accretion)
t_day  = t_hist ./ 86400.0
y_km   = y_pos ./ 1e3
n_snap = length(t_hist)

println("\nFinal shoreline change:")
println("  min Δx_sl = $(round(minimum(dxsl[:,end]);digits=2)) m  (−ve = erosion)")
println("  max Δx_sl = $(round(maximum(dxsl[:,end]);digits=2)) m  (+ve = accretion)")

# ─── Volume balance plot ──────────────────────────────────────────────────────
println("Saving volume balance …")
# Nourishment volume ≈ DY * sum(Δx_sl(y, t)) * DX * (some representative depth)
# Simpler: sum of Δx_sl acts as a proxy for plan-form volume change
vol_nourish_snap = [DY * sum(dxsl[:, si]) for si in 1:n_snap]  # m²

fig_v = Figure(size=(760, 340), fontsize=13)
ax_v  = Axis(fig_v[1, 1];
    xlabel = "Time (days)",
    ylabel = "Σ Δx_sl · Δy  (m²)  [proxy for plan-form volume]",
    title  = "Nourishment volume budget — variable wave direction")
lines!(ax_v, t_day, vol_nourish_snap; color=:royalblue, linewidth=2)
hlines!(ax_v, [0.0]; color=(:gray60, 0.6), linewidth=1)
vpath = joinpath(@__DIR__, "q2d_nourishment_va_volume.png")
save(vpath, fig_v; px_per_unit=2)
println("  → $vpath")

# ─── Hovmöller ────────────────────────────────────────────────────────────────
println("Saving Hovmöller …")
fig_h = Figure(size=(800, 480), fontsize=13)
ax_h  = Axis(fig_h[1, 1];
    xlabel = "Alongshore position y (km)",
    ylabel = "Time (days)",
    title  = "Shoreline change Δx_sl (m)  [variable wave direction]")
clim  = max(maximum(abs.(dxsl)), 0.1)
hm    = heatmap!(ax_h, y_km, t_day, dxsl';
    colormap=:RdBu, colorrange=(-clim, clim))
Colorbar(fig_h[1, 2], hm; label="Δx_sl (m)", width=15)
vlines!(ax_h, [y_nourish / 1e3]; color=:black, linestyle=:dash,
        linewidth=1.5, label="Nourishment centre")
axislegend(ax_h; position=:rt, framevisible=false)
hov_path = joinpath(@__DIR__, "q2d_nourishment_va_hovmoller.png")
save(hov_path, fig_h; px_per_unit=2)
println("  → $hov_path")

# ─── Plan-form animation ──────────────────────────────────────────────────────
println("Building plan-form animation …")

fig = Figure(size=(1100, 560), fontsize=13)

ax1 = Axis(fig[1, 1];
    xlabel = "Alongshore position y (km)",
    ylabel = "Shoreline position x_sl (m)",
    title  = "Plan-form shoreline  (nourishment diffusion & migration)")

ax2 = Axis(fig[1, 2];
    xlabel = "Alongshore position y (km)",
    ylabel = "Longshore flux Qby (m²/s)",
    title  = "Mid-transect longshore transport")

# Static reference elements
lines!(ax1, y_km, xsl0; color=(:gray40, 0.7), linestyle=:dash,
       linewidth=1.5, label="t = 0")
vlines!(ax1, [y_nourish / 1e3]; color=(:black, 0.4), linestyle=:dot, linewidth=1.2)
vlines!(ax2, [y_nourish / 1e3]; color=(:black, 0.4), linestyle=:dot, linewidth=1.2)
hlines!(ax2, [0.0]; color=(:gray60, 0.5), linewidth=1.0)

# Observables
xsl_obs = Observable(xsl_hist[:, 1])
qby_obs = Observable(qby_hist[:, 1])
θ_obs   = Observable(rad2deg(theta_hist[1]))

# Dynamic elements
lines!(ax1, y_km, xsl_obs; color=:royalblue, linewidth=2.5, label="Current")
band!(ax1, y_km, Observable(xsl0), xsl_obs; color=(:royalblue, 0.20))
axislegend(ax1; position=:lt, framevisible=false)
lines!(ax2, y_km, qby_obs; color=:darkorange, linewidth=2.5)

# Time label showing angle
txt_lbl = Label(fig[2, :],
    @lift(@sprintf("t = %.1f days  |  θ(t) = %+.1f°  (bias %+.0f° + %.0f° seasonal)",
           t_day[1], $θ_obs, THETA_BIAS, THETA_AMP));
    halign=:center, fontsize=15, font=:bold)

# Axis limits
Qmax = max(maximum(abs.(qby_hist)), 1e-9)
xlims!(ax1, y_km[1], y_km[end])
xlims!(ax2, y_km[1], y_km[end])
ylims!(ax1, minimum(xsl0) - 20, maximum(xsl0) + 30)
ylims!(ax2, -Qmax * 1.2, Qmax * 1.2)

gif_path = joinpath(@__DIR__, "q2d_nourishment_va_animation.gif")
record(fig, gif_path, 1:n_snap; framerate=8) do si
    xsl_obs[] = xsl_hist[:, si]
    qby_obs[] = qby_hist[:, si]
    θ_obs[]   = rad2deg(theta_hist[si])
    txt_lbl.text[] = @sprintf(
        "t = %.1f days  |  θ(t) = %+.1f°  (bias %+.0f° + %.0f° seasonal)",
        t_day[si], rad2deg(theta_hist[si]), THETA_BIAS, THETA_AMP)
end
println("  → $gif_path")
println("\nAll outputs saved.")
