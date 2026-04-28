#!/usr/bin/env julia
#==============================================================================
q2d_sedex2_multibeam.jl
Quasi-2D bathymetric evolution from SEDEX2 Oysterville multibeam survey.

Uses the August 2016 multibeam bathymetry (Oysterville, WA) to initialize
10 cross-shore transects in the Q2D framework.  Each transect is extracted
as a Y-band-averaged cross-shore slice from the multibeam point cloud, then
supplemented with a synthetic beach face and dune above the SWL (the
multibeam covers only the subaqueous portion: z ≈ -12 to -1.3 m).

To show how different cross-shore bathymetries interact through longshore
processes, each transect is run TWICE:
  • Q2D  — all transects coupled via the y-Exner equation and shoreline
            angle feedback (∂Qby/∂y drives bed change at every node)
  • 1D   — each transect evolved independently; no exchange with neighbours

The difference Q2D − 1D isolates the contribution of alongshore sediment
redistribution.  Transects whose sandbars produce more (or less) longshore
flux than their neighbours gain or lose sediment through the coupling —
the cross-shore profile shape sets the local Qby, which drives gradients
and therefore bed change in the adjacent transects.

Coordinate system (multibeam file)
------------------------------------
  X  =  easting   (m, state plane)    → increases landward (westward on this coast)
  Y  =  northing  (m, state plane)    → increases northward (alongshore)
  Z  =  elevation (m, NAVD88)         → negative offshore
  The coast faces roughly west; shore-normal is ≈ E-W (X direction).

CSHORE coordinate system
------------------------
  x = 0 at offshore boundary, increases landward.
  So  x_cshore = X - X_min  (offset so offshore edge = 0).

Beach extension above SWL
--------------------------
  Linear beach face from SWL (z=0) to berm (z=1.5 m) at 0.08 slope;
  then linear dune from berm to dune crest (z=4 m) at 0.15 slope;
  then flat backshore.

Output
------
  q2d_mbes_bathy.png                — initial 2D bathymetric map
  q2d_mbes_animation.gif            — plan-form animation (Q2D + 1D)
  q2d_mbes_hovmoller.png            — Hovmöller Δx_sl(y, t)  [Q2D only]
  q2d_mbes_coupling_profiles.png    — cross-shore profile evolution Q2D vs 1D
  q2d_mbes_coupling_hovmoller.png   — coupling effect Δ(Q2D − 1D) shoreline

Run
---
  julia --project examples/q2d_sedex2_multibeam.jl
==============================================================================#

using CSHORE
using CairoMakie
using Printf
using Statistics
import BasicModelInterface as BMI

# ─── paths ───────────────────────────────────────────────────────────────────
const MBES_FILE = "/Users/ncohn/Documents/CSHORE/SEDEX2/Multibeam/" *
                  "2016-08_Oysterville_MBES_RTK_50cm_prelim.txt"

# ─── Q2D parameters ──────────────────────────────────────────────────────────
const N_TR      = 10           # number of transects
const DX        = 2.0          # cross-shore grid spacing (m)
const BAND_W    = 50.0         # half-width of Y-band for each transect (m)

# Wave forcing (NW swell typical for NW WA coast)
const HRMS0     = 1.1          # offshore Hrms (m)  ≈ Hs = 1.5 m / √2
const TP        = 14.0         # peak period (s)
const THETA_DEG = 15.0         # wave angle (deg, NW swell → +y transport)
const SWL       = 0.0

# Synthetic beach extension parameters (above SWL)
const BEACH_SLOPE  = 0.08      # beach face slope
const DUNE_SLOPE   = 0.15      # dune face slope
const BERM_ELEV    = 1.5       # berm crest elevation (m)
const DUNE_ELEV    = 4.0       # dune crest elevation (m)

const DAYS      = 30           # simulation duration
const DT_BC_H   = 1.0          # BC window (hours)
const N_BC      = floor(Int, DAYS * 24 / DT_BC_H) + 1
const T_BC      = collect(range(0.0, DAYS * 86400.0; length=N_BC))
const SNAP_EVERY = 12          # every 12 h

# All transects shown in the cross-profile comparison figure (all N_TR)
const PROFILE_TR = collect(1:N_TR)

# ── Multibeam artefact removal ───────────────────────────────────────────────
# Diagnostic analysis (20 m bin statistics across the full survey) shows a
# systematic multibeam artefact centred near x ≈ 1400 m.  In the 20 m bin at
# x = 1400 m the MEDIAN elevation is -4.94 m while the 10th-percentile from
# the deepest side is -6.30 m — consistent with the surrounding smooth
# shallowing trend of ≈ 0.41 cm/m.  More than 90 % of raw soundings are
# anomalously shallow at that location, so even percentile-based filters fail
# (the artefact saturates the local distribution).
#
# Fix: linearly interpolate between two clean anchor values that bracket the
# artefact zone (x = ARTIFACT_X_LO and x = ARTIFACT_X_HI).  Any bin whose
# bin-averaged elevation is shallower than the linear reference by more than
# ARTIFACT_THRESH is replaced by the reference value.  Applied per-profile
# immediately after bin-averaging, before beach extension.
const ARTIFACT_X_LO   = 1330.0   # clean anchor just upstream of artefact (m)
const ARTIFACT_X_HI   = 1460.0   # clean anchor just downstream of artefact (m)
const ARTIFACT_THRESH = 0.35     # max upward deviation above linear ref (m)

# ─── load multibeam ──────────────────────────────────────────────────────────
function load_mbes(path::String)
    println("Loading multibeam data from:\n  $path")
    println("  (reading $(round(stat(path).size / 1e6; digits=1)) MB …)")
    X = Float64[]; Y = Float64[]; Z = Float64[]
    sizehint!(X, 9_500_000)
    sizehint!(Y, 9_500_000)
    sizehint!(Z, 9_500_000)
    open(path) do f
        for line in eachline(f)
            i1 = findfirst(',', line)
            i2 = findlast(',',  line)
            isnothing(i1) || isnothing(i2) || i1 == i2 && continue
            push!(X, parse(Float64, line[1:i1-1]))
            push!(Y, parse(Float64, line[i1+1:i2-1]))
            push!(Z, parse(Float64, line[i2+1:end]))
        end
    end
    println("  Loaded $(length(X)) points.")
    println("  X (easting): $(round(minimum(X);digits=1)) – $(round(maximum(X);digits=1)) m")
    println("  Y (northing):$(round(minimum(Y);digits=1)) – $(round(maximum(Y);digits=1)) m")
    println("  Z (elev):    $(round(minimum(Z);digits=1)) – $(round(maximum(Z);digits=1)) m")
    return X, Y, Z
end

# ─── artefact removal helper ─────────────────────────────────────────────────
"""
    fix_artifact_zone!(xp, zp)

In-place removal of the multibeam artefact near x ≈ 1400 m.

Linearly interpolates between the two clean anchor elevations at
`ARTIFACT_X_LO` and `ARTIFACT_X_HI` to build a local reference, then
replaces any bin shallower than `reference + ARTIFACT_THRESH` with the
reference value.  Bins already at or below the reference are left untouched
so that genuine offshore structure is preserved.
"""
function fix_artifact_zone!(xp::Vector{Float64}, zp::Vector{Float64})
    i_lo = searchsortedlast(xp, ARTIFACT_X_LO)
    i_hi = searchsortedfirst(xp, ARTIFACT_X_HI)
    (i_lo < 2 || i_hi > length(xp)) && return
    z_lo = zp[i_lo]
    z_hi = zp[i_hi]
    span = xp[i_hi] - xp[i_lo]
    span <= 0 && return
    for i in (i_lo + 1):(i_hi - 1)
        t     = (xp[i] - xp[i_lo]) / span
        z_ref = z_lo + t * (z_hi - z_lo)   # linearly interpolated reference
        zp[i] > z_ref + ARTIFACT_THRESH && (zp[i] = z_ref)
    end
end

# ─── extract cross-shore transect from multibeam ─────────────────────────────
"""
    extract_transect(X, Y, Z, X_min, y_centre, band_half, dx) -> (xp, zp)

Extract a cross-shore profile by Y-band averaging and artefact removal.

Steps:
  1. Select points within ±band_half of y_centre.
  2. Bin-average onto a dx grid using the standard mean.
  3. Fill small NaN gaps by linear interpolation.
  4. Call fix_artifact_zone! to remove the multibeam bump at x ≈ 1400 m.
  5. Apply a light 7-bin running-median smooth to the full offshore portion
     (x ≤ ARTIFACT_X_HI) to suppress residual bin-to-bin noise without
     blurring the real sandbars in the nearshore.
"""
function extract_transect(X::Vector{Float64}, Y::Vector{Float64},
                          Z::Vector{Float64}, X_min::Float64,
                          y_centre::Float64, band_half::Float64,
                          dx::Float64)
    sel = findall(yi -> abs(yi - y_centre) <= band_half, Y)
    isempty(sel) && error("No points found near Y = $y_centre")
    x_raw = X[sel] .- X_min
    z_raw = Z[sel]

    x_max = maximum(x_raw)
    bins  = 0.0:dx:x_max
    nb    = length(bins)
    xp    = collect(bins)
    zp    = fill(NaN, nb)
    z_sum = zeros(Float64, nb)
    cnt   = zeros(Int,     nb)
    for k in eachindex(x_raw)
        bi = floor(Int, x_raw[k] / dx) + 1
        if 1 <= bi <= nb
            z_sum[bi] += z_raw[k]
            cnt[bi]   += 1
        end
    end
    for bi in 1:nb
        cnt[bi] > 0 && (zp[bi] = z_sum[bi] / cnt[bi])
    end

    # Fill small gaps by linear interpolation
    valid_mask = .!isnan.(zp)
    if sum(valid_mask) >= 2
        xv = xp[valid_mask]; zv = zp[valid_mask]
        for bi in 1:nb
            isnan(zp[bi]) || continue
            il = findlast(xv .<= xp[bi])
            ir = findfirst(xv .>= xp[bi])
            if !isnothing(il) && !isnothing(ir) && il < ir
                t = (xp[bi] - xv[il]) / (xv[ir] - xv[il])
                zp[bi] = zv[il] * (1 - t) + zv[ir] * t
            end
        end
    end

    # Remove the known offshore artefact near x ≈ 1400 m
    fix_artifact_zone!(xp, zp)

    # Light 7-bin running-median smooth on the offshore zone (≤ ARTIFACT_X_HI)
    # to clean up residual bin-to-bin noise; nearshore left untouched.
    hw = 3
    j_smooth_end = min(searchsortedfirst(xp, ARTIFACT_X_HI), nb)
    zp_tmp = copy(zp)
    for bi in (hw + 1):(j_smooth_end - hw)
        zp_tmp[bi] = median(zp[bi-hw:bi+hw])
    end
    zp .= zp_tmp

    first_valid = findfirst(!isnan, zp)
    last_valid  = findlast(!isnan, zp)
    (isnothing(first_valid) || isnothing(last_valid)) &&
        error("All NaN in transect at Y = $y_centre")
    return xp[first_valid:last_valid], zp[first_valid:last_valid]
end

# ─── append synthetic beach face + dune above SWL ────────────────────────────
function add_beach_topography(xp::Vector{Float64}, zp::Vector{Float64}, dx::Float64)
    jswl_est = findlast(z -> z < 0.0, zp)
    isnothing(jswl_est) && return xp, zp

    z_start = zp[jswl_est]
    x_start = xp[jswl_est]

    append_x = Float64[]
    append_z = Float64[]
    z_cur = z_start
    x_cur = x_start + dx
    while z_cur < DUNE_ELEV
        slope = z_cur < BERM_ELEV ? BEACH_SLOPE : DUNE_SLOPE
        z_next = min(z_cur + slope * dx, DUNE_ELEV)
        push!(append_x, x_cur)
        push!(append_z, z_next)
        z_cur  = z_next
        x_cur += dx
    end
    for _ in 1:15
        push!(append_x, x_cur)
        push!(append_z, DUNE_ELEV)
        x_cur += dx
    end
    return vcat(xp, append_x), vcat(zp, append_z)
end

# ─── surf-zone node helper ───────────────────────────────────────────────────
function surf_zone_node(m::CshoreBMI, z_target::Float64=-1.5)::Int
    nn = m.state.jmax[1]
    zb_col = [m.state.zb[j, 1] for j in 1:nn]
    return argmin(abs.(zb_col .- z_target))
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

# ─── config factory ──────────────────────────────────────────────────────────
function make_config(xp::Vector{Float64}, zp::Vector{Float64})
    build_config(
        bathymetry_x = xp,
        bathymetry_z = zp,
        dx           = DX,
        timebc       = T_BC,
        hrmsbc       = fill(HRMS0,              N_BC),
        tpbc         = fill(TP,                 N_BC),
        swlbc        = fill(SWL,                N_BC),
        wangbc       = fill(deg2rad(THETA_DEG), N_BC),
        options      = OptionFlags(
            iprofl = 1,
            iangle = 1,
            iroll  = 1,
            ismooth= 1,
        ),
        gamma = 0.55,
    )
end

# ─── main simulation ─────────────────────────────────────────────────────────
function run_mbes_q2d()
    # ── Load multibeam ────────────────────────────────────────────────────────
    X, Y, Z = load_mbes(MBES_FILE)
    X_min = minimum(X)
    Y_min, Y_max = minimum(Y), maximum(Y)

    y_vals = collect(range(Y_min + BAND_W + 5, Y_max - BAND_W - 5; length=N_TR))
    y_pos  = y_vals .- y_vals[1]
    dy_mean = mean(diff(y_pos))
    println("\nTransect positions (relative y):")
    for i in 1:N_TR
        @printf("  TR %2d  Y_abs=%.1f m  y_rel=%.1f m\n", i, y_vals[i], y_pos[i])
    end

    # ── Extract and build transects (two sets: Q2D and 1D) ────────────────────
    println("\nExtracting transects …")
    transects_q2d = CshoreBMI[]
    transects_1d  = CshoreBMI[]
    profiles = Tuple{Vector{Float64},Vector{Float64}}[]

    for i in 1:N_TR
        print("\r  Transect $i / $N_TR …")
        xp, zp = extract_transect(X, Y, Z, X_min, y_vals[i], BAND_W, DX)
        xp, zp = add_beach_topography(xp, zp, DX)
        xp = xp .- xp[1]
        for j in eachindex(zp)
            isnan(zp[j]) && (zp[j] = j > 1 ? zp[j-1] : -10.0)
        end
        push!(profiles, (copy(xp), copy(zp)))
        # Build IDENTICAL initial configs — two separate CshoreBMI instances
        push!(transects_q2d, CshoreBMI(make_config(xp, zp)))
        push!(transects_1d,  CshoreBMI(make_config(xp, zp)))
    end
    println("\nAll transects built.")

    # ── Initial bathymetric map ───────────────────────────────────────────────
    println("Saving initial bathymetric map …")
    fig_bathy = Figure(size=(900, 420), fontsize=13)
    ax_b = Axis(fig_bathy[1, 1];
        xlabel = "Cross-shore distance (m)  [0 = offshore]",
        ylabel = "Alongshore transect",
        title  = "Oysterville MBES — initial cross-shore profiles",
    )
    for i in 1:N_TR
        xp, zp = profiles[i]
        lines!(ax_b, xp, zp .+ (i - 1) * 3.0;
               color = zp, colormap = :deep,
               colorrange = (-12, 5), linewidth = 1.5)
        text!(ax_b, xp[end] + 10, (i-1)*3.0;
              text="TR $i", fontsize=9, align=(:left,:center))
    end
    Colorbar(fig_bathy[1,2]; colormap=:deep, limits=(-12,5),
             label="Elevation (m NAVD88)", width=15)
    bathy_path = joinpath(@__DIR__, "q2d_mbes_bathy.png")
    save(bathy_path, fig_bathy; px_per_unit=2)
    println("  → $bathy_path")

    # ── Q2D coupled grid ──────────────────────────────────────────────────────
    grid = TransectGrid(
        transects_q2d, y_pos;
        angle_mode   = WaveAngleShoreline,
        wave_angle_0 = deg2rad(THETA_DEG),
        lsbc         = LongshoreBoundary(),
    )

    xsl0 = [shoreline_x(m) for m in transects_q2d]
    println("\nInitial shorelines:")
    for i in 1:N_TR
        @printf("  TR %2d: x_sl0 = %.1f m\n", i, xsl0[i])
    end

    # ── Snapshot storage ──────────────────────────────────────────────────────
    n_steps  = N_BC - 1
    snaps_at = vcat(0, collect(SNAP_EVERY:SNAP_EVERY:n_steps), n_steps) |> unique |> sort
    n_snap   = length(snaps_at)
    snap_idx = Dict(s => i for (i, s) in enumerate(snaps_at))

    xsl_q2d_hist = Matrix{Float64}(undef, N_TR, n_snap)
    xsl_1d_hist  = Matrix{Float64}(undef, N_TR, n_snap)
    qby_hist     = Matrix{Float64}(undef, N_TR, n_snap)
    t_hist       = Vector{Float64}(undef, n_snap)

    j_surf = [surf_zone_node(m, -1.5) for m in transects_q2d]
    println("Surf-zone nodes:")
    for i in 1:N_TR
        j = j_surf[i]
        @printf("  TR %2d: j=%d  x=%.1f m  z=%.2f m\n",
                i, j, transects_q2d[i].state.xb[j], transects_q2d[i].state.zb[j,1])
    end

    function record!(itime)
        si = snap_idx[itime]
        for i in 1:N_TR
            xsl_q2d_hist[i, si] = shoreline_x(transects_q2d[i])
            xsl_1d_hist[i, si]  = shoreline_x(transects_1d[i])
            m  = transects_q2d[i]
            bmi_compute_qby_total!(m)
            j = min(j_surf[i], m.state.jmax[1])
            qby_hist[i, si] = m.state.qby_total[j]
        end
        t_hist[si] = itime == 0 ? 0.0 : T_BC[itime + 1]
    end

    record!(0)

    println("\nRunning $n_steps BC windows (Q2D + 1D in parallel) …")
    t0 = time()
    for itime in 1:n_steps
        step_transect_grid!(grid, itime)          # Q2D: coupled
        for m in transects_1d; BMI.update(m); end   # 1D: uncoupled
        itime ∈ snaps_at && record!(itime)
        if itime % (SNAP_EVERY * 4) == 0
            pct = round(100itime / n_steps; digits=1)
            t_d = round(T_BC[itime+1] / 86400; digits=1)
            print("\r  $(pct)% — day $t_d")
        end
    end
    println("\nDone ($(round(time()-t0;digits=1)) s).  $n_snap snapshots.")

    # ── Final bed profiles ────────────────────────────────────────────────────
    # Retrieve final zb for each transect (both runs)
    zb_q2d_final = [copy(transects_q2d[i].state.zb[1:transects_q2d[i].state.jmax[1], 1])
                    for i in 1:N_TR]
    zb_1d_final  = [copy(transects_1d[i].state.zb[1:transects_1d[i].state.jmax[1], 1])
                    for i in 1:N_TR]

    return y_pos, xsl0, xsl_q2d_hist, xsl_1d_hist, qby_hist, t_hist,
           profiles, zb_q2d_final, zb_1d_final
end

# ─── run ─────────────────────────────────────────────────────────────────────
y_pos, xsl0, xsl_q2d_hist, xsl_1d_hist, qby_hist, t_hist,
    profiles, zb_q2d_final, zb_1d_final = run_mbes_q2d()

# Sign convention:  CSHORE x=0 offshore, x increases landward.
# Raw Δx_sl > 0  → landward (erosion).  Negate so +ve = seaward (accretion).
dxsl_q2d_raw = xsl_q2d_hist .- xsl0   # raw: +ve landward
dxsl_1d_raw  = xsl_1d_hist  .- xsl0
dxsl_q2d     = -dxsl_q2d_raw           # +ve = accretion
dxsl_1d      = -dxsl_1d_raw
dxsl_couple  = dxsl_q2d .- dxsl_1d    # coupling effect (Q2D gains – 1D)

t_day  = t_hist ./ 86400.0
y_km   = y_pos ./ 1e3
n_snap = length(t_hist)

println("\nFinal Δx_sl  [+ve = seaward / accretion]:")
for i in 1:N_TR
    @printf("  TR %2d:  Q2D = %+.2f m   1D = %+.2f m   Δcoupling = %+.2f m\n",
            i, dxsl_q2d[i,end], dxsl_1d[i,end], dxsl_couple[i,end])
end

# ─── Figure 1: initial Hovmöller (Q2D) ───────────────────────────────────────
println("Saving Q2D Hovmöller …")
fig_h  = Figure(size=(800, 420), fontsize=13)
ax_h   = Axis(fig_h[1, 1];
    xlabel = "Alongshore position y (km)",
    ylabel = "Time (days)",
    title  = "SEDEX2 Multibeam Q2D: Shoreline change Δx_sl (m)")
clim   = max(maximum(abs.(dxsl_q2d)), 0.1)
hm     = heatmap!(ax_h, y_km, t_day, dxsl_q2d';
    colormap=:RdBu, colorrange=(-clim, clim))
Colorbar(fig_h[1, 2], hm; label="Δx_sl (m)  [+ve = seaward]", width=15)
hov_path = joinpath(@__DIR__, "q2d_mbes_hovmoller.png")
save(hov_path, fig_h; px_per_unit=2)
println("  → $hov_path")

# ─── Figure 2: Coupling-effect Hovmöller (Q2D − 1D) ─────────────────────────
println("Saving coupling-effect Hovmöller …")
fig_ch = Figure(size=(1100, 700), fontsize=13)

# Top row: Q2D and 1D side-by-side Hovmöllers
ax_q2d = Axis(fig_ch[1, 1];
    xlabel = "Alongshore position y (km)",
    ylabel = "Time (days)",
    title  = "Q2D (coupled): Δx_sl")
ax_1d  = Axis(fig_ch[1, 2];
    xlabel = "Alongshore position y (km)",
    ylabel = "Time (days)",
    title  = "1D (uncoupled): Δx_sl")
ax_diff = Axis(fig_ch[2, 1:2];
    xlabel = "Alongshore position y (km)",
    ylabel = "Time (days)",
    title  = "Coupling effect  Δx_sl(Q2D) − Δx_sl(1D)  [+ve = extra accretion from alongshore exchange]")

# Common color limits for Q2D and 1D panels
clim2 = max(maximum(abs.(dxsl_q2d)), maximum(abs.(dxsl_1d)), 0.1)
hm_q2d  = heatmap!(ax_q2d, y_km, t_day, dxsl_q2d';  colormap=:RdBu, colorrange=(-clim2, clim2))
hm_1d   = heatmap!(ax_1d,  y_km, t_day, dxsl_1d';   colormap=:RdBu, colorrange=(-clim2, clim2))
Colorbar(fig_ch[1, 3], hm_q2d; label="Δx_sl (m)", width=12)

# Coupling effect — separate scale, centered on zero
clim3 = max(maximum(abs.(dxsl_couple)), 0.1)
hm_diff = heatmap!(ax_diff, y_km, t_day, dxsl_couple';
    colormap=:PiYG, colorrange=(-clim3, clim3))
Colorbar(fig_ch[2, 3], hm_diff; label="Δx_sl Q2D−1D (m)", width=12)

# Mark the PROFILE_TR transects on the diff panel
for i in PROFILE_TR
    vlines!(ax_diff, [y_km[i]]; color=:black, linestyle=:dash, linewidth=1.0)
    text!(ax_diff, y_km[i], t_day[end]*0.95;
          text="TR $i", fontsize=9, align=(:center,:top), color=:black)
end

ch_path = joinpath(@__DIR__, "q2d_mbes_coupling_hovmoller.png")
save(ch_path, fig_ch; px_per_unit=2)
println("  → $ch_path")

# ─── Figure 3: Cross-shore profile comparison (all transects) ────────────────
println("Saving cross-shore profile comparison …")
n_profile_tr = length(PROFILE_TR)
n_cols_p     = 2
n_rows_p     = ceil(Int, n_profile_tr / n_cols_p)
fig_p = Figure(size=(1400, n_rows_p * 260 + 60), fontsize=12)

Label(fig_p[0, 1:n_cols_p],
    "Cross-shore profile evolution: Q2D (coupled) vs 1D (uncoupled)  — $(DAYS)-day run" *
    "  |  θ = $(THETA_DEG)°  Hrms = $(HRMS0) m";
    fontsize=14, font=:bold, halign=:center)

# Global elevation range across all profiles (full depth to dune top)
z_all = vcat([vcat(profiles[i][2], zb_q2d_final[i], zb_1d_final[i])
              for i in PROFILE_TR]...)
z_lo = max(floor(minimum(z_all) - 0.5), -14.0)
z_hi = min(ceil(maximum(z_all)  + 0.5),  5.5)

for (panel_i, tr_i) in enumerate(PROFILE_TR)
    row = (panel_i - 1) ÷ n_cols_p + 1
    col = (panel_i - 1) % n_cols_p + 1

    xp_init, zp_init = profiles[tr_i]
    jmax_common = min(length(xp_init), length(zb_q2d_final[tr_i]),
                      length(zb_1d_final[tr_i]))
    xp = xp_init[1:jmax_common]
    zi = zp_init[1:jmax_common]
    zq = zb_q2d_final[tr_i][1:jmax_common]
    zl = zb_1d_final[tr_i][1:jmax_common]
    # Full profile — no zoom crop

    ax = Axis(fig_p[row, col];
        xlabel = "Cross-shore distance (m)  [0 = offshore]",
        ylabel = "Elevation (m NAVD88)",
        title  = "Transect $tr_i  (y = $(round(y_pos[tr_i];digits=0)) m)",
        limits = (xp[1], xp[end], z_lo, z_hi),
    )

    # Ocean fill below initial profile
    band!(ax, xp, fill(z_lo, length(xp)), min.(zi, 0.0);
          color=(:lightblue, 0.25))
    # SWL reference
    hlines!(ax, [0.0]; color=(:steelblue, 0.45), linestyle=:dash, linewidth=1)

    # Initial profile
    lines!(ax, xp, zi; color=(:gray35, 0.80), linewidth=1.8, label="Initial")
    # 1D final
    lines!(ax, xp, zl; color=:steelblue, linewidth=2.0, linestyle=:dash,
           label="1D (uncoupled)")
    # Q2D final
    lines!(ax, xp, zq; color=:crimson, linewidth=2.5, label="Q2D (coupled)")

    # Gold shading between Q2D and 1D (bed-level coupling signal)
    band!(ax, xp, zl, zq; color=(:gold, 0.40))

    # Annotate coupling effect at shoreline
    Δxsl = dxsl_q2d[tr_i, end] - dxsl_1d[tr_i, end]
    sign_str = Δxsl >= 0 ? "+" : ""
    text!(ax, xp[end] * 0.97, z_hi - 0.3;
          text="ΔΔx_sl = $(sign_str)$(round(Δxsl;digits=1)) m",
          fontsize=10, align=(:right,:top), color=:darkorange, font=:bold)

    panel_i == 1 && axislegend(ax; position=:lb, framevisible=true,
                                framecolor=:gray80, patchsize=(18,4), rowgap=2,
                                fontsize=10)
end

cp_path = joinpath(@__DIR__, "q2d_mbes_coupling_profiles.png")
save(cp_path, fig_p; px_per_unit=2)
println("  → $cp_path")

# ─── Figure 4: Per-transect shoreline time series (Q2D vs 1D) ────────────────
println("Saving shoreline time series …")

# Use a subplot grid: 2 columns × 5 rows for all 10 transects
fig_ts = Figure(size=(1100, 1300), fontsize=12)
Label(fig_ts[0, 1:2],
    "Shoreline position change Δx_sl(t): Q2D vs 1D per transect  [+ve = seaward / accretion]";
    fontsize=13, font=:bold, halign=:center)

# Color each transect by its alongshore position
tr_colors = resample_cmap(:viridis, N_TR)

for i in 1:N_TR
    row = (i - 1) ÷ 2 + 1
    col = (i - 1) % 2 + 1
    ax_ts = Axis(fig_ts[row, col];
        xlabel = "Time (days)",
        ylabel = "Δx_sl (m)",
        title  = "TR $i  (y=$(round(y_pos[i]/1e3;digits=2)) km)",
    )
    hlines!(ax_ts, [0.0]; color=(:gray60, 0.5), linewidth=1)
    lines!(ax_ts, t_day, dxsl_1d[i, :];
           color=:steelblue, linewidth=1.8, linestyle=:dash, label="1D")
    lines!(ax_ts, t_day, dxsl_q2d[i, :];
           color=:crimson,   linewidth=2.2,                   label="Q2D")
    # Shade coupling effect
    band!(ax_ts, t_day, dxsl_1d[i, :], dxsl_q2d[i, :];
          color=(:gold, 0.35))
    i == 2 && axislegend(ax_ts; position=:lb, framevisible=true,
                          framecolor=:gray80, patchsize=(18,4))
end

ts_path = joinpath(@__DIR__, "q2d_mbes_timeseries.png")
save(ts_path, fig_ts; px_per_unit=2)
println("  → $ts_path")

# ─── Figure 5: 2D pcolor — spatial Δzb (Q2D − 1D) at end of simulation ───────
println("Saving 2D bed-elevation difference map …")

# Build a common cross-shore grid covering the overlap of all profiles.
# All profiles share x=0 and dx=2 m; they differ only in total length.
x_common_end = minimum(profiles[i][1][end] for i in 1:N_TR)
x_grid = collect(0.0:DX:x_common_end)   # common x axis (m)
nx     = length(x_grid)

# Helper: linear interpolation of a profile onto x_grid
function interp_to_grid(xp, zv, xg)
    out = similar(xg)
    for (k, xq) in enumerate(xg)
        il = searchsortedlast(xp, xq)
        ir = il + 1
        if il < 1
            out[k] = zv[1]
        elseif ir > length(xp)
            out[k] = zv[end]
        else
            t = (xq - xp[il]) / (xp[ir] - xp[il])
            out[k] = zv[il] * (1 - t) + zv[ir] * t
        end
    end
    return out
end

# Build Δzb matrix: rows = transects (y), cols = cross-shore nodes (x)
dzb_mat = Matrix{Float64}(undef, N_TR, nx)
for i in 1:N_TR
    xp_i = profiles[i][1]
    jmax_q = length(zb_q2d_final[i])
    jmax_l = length(zb_1d_final[i])
    # Use profile x for both (same x array, DX grid)
    x_i   = xp_i[1:min(length(xp_i), jmax_q, jmax_l)]
    zq_i  = zb_q2d_final[i][1:length(x_i)]
    zl_i  = zb_1d_final[i][1:length(x_i)]
    dz_i  = zq_i .- zl_i   # Q2D minus 1D bed elevation
    dzb_mat[i, :] = interp_to_grid(x_i, dz_i, x_grid)
end

# Also build initial mean bed elevation for context (used as background)
zb_init_mat = Matrix{Float64}(undef, N_TR, nx)
for i in 1:N_TR
    xp_i, zp_i = profiles[i]
    zb_init_mat[i, :] = interp_to_grid(xp_i, zp_i, x_grid)
end

# Colour limits: symmetric, ignore tiny numerical noise
clim_dz = max(maximum(abs.(dzb_mat)), 0.05)

fig_dz = Figure(size=(1300, 560), fontsize=13)

# ── Top panel: Δzb pcolor ──────────────────────────────────────────────────
ax_dz = Axis(fig_dz[1, 1];
    xlabel = "Cross-shore distance x (m)  [0 = offshore]",
    ylabel = "Alongshore position y (m)",
    title  = "Bed-elevation difference  Δzb = Q2D − 1D  at t = $(DAYS) days" *
             "  [+ve = coupling adds sediment]",
    yreversed = false,
)

hm_dz = heatmap!(ax_dz, x_grid, y_pos, dzb_mat';
    colormap  = :RdBu,
    colorrange = (-clim_dz, clim_dz))
Colorbar(fig_dz[1, 2], hm_dz; label="Δzb (m)", width=14)

# Overlay transect positions as thin lines
for yi in y_pos
    hlines!(ax_dz, [yi]; color=(:white, 0.25), linewidth=0.5)
end

# Mark the approximate shoreline position for each transect
for i in 1:N_TR
    scatter!(ax_dz, [xsl0[i]], [y_pos[i]];
             color=:black, marker=:vline, markersize=12)
end
# Legend entry for shoreline markers
scatter!(ax_dz, [NaN], [NaN]; color=:black, marker=:vline,
         markersize=12, label="Initial shoreline")
axislegend(ax_dz; position=:lt, framevisible=true, framecolor=:gray80,
           fontsize=10)

# ── Bottom panel: mean initial bed elevation for spatial reference ──────────
ax_bk = Axis(fig_dz[2, 1];
    xlabel = "Cross-shore distance x (m)  [0 = offshore]",
    ylabel = "Alongshore position y (m)",
    title  = "Initial bed elevation (mean across transects)  — context",
    yreversed = false,
)
zb_mean_init = vec(mean(zb_init_mat; dims=1))
hm_bk = heatmap!(ax_bk, x_grid, y_pos, zb_init_mat';
    colormap  = :deep,
    colorrange = (minimum(zb_mean_init), 0.0))
Colorbar(fig_dz[2, 2], hm_bk; label="Elevation (m NAVD88)", width=14)
for yi in y_pos
    hlines!(ax_bk, [yi]; color=(:white, 0.20), linewidth=0.5)
end
for i in 1:N_TR
    scatter!(ax_bk, [xsl0[i]], [y_pos[i]];
             color=:white, marker=:vline, markersize=12)
end

dzb_path = joinpath(@__DIR__, "q2d_mbes_dzb_spatial.png")
save(dzb_path, fig_dz; px_per_unit=2)
println("  → $dzb_path")

# ─── Animation (Q2D shoreline + 1D shoreline overlay) ────────────────────────
println("Building animation …")
fig = Figure(size=(1100, 520), fontsize=13)

ax1 = Axis(fig[1, 1];
    xlabel = "Alongshore position y (km)",
    ylabel = "Shoreline position x_sl (m)",
    title  = "Plan-form shoreline — SEDEX2 Oysterville  (Q2D vs 1D)")

ax2 = Axis(fig[1, 2];
    xlabel = "Alongshore position y (km)",
    ylabel = "Coupling Δx_sl Q2D−1D (m)",
    title  = "Coupling effect per transect")

# Static reference
lines!(ax1, y_km, xsl0; color=(:gray40, 0.65), linestyle=:dash,
       linewidth=1.5, label="t = 0")
hlines!(ax2, [0.0]; color=(:gray60, 0.5), linewidth=1)

# Observables
xsl_q2d_obs  = Observable(xsl_q2d_hist[:, 1])
xsl_1d_obs   = Observable(xsl_1d_hist[:, 1])
couple_obs   = Observable(dxsl_couple[:, 1])
txt          = Label(fig[2, :], "t = 0.0 days"; halign=:center, fontsize=15, font=:bold)

# 1D shoreline: thin gray
lines!(ax1, y_km, xsl_1d_obs; color=(:gray40, 0.6), linewidth=1.5,
       linestyle=:dash, label="1D (uncoupled)")
# Q2D shoreline: thick blue
lines!(ax1, y_km, xsl_q2d_obs; color=:royalblue, linewidth=2.5, label="Q2D (coupled)")
band!(ax1, y_km, xsl_1d_obs, xsl_q2d_obs; color=(:royalblue, 0.18))
axislegend(ax1; position=:lt, framevisible=true, framecolor=:gray80)

# Right panel: coupling effect bar-like line
lines!(ax2, y_km, couple_obs; color=:darkorange, linewidth=2.5)
band!(ax2, y_km, Observable(zeros(N_TR)), couple_obs;
      color=(:darkorange, 0.22))

clim_c = max(maximum(abs.(dxsl_couple)), 0.5)
Qmax = max(maximum(abs.(qby_hist)), 1e-9)
xlims!(ax1, y_km[1], y_km[end])
xlims!(ax2, y_km[1], y_km[end])
ylims!(ax1, minimum(xsl0) - 20, maximum(xsl0) + 30)
ylims!(ax2, -clim_c * 1.4, clim_c * 1.4)

gif_path = joinpath(@__DIR__, "q2d_mbes_animation.gif")
record(fig, gif_path, 1:n_snap; framerate=8) do si
    xsl_q2d_obs[] = xsl_q2d_hist[:, si]
    xsl_1d_obs[]  = xsl_1d_hist[:, si]
    couple_obs[]  = dxsl_couple[:, si]
    txt.text[]    = @sprintf(
        "t = %.1f days  |  Oysterville MBES Q2D  (θ = %.0f°)  |  gold = extra accretion from coupling",
        t_day[si], THETA_DEG)
end
println("  → $gif_path")
println("\nAll outputs saved.")
