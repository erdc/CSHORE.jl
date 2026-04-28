#!/usr/bin/env julia
#==============================================================================
q2d_sedex2_multibeam.jl
Quasi-2D bathymetric evolution from SEDEX2 Oysterville multibeam survey.

Uses the August 2016 multibeam bathymetry (Oysterville, WA) to initialize
10 cross-shore transects in the Q2D framework.  Each transect is extracted
as a Y-band-averaged cross-shore slice from the multibeam point cloud, then
supplemented with a synthetic beach face and dune above the SWL (the
multibeam covers only the subaqueous portion: z ≈ -12 to -1.3 m).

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
  q2d_mbes_animation.gif      — plan-form (shoreline + Qby) animation
  q2d_mbes_hovmoller.png      — Hovmöller Δx_sl(y, t)
  q2d_mbes_bathy.png          — initial 2D bathymetric map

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

# ─── extract cross-shore transect from multibeam ─────────────────────────────
"""
    extract_transect(X, Y, Z, X_min, y_centre, band_half, dx) -> (xp, zp)

Extract a cross-shore profile at `y_centre` by averaging all points within
`[y_centre - band_half, y_centre + band_half]`, then binning into `dx` m bins.
CSHORE x-coordinate = X - X_min  (0 = offshore boundary).
"""
function extract_transect(X::Vector{Float64}, Y::Vector{Float64},
                          Z::Vector{Float64}, X_min::Float64,
                          y_centre::Float64, band_half::Float64,
                          dx::Float64)
    # Select points in the alongshore band
    sel = findall(yi -> abs(yi - y_centre) <= band_half, Y)
    isempty(sel) && error("No points found near Y = $y_centre")
    x_raw = X[sel] .- X_min    # convert to CSHORE cross-shore coordinate
    z_raw = Z[sel]

    # Bin-average onto dx grid
    x_max = maximum(x_raw)
    bins  = 0.0:dx:x_max
    nb    = length(bins)
    xp = collect(bins)
    zp = fill(NaN, nb)
    counts = zeros(Int, nb)
    z_sum  = zeros(Float64, nb)
    for k in eachindex(sel)
        bi = floor(Int, x_raw[k] / dx) + 1
        if 1 <= bi <= nb
            z_sum[bi]  += z_raw[k]
            counts[bi] += 1
        end
    end
    for bi in 1:nb
        counts[bi] > 0 && (zp[bi] = z_sum[bi] / counts[bi])
    end

    # Fill small gaps by linear interpolation
    valid = .!isnan.(zp)
    if sum(valid) >= 2
        xv = xp[valid]; zv = zp[valid]
        for bi in 1:nb
            isnan(zp[bi]) || continue
            # simple nearest-pair linear interp
            il = findlast(xv .<= xp[bi])
            ir = findfirst(xv .>= xp[bi])
            if !isnothing(il) && !isnothing(ir) && il < ir
                t = (xp[bi] - xv[il]) / (xv[ir] - xv[il])
                zp[bi] = zv[il] * (1 - t) + zv[ir] * t
            end
        end
    end

    # Trim to valid range (remove NaN tails)
    first_valid = findfirst(!isnan, zp)
    last_valid  = findlast(!isnan, zp)
    (isnothing(first_valid) || isnothing(last_valid)) &&
        error("All NaN in transect at Y = $y_centre")
    xp = xp[first_valid:last_valid]
    zp = zp[first_valid:last_valid]

    return xp, zp
end

# ─── append synthetic beach face + dune above SWL ────────────────────────────
"""
    add_beach_topography!(xp, zp, dx) -> (xp, zp)

Extend a profile that ends just below SWL with a parametric beach face
(slope `BEACH_SLOPE`), berm, and dune above SWL.
"""
function add_beach_topography(xp::Vector{Float64}, zp::Vector{Float64},
                               dx::Float64)
    # Find where the profile approaches SWL (last z < 0 node)
    jswl_est = findlast(z -> z < 0.0, zp)
    isnothing(jswl_est) && return xp, zp   # already above SWL?

    z_start = zp[jswl_est]       # elevation at last subaqueous node
    x_start = xp[jswl_est]

    # Linear beach face: z goes from z_start to 0 at slope BEACH_SLOPE
    # then from 0 to BERM_ELEV, then to DUNE_ELEV, then flat
    append_x = Float64[]
    append_z = Float64[]

    z_cur = z_start
    x_cur = x_start + dx
    while z_cur < DUNE_ELEV
        slope = z_cur < 0.0 ? BEACH_SLOPE :       # sub-tidal beach face
                z_cur < BERM_ELEV ? BEACH_SLOPE :  # berm
                DUNE_SLOPE                          # dune
        z_next = min(z_cur + slope * dx, DUNE_ELEV)
        push!(append_x, x_cur)
        push!(append_z, z_next)
        z_cur  = z_next
        x_cur += dx
    end
    # 30 m flat backshore above dune
    for _ in 1:15
        push!(append_x, x_cur)
        push!(append_z, DUNE_ELEV)
        x_cur += dx
    end

    return vcat(xp, append_x), vcat(zp, append_z)
end

# ─── surf-zone node helper ───────────────────────────────────────────────────
"""
    surf_zone_node(m, z_target=-1.5) -> Int

Return the cross-shore node index nearest to `z_target` m elevation.
Used to pick a representative inner-surf node for Qby measurements, since
mid-profile depth (~-6 m) has essentially zero sediment flux.
"""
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

# ─── main ────────────────────────────────────────────────────────────────────
function run_mbes_q2d()
    # ── Load multibeam ────────────────────────────────────────────────────────
    X, Y, Z = load_mbes(MBES_FILE)
    X_min, X_max = minimum(X), maximum(X)
    Y_min, Y_max = minimum(Y), maximum(Y)

    # ── Choose transect Y positions ───────────────────────────────────────────
    y_vals = collect(range(Y_min + BAND_W + 5, Y_max - BAND_W - 5; length=N_TR))
    y_pos  = y_vals .- y_vals[1]   # relative alongshore coordinate (m)
    dy_mean = mean(diff(y_pos))
    println("\nTransect positions (relative y):")
    for i in 1:N_TR
        @printf("  TR %2d  Y_abs=%.1f m  y_rel=%.1f m\n", i, y_vals[i], y_pos[i])
    end

    # ── Extract and build transects ───────────────────────────────────────────
    println("\nExtracting transects …")
    transects = CshoreBMI[]
    profiles  = Tuple{Vector{Float64},Vector{Float64}}[]  # (xp, zp) for plotting

    for i in 1:N_TR
        print("\r  Transect $i / $N_TR …")
        xp, zp = extract_transect(X, Y, Z, X_min, y_vals[i], BAND_W, DX)

        # Ensure we start at the deepest point (offshore boundary, z most negative)
        # If the offshore z isn't deep enough for CSHORE (needs x=0 as offshore BC)
        # we just use what we have.
        xp, zp = add_beach_topography(xp, zp, DX)

        # Trim the profile: CSHORE x must start at 0, so shift if needed
        xp = xp .- xp[1]   # re-anchor at 0

        # Clamp any residual NaNs
        for j in eachindex(zp)
            isnan(zp[j]) && (zp[j] = j > 1 ? zp[j-1] : -10.0)
        end

        push!(profiles, (copy(xp), copy(zp)))

        cfg = build_config(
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
        push!(transects, CshoreBMI(cfg))
    end
    println("\nAll transects built.")

    # ── Initial bathymetric map plot ──────────────────────────────────────────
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

    # ── Set up Q2D grid ───────────────────────────────────────────────────────
    grid = TransectGrid(
        transects, y_pos;
        angle_mode   = WaveAngleShoreline,
        wave_angle_0 = deg2rad(THETA_DEG),
        lsbc         = LongshoreBoundary(),   # open lateral BCs
    )

    xsl0 = [shoreline_x(m) for m in transects]
    println("\nInitial shorelines:")
    for i in 1:N_TR
        @printf("  TR %2d: x_sl0 = %.1f m\n", i, xsl0[i])
    end

    # ── Snapshot storage ──────────────────────────────────────────────────────
    n_steps  = N_BC - 1
    snaps_at = vcat(0, collect(SNAP_EVERY:SNAP_EVERY:n_steps), n_steps) |> unique |> sort
    n_snap   = length(snaps_at)

    xsl_hist = Matrix{Float64}(undef, N_TR, n_snap)
    qby_hist = Matrix{Float64}(undef, N_TR, n_snap)
    t_hist   = Vector{Float64}(undef, n_snap)

    snap_idx = Dict(s => i for (i, s) in enumerate(snaps_at))
    # Find surf-zone nodes (near z=-1.5 m = inner surf zone) once at initialization
    j_surf = [surf_zone_node(m, -1.5) for m in transects]
    println("Surf-zone node depths:")
    for i in 1:N_TR
        j = j_surf[i]
        @printf("  TR %2d: j=%d  x=%.1f m  z=%.2f m\n",
                i, j, transects[i].state.xb[j], transects[i].state.zb[j,1])
    end

    function record!(itime)
        si = snap_idx[itime]
        for i in 1:N_TR
            xsl_hist[i, si] = shoreline_x(transects[i])
            m  = transects[i]
            bmi_compute_qby_total!(m)
            # Use surf-zone node for representative Qby (not mid-profile deep water)
            j = min(j_surf[i], m.state.jmax[1])
            qby_hist[i, si] = m.state.qby_total[j]
        end
        t_hist[si] = itime == 0 ? 0.0 : T_BC[itime + 1]
    end

    record!(0)

    println("\nRunning $n_steps BC windows …")
    t0 = time()
    for itime in 1:n_steps
        step_transect_grid!(grid, itime)
        itime ∈ snaps_at && record!(itime)
        if itime % (SNAP_EVERY * 4) == 0
            pct = round(100itime / n_steps; digits=1)
            t_d = round(T_BC[itime+1] / 86400; digits=1)
            print("\r  $(pct)% — day $t_d")
        end
    end
    println("\nDone ($(round(time()-t0;digits=1)) s).  $n_snap snapshots.")

    return y_pos, xsl0, xsl_hist, qby_hist, t_hist, profiles
end

# ─── run ─────────────────────────────────────────────────────────────────────
y_pos, xsl0, xsl_hist, qby_hist, t_hist, profiles = run_mbes_q2d()

dxsl_raw = xsl_hist .- xsl0   # CSHORE coords: +ve = landward (erosion)
dxsl     = -dxsl_raw           # flipped: +ve = seaward (accretion)
t_day  = t_hist ./ 86400.0
y_km   = y_pos ./ 1e3
n_snap = length(t_hist)

println("\nFinal Δx_sl:")
println("  min = $(round(minimum(dxsl[:,end]);digits=2)) m")
println("  max = $(round(maximum(dxsl[:,end]);digits=2)) m")

# ─── Hovmöller ────────────────────────────────────────────────────────────────
println("Saving Hovmöller …")
fig_h  = Figure(size=(800, 420), fontsize=13)
ax_h   = Axis(fig_h[1, 1];
    xlabel = "Alongshore position y (km)",
    ylabel = "Time (days)",
    title  = "SEDEX2 Multibeam Q2D: Shoreline change Δx_sl (m)")
clim   = max(maximum(abs.(dxsl)), 0.1)
hm     = heatmap!(ax_h, y_km, t_day, dxsl';
    colormap=:RdBu, colorrange=(-clim, clim))
Colorbar(fig_h[1, 2], hm; label="Δx_sl (m)", width=15)
hov_path = joinpath(@__DIR__, "q2d_mbes_hovmoller.png")
save(hov_path, fig_h; px_per_unit=2)
println("  → $hov_path")

# ─── Animation ───────────────────────────────────────────────────────────────
println("Building animation …")
fig = Figure(size=(1050, 460), fontsize=13)

ax1 = Axis(fig[1, 1];
    xlabel = "Alongshore position y (km)",
    ylabel = "Shoreline position x_sl (m)",
    title  = "Plan-form shoreline — SEDEX2 Oysterville")

ax2 = Axis(fig[1, 2];
    xlabel = "Alongshore position y (km)",
    ylabel = "Longshore flux Qby (m²/s)",
    title  = "Mid-transect longshore transport")

lines!(ax1, y_km, xsl0; color=(:gray40, 0.7), linestyle=:dash,
       linewidth=1.5, label="t = 0 (initial)")
hlines!(ax2, [0.0]; color=(:gray60, 0.5), linewidth=1)

xsl_obs = Observable(xsl_hist[:, 1])
qby_obs = Observable(qby_hist[:, 1])
txt     = Label(fig[2, :], "t = 0.0 days"; halign=:center, fontsize=15, font=:bold)

lines!(ax1, y_km, xsl_obs; color=:royalblue, linewidth=2.5, label="Current")
band!(ax1, y_km, Observable(xsl0), xsl_obs; color=(:royalblue, 0.20))
axislegend(ax1; position=:lt, framevisible=false)
lines!(ax2, y_km, qby_obs; color=:darkorange, linewidth=2.5)

Qmax = max(maximum(abs.(qby_hist)), 1e-9)
xlims!(ax1, y_km[1], y_km[end])
xlims!(ax2, y_km[1], y_km[end])
ylims!(ax1, minimum(xsl0) - 20, maximum(xsl0) + 30)
ylims!(ax2, -Qmax * 1.2, Qmax * 1.2)

gif_path = joinpath(@__DIR__, "q2d_mbes_animation.gif")
record(fig, gif_path, 1:n_snap; framerate=8) do si
    xsl_obs[] = xsl_hist[:, si]
    qby_obs[] = qby_hist[:, si]
    txt.text[] = @sprintf("t = %.1f days  |  Oysterville MBES Q2D  (θ = %.0f°)",
                          t_day[si], THETA_DEG)
end
println("  → $gif_path")
println("\nAll outputs saved.")
