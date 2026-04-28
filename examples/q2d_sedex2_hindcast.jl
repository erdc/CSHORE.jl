#!/usr/bin/env julia
#==============================================================================
q2d_sedex2_hindcast.jl
Comprehensive Q2D morphodynamic hindcast — SEDEX2 Oysterville, WA, 2016.

Experiment period: 3 Aug – 8 Sep 2016 (37 days, 888 hourly BC windows).
Forcing: AWAC mooring wave parameters + tidal water level (both hourly).
Profiles: Lines 17 and 29 merged bathytopo surveys (Aug 3 initial condition),
          linearly interpolated across 5 transects at 50 m spacing.
Sediment: 5 grain-size classes, 0.15 mm (offshore) → 0.25 mm (beach face).
Physics: oblique waves (iangle=1), groundwater infiltration (infilt=1, iperm=1),
         roller (iroll=1), profile change (iprofl=1), γ = gamma_sr.
Resolution: dx = 0.5 m (alongshore: dy = 50 m, 5 transects).

Coordinate conventions
  ─────────────────────
  State-plane (survey data): X = easting (increases westward/landward on this
      W-facing coast), Y = northing (increases northward = +y direction for Q2D).
  CSHORE: x = 0 at offshore boundary, x increases landward.
      CSHORE x  =  X_stateplane − X_stateplane(offshore endpoint)
  Wave angle (wangbc, radians): positive angle → longshore transport in +y.
      Shore-normal is due west (270° from north).
      CSHORE angle = 270° − AWAC_direction_deg  (both in degrees-from-north).

Validation (see figures produced)
  ─────────────────────────────────
  1. q2d_hcast_morph_sep2.png    — Sep 2 profile comparison (Lines 17 & 29)
  2. q2d_hcast_hs_timeseries.png — RBR Hs timeseries at inner surf zone
  3. q2d_hcast_runup.png         — Argus 2 % runup elevation timeseries
  4. q2d_hcast_hovmoller.png     — Hovmöller Δx_sl(y, t)
  5. q2d_hcast_animation.gif     — Shoreline plan-form animation

Run
───
  julia --project examples/q2d_sedex2_hindcast.jl
==============================================================================#

using CSHORE
using CairoMakie
using MAT
using CSV
using DataFrames
using Printf
using Statistics
using Dates
using Serialization
import BasicModelInterface as BMI

# ─── Paths ────────────────────────────────────────────────────────────────────
const SEDEX_DIR = "/Users/ncohn/Documents/CSHORE/SEDEX2"
const OUTDIR    = joinpath(@__DIR__, "q2d_hindcast_output")
mkpath(OUTDIR)

# ─── Geographic / coordinate constants ───────────────────────────────────────
# Survey-line offshore endpoints (state-plane easting, m)
const LINE17_X_SP_OFFSHORE = 224457.2   # X_sp at offshore end of Line 17
const LINE29_X_SP_OFFSHORE = 224433.2   # X_sp at offshore end of Line 29
const LINE17_Y_SP = 142750.0            # northing of Line 17 (m)
const LINE29_Y_SP = 142950.0            # northing of Line 29 (m)

# Shore-normal azimuth from ocean (degrees from north, heading toward land)
const SHORE_NORMAL_DEG = 90.0           # Shore-normal points EAST (coast faces W)
# → Wave angle formula: wangbc_deg = (AWAC_dir_deg − 270°) × (−1)
#                                   = 270° − AWAC_dir_deg
#   Positive wangbc → waves from slightly south of W → transport northward (+y)

# AWAC epoch (first record, MATLAB datenum)
const AWAC_EPOCH_MATLAB = 736545.0125578704   # 2016-08-03T00:18:05 UTC

# ─── Q2D / model parameters ───────────────────────────────────────────────────
const N_TR          = 5            # number of transects
const DY            = 50.0         # alongshore spacing (m)
const DX            = 0.5          # cross-shore grid spacing (m)
const SEAWARD_DEPTH = -9.0         # clip profiles at this depth (m NAVD88)
const SMOOTH_WIN_M  = 10.0         # Gaussian smoothing window for profiles (m)
const DT_BC_H       = 0.25         # BC window width (hours) — 15 min, matching RBR
const SNAP_EVERY    = 24           # snapshot every 24 windows = 6 h

# ─── Sediment parameters ─────────────────────────────────────────────────────
# 5 grain-size classes: 0.15 mm (offshore) → 0.25 mm (beach face)
const D50_CLASSES   = [0.150, 0.175, 0.200, 0.225, 0.250] .* 1e-3   # m
const N_CLASSES     = length(D50_CLASSES)
const D50_MEAN      = D50_CLASSES[3]   # representative d50 for scalar params
# Sediment transport parameters.
# First-guess: effb/efff from sedex2_hindcast.jl baseline.
# slp/blp increased from 0.015/0.004 to reduce excess onshore transport:
#   slp scales gravity/return-flow bedload (↑ slp → more offshore bedload)
#   blp scales gravity-driven suspended load (↑ blp → more offshore suspension)
const EFFB   = 0.004
const EFFF   = 0.035
const SLP    = 0.025   # was 0.015 — increased to counter excess onshore transport
const BLP    = 0.008   # was 0.004 — doubled for same reason
const TANPHI = 0.63
const GAMMA  = 0.50   # fallback γ (gamma_sr uses formula)

# ─── Sensor state-plane coordinates for validation ───────────────────────────
# RBR pressure sensor 41404 (site "np2"): outer surf zone near Line 29
# x_stateplane from sensor CSV metadata; y close to Line 29 (Δy ≈ 10 m)
const RBR41404_X_SP = 226665.0   # easting (m)
# All cross-shore Hs observations come from this sensor family.

# ─── Helpers — profile interpolation ─────────────────────────────────────────
"""
    interp1_safe(xs, ys, xq) → Float64

Linear 1-D interpolation; clamps to boundary values outside range.
"""
@inline function interp1_safe(xs::AbstractVector{Float64},
                               ys::AbstractVector{Float64},
                               xq::Float64)::Float64
    il = searchsortedlast(xs, xq)
    ir = il + 1
    il < 1  && return ys[1]
    ir > length(xs) && return ys[end]
    t = (xq - xs[il]) / (xs[ir] - xs[il])
    return ys[il] * (1 - t) + ys[ir] * t
end

function interp_profile(xp_src::Vector{Float64}, zp_src::Vector{Float64},
                         x_tgt::Vector{Float64})::Vector{Float64}
    [interp1_safe(xp_src, zp_src, xq) for xq in x_tgt]
end

# ─── Profile loading ──────────────────────────────────────────────────────────
"""
    load_and_prep_profile(fname, profile_idx; kw...) → (xp, zp, clip_offset)

Load one time slice from a SEDEX bathytopo MAT file, reverse to CSHORE
x-convention (0 = offshore), smooth, and clip to `seaward_depth`.

Returns
  xp          — CSHORE x grid starting at 0 (clipped offshore edge)
  zp          — elevations on xp
  clip_offset — x value (pre-clip, full profile) where clipping begins, i.e.
                x_cshore_clipped = x_cshore_full − clip_offset
"""
function load_and_prep_profile(fname::String, profile_idx::Int;
                                dx::Float64     = DX,
                                smooth_win_m    = SMOOTH_WIN_M,
                                seaward_depth   = SEAWARD_DEPTH)
    morph = matread(fname)["morph"]
    xraw  = vec(Float64.(morph["xz_xdata"]))   # distance from dune→offshore (m)
    zall  = Float64.(morph["xz_zdata_interp"]) # (n_profiles × n_pts)
    zraw  = zall[profile_idx, :]

    # Reverse to CSHORE convention: xs = 0 at offshore, increases landward
    xs_full = xraw[1] .- xraw
    zs_full = copy(zraw)

    # Keep only non-NaN points then resample to uniform dx
    iok = findall(!isnan, zs_full)
    isempty(iok) && error("All-NaN profile in $fname, index $profile_idx")
    xs_ok = xs_full[iok]; zs_ok = zs_full[iok]
    xg    = collect(xs_ok[1]:dx:xs_ok[end])
    zg    = [interp1_safe(xs_ok, zs_ok, xi) for xi in xg]

    # Gaussian smoothing (preserves real morphology; avoids aliasing at dx=0.5m)
    σ  = max(smooth_win_m / dx / (2 * sqrt(2 * log(2))), 1e-3)
    hw = round(Int, 3σ)
    kernel = [exp(-0.5 * (i / σ)^2) for i in -hw:hw]
    kernel ./= sum(kernel)
    n    = length(zg)
    zsm  = similar(zg)
    for i in 1:n
        s = 0.0; wt = 0.0
        for k in -hw:hw
            j = clamp(i + k, 1, n)
            s  += kernel[k + hw + 1] * zg[j]
            wt += kernel[k + hw + 1]
        end
        zsm[i] = s / wt
    end

    # Clip at seaward depth
    idx_clip = findfirst(z -> z >= seaward_depth, zsm)
    idx_clip === nothing && (idx_clip = 1)
    clip_offset = xg[idx_clip]

    xp = xg[idx_clip:end] .- clip_offset
    zp = zsm[idx_clip:end]
    return xp, zp, clip_offset
end

# ─── Loading AWAC forcing ─────────────────────────────────────────────────────
"""
    load_awac_forcing() → NamedTuple

Load wave parameters (AWAC) and tidal water level, return as CSHORE BC arrays.
All arrays are indexed 1:N_BC.

Wave angle conversion:
  Shore normal is the 270° azimuth (waves from due-west hit normally).
  CSHORE angle = 270° − AWAC_mean_dir  →  +ve = transport northward (+y).
"""
function load_awac_forcing()
    wdat = matread(joinpath(SEDEX_DIR,
                            "SEDEX2_Mooring_BulkWaveParameters_AWAC.mat"))["data"]
    tdat = matread(joinpath(SEDEX_DIR,
                            "SEDEX2_Mooring_Tides_AWAC.mat"))["data"]

    t_matlab = vec(Float64.(wdat["time"]))
    Hs       = vec(Float64.(wdat["sea_surface_wave_significant_height"]))
    Tm       = vec(Float64.(wdat["sea_surface_wave_mean_period"]))
    dir_mean = vec(Float64.(wdat["sea_surface_wave_mean_direction"]))
    swl      = vec(Float64.(tdat["water_level_elevation"]))

    # Seconds elapsed since first AWAC record (hourly grid)
    timebc = (t_matlab .- t_matlab[1]) .* 86400.0

    # Fill isolated NaN/missing values (linear interpolation for continuity)
    function fill_nans!(v::Vector{Float64}, default::Float64)
        n = length(v)
        for i in 1:n
            isnan(v[i]) || continue
            # find last valid before i
            il = 0
            for j in (i - 1):-1:1
                !isnan(v[j]) && (il = j; break)
            end
            # find first valid after i
            ir = 0
            for j in (i + 1):n
                !isnan(v[j]) && (ir = j; break)
            end
            if il > 0 && ir > 0
                t     = Float64(i - il) / Float64(ir - il)
                v[i]  = v[il] * (1 - t) + v[ir] * t
            elseif il > 0
                v[i] = v[il]
            elseif ir > 0
                v[i] = v[ir]
            else
                v[i] = default
            end
        end
    end

    fill_nans!(Hs,       max(0.5, mean(filter(!isnan, Hs))))
    fill_nans!(Tm,       mean(filter(!isnan, Tm)))
    fill_nans!(dir_mean, 270.0)
    fill_nans!(swl,      0.0)

    # Enforce physical bounds
    clamp!(Hs,  0.0,  15.0)
    clamp!(Tm,  3.0,  25.0)
    clamp!(swl, -2.0,  4.0)

    # CSHORE wave angle (rad): positive → northward transport
    ang_deg = 270.0 .- dir_mean   # range roughly −30° to +34°
    wangbc  = deg2rad.(ang_deg)

    # Hrms from Hs (Rayleigh assumption)
    hrmsbc = Hs ./ sqrt(2)

    # ── Interpolate hourly AWAC data to 15-minute BC windows ─────────────────
    # The RBR/intertidal sensors run at 15 min; using the same resolution lets
    # the model capture tidal variability more faithfully and aligns BC windows
    # with the validation timeseries without any time-averaging mismatch.
    dt_fine  = DT_BC_H * 3600.0          # 900 s  (DT_BC_H = 0.25 h)
    t_fine   = collect(0.0:dt_fine:timebc[end])
    function interp_to_fine(t_c, v_c)
        [interp1_safe(t_c, v_c, ti) for ti in t_fine]
    end
    timebc_f = t_fine
    hrmsbc_f = interp_to_fine(timebc, hrmsbc)
    tpbc_f   = interp_to_fine(timebc, Tm)
    swlbc_f  = interp_to_fine(timebc, swl)
    wangbc_f = interp_to_fine(timebc, wangbc)
    hs_fine  = interp_to_fine(timebc, Hs)

    return (timebc   = timebc_f,
            hrmsbc   = hrmsbc_f,
            tpbc     = tpbc_f,
            swlbc    = swlbc_f,
            wangbc   = wangbc_f,
            hs_awac  = hs_fine,     # 15-min Hs for plotting
            dir_awac = dir_mean,    # hourly, reference only
            t_matlab = t_matlab)
end

# ─── Grain-size fraction field ────────────────────────────────────────────────
"""
    make_fractions(zp, n_classes; z_fine, z_coarse) → Matrix{Float64}

Build an (n_nodes × n_classes) initial-fraction matrix that transitions
smoothly from fine sediment (class 1 = 0.15 mm) at depth `z_fine` to
coarse sediment (class n_classes = 0.25 mm) above `z_coarse`.

Each node's weight is a unit-sum Gaussian centred on the blended class index.
"""
function make_fractions(zp::Vector{Float64}, n_classes::Int;
                         z_fine::Float64   = -4.0,
                         z_coarse::Float64 = 0.0)
    n     = length(zp)
    fracs = zeros(Float64, n, n_classes)
    σ_cls = 0.9   # spread across classes (in class-index units)
    for i in 1:n
        t = clamp((zp[i] - z_fine) / (z_coarse - z_fine), 0.0, 1.0)
        c_center = 1.0 + t * (n_classes - 1)   # 1.0 (fine) → n_classes (coarse)
        for c in 1:n_classes
            fracs[i, c] = exp(-0.5 * ((c - c_center) / σ_cls)^2)
        end
        fracs[i, :] ./= sum(fracs[i, :])
    end
    return fracs
end

# ─── Build CshoreBMI config ───────────────────────────────────────────────────
function make_hindcast_config(xp::Vector{Float64}, zp::Vector{Float64},
                               F::NamedTuple)
    fracs = make_fractions(zp, N_CLASSES)
    sed   = make_sediment(d50    = D50_MEAN,
                          effb   = EFFB,
                          efff   = EFFF,
                          slp    = SLP,
                          blp    = BLP,
                          tanphi = TANPHI)
    mf    = MultifractionConfig(
        grain_sizes               = D50_CLASSES,
        initial_fractions         = fill(1.0 / N_CLASSES, N_CLASSES),
        initial_fractions_spatial = fracs,
        nlayers          = 3,
        layer_thickness  = 0.2,
        porosity         = 0.4,
        n_pickup_smooth  = 15,
    )
    build_config(
        bathymetry_x = xp,
        bathymetry_z = zp,
        dx           = DX,
        timebc       = copy(F.timebc),
        hrmsbc       = copy(F.hrmsbc),
        tpbc         = copy(F.tpbc),
        swlbc        = copy(F.swlbc),
        wangbc       = copy(F.wangbc),
        options      = OptionFlags(
            iprofl  = 1,    # morphological updating
            iangle  = 1,    # oblique waves + longshore current
            iroll   = 1,    # surface roller
            ismooth = 1,    # profile smoothing
            iover   = 1,    # iterated overtopping (required by infilt)
            infilt  = 1,    # beach-face groundwater infiltration
            # Note: infilt=1 and iperm=1 are mutually exclusive in CSHORE.
            # infilt=1 (Kobayashi infiltration) is used here for the swash zone.
            # Switch to iperm=1 (porous bed) if modelling gravel or coarse sand.
        ),
        sediment     = sed,
        multifraction= mf,
        gamma        = GAMMA,
        gamma_method = :gamma_sr,
    )
end

# ─── Shoreline position helper ────────────────────────────────────────────────
function shoreline_x(m::CshoreBMI)::Float64
    jsl = m.state.jswl[1]
    jsl >= 2 && return m.state.xb[jsl]
    for j in 1:m.state.jmax[1]
        m.state.zb[j, 1] >= 0.0 && return m.state.xb[j]
    end
    return m.state.xb[m.state.jmax[1]]
end

# ─── Hrms at a cross-shore position ──────────────────────────────────────────
function hrms_at_x(m::CshoreBMI, x_target::Float64)::Float64
    nn = m.state.jmax[1]
    nn < 1 && return 0.0
    j  = argmin(abs.(m.state.xb[1:nn] .- x_target))
    return m.state.hrms[j, 1]
end

# ─── 2 % runup elevation (R2) from model state ───────────────────────────────
# CSHORE tracks the swash zone; a simple surrogate for R2 = SWL + runup_setup
# uses the highest wet node with a small threshold.
function r2_estimate(m::CshoreBMI)::Float64
    nn  = m.state.jmax[1]
    nn < 2 && return 0.0
    jsl = m.state.jswl[1]
    # Estimate runup: ~ SWL + 0.5*(berm_height - SWL) as a surrogate.
    # A proper R2 requires wave-by-wave statistics; here we report zb at the
    # highest wetted node (overwash limit) as a conservative proxy.
    jsl_safe = clamp(jsl, 1, nn)
    return m.state.zb[jsl_safe, 1]
end

# ─── ──────────────────────────────────────────────────────────────────────────
#                              MAIN SIMULATION
# ─── ──────────────────────────────────────────────────────────────────────────
println("=" ^ 70)
println("  Q2D SEDEX2 Hindcast — Oysterville WA, 3 Aug – 8 Sep 2016")
println("=" ^ 70)

# ── 1. Load AWAC forcing ──────────────────────────────────────────────────────
println("\n[1/5]  Loading AWAC forcing …")
F     = load_awac_forcing()
N_BC  = length(F.timebc)
N_STEPS = N_BC - 1
t_end_days = round(F.timebc[end] / 86400; digits=1)
println("       $(N_BC) hourly records  ($(t_end_days) days)")
println("       Hs range: $(round(minimum(F.hs_awac), digits=2)) – " *
        "$(round(maximum(F.hs_awac), digits=2)) m  " *
        "(mean $(round(mean(F.hs_awac), digits=2)) m)")
println("       Tp range: $(round(minimum(F.tpbc), digits=1)) – " *
        "$(round(maximum(F.tpbc), digits=1)) s")
println("       Wave angle: $(round(minimum(rad2deg.(F.wangbc)), digits=1)) – " *
        "$(round(maximum(rad2deg.(F.wangbc)), digits=1)) °  " *
        "(mean $(round(mean(rad2deg.(F.wangbc)), digits=1)) °)")
println("       SWL range: $(round(minimum(F.swlbc), digits=2)) – " *
        "$(round(maximum(F.swlbc), digits=2)) m NAVD88")

# ── 2. Build transect profiles ────────────────────────────────────────────────
println("\n[2/5]  Building transect profiles …")
println("       IC profile: 2016-08-03 (index 2, matching AWAC start)")

# Load the two anchor profiles (Aug 3 = profile index 2)
const IC_IDX = 2

xp17, zp17, xclip17 = load_and_prep_profile(
    joinpath(SEDEX_DIR, "SEDEX_Line17_bathytopo_time_interp.mat"), IC_IDX)
xp29, zp29, xclip29 = load_and_prep_profile(
    joinpath(SEDEX_DIR, "SEDEX_Line29_bathytopo_time_interp.mat"), IC_IDX)

println("       Line 17: $(length(xp17)) nodes  " *
        "x ∈ [0, $(round(xp17[end]; digits=0)) m]  " *
        "z ∈ [$(round(minimum(zp17); digits=1)), $(round(maximum(zp17); digits=1))] m  " *
        "(clip offset = $(round(xclip17; digits=0)) m)")
println("       Line 29: $(length(xp29)) nodes  " *
        "x ∈ [0, $(round(xp29[end]; digits=0)) m]  " *
        "z ∈ [$(round(minimum(zp29); digits=1)), $(round(maximum(zp29); digits=1))] m  " *
        "(clip offset = $(round(xclip29; digits=0)) m)")

# Build a common x-grid (shortest of the two profiles) for interpolation
x_max_common = min(xp17[end], xp29[end])
xp_common    = collect(0.0:DX:x_max_common)
N_X_COMMON   = length(xp_common)

zp17_c = interp_profile(xp17, zp17, xp_common)
zp29_c = interp_profile(xp29, zp29, xp_common)

# Transect y positions (state-plane northing and relative)
y_sp   = collect(range(LINE17_Y_SP, LINE29_Y_SP; length = N_TR))
y_pos  = y_sp .- y_sp[1]   # 0 → 200 m relative
dy     = y_pos[2] - y_pos[1]

println("       $(N_TR) transects  Δy = $(round(dy; digits=0)) m  " *
        "(y = $(Int.(round.(y_pos; digits=0))) m)")

# Linearly blend Line 17 → Line 29 for each transect
profiles = Tuple{Vector{Float64}, Vector{Float64}}[]
for i in 1:N_TR
    w    = (y_sp[i] - LINE17_Y_SP) / (LINE29_Y_SP - LINE17_Y_SP)
    zp_i = (1.0 - w) .* zp17_c .+ w .* zp29_c
    push!(profiles, (copy(xp_common), copy(zp_i)))
end

# ── 3. Build CshoreBMI instances ─────────────────────────────────────────────
println("\n[3/5]  Building $(N_TR) CshoreBMI instances …")
transects = CshoreBMI[]
for (i, (xp_i, zp_i)) in enumerate(profiles)
    cfg = make_hindcast_config(xp_i, zp_i, F)
    push!(transects, CshoreBMI(cfg))
    print("\r       $i / $N_TR  ($(N_X_COMMON) nodes, DX=$(DX) m)")
end
println()

# Q2D TransectGrid
mean_ang = mean(F.wangbc)
grid = TransectGrid(
    transects, y_pos;
    angle_mode   = WaveAngleShoreline,
    wave_angle_0 = mean_ang,
    lsbc         = LongshoreBoundary(),
)

xsl0 = [shoreline_x(m) for m in transects]
println("       Initial shorelines:")
for i in 1:N_TR
    @printf("         TR %d (y=%3.0f m, Y_sp=%5.0f m):  x_sl = %.1f m\n",
            i, y_pos[i], y_sp[i], xsl0[i])
end

# Sensor cross-shore position in CSHORE clipped frame (Line 29 / TR5)
# RBR 41404: x_stateplane = 226665; Line 29 offshore x_sp = 224433
# x_full = 226665 − 224433 = 2232 m (pre-clip full profile)
# x_cshore_clipped = x_full − clip_offset
rbr_x_cshore = (RBR41404_X_SP - LINE29_X_SP_OFFSHORE) - xclip29
println(@sprintf("\n       RBR 41404 → x_cshore (Line 29 frame) = %.0f m", rbr_x_cshore))

# ── 4. Snapshot setup ─────────────────────────────────────────────────────────
# Sep 2 = 30 days after Aug 3.  Index is in BC windows (DT_BC_H hours each).
T_SEP2_S = 30 * 86400.0                   # 30 days in seconds
I_SEP2   = min(round(Int, T_SEP2_S / (DT_BC_H * 3600.0)), N_STEPS)  # = 2880 at 15 min

# Snapshot grid (every SNAP_EVERY hours, plus t=0, Sep 2, and final)
snaps_at = sort(unique(vcat(0,
                            collect(SNAP_EVERY:SNAP_EVERY:N_STEPS),
                            I_SEP2,
                            N_STEPS)))
N_SNAP   = length(snaps_at)
snap_idx = Dict(s => i for (i, s) in enumerate(snaps_at))

println("\n       Snapshots: every $(SNAP_EVERY) h + Sep 2 (i=$(I_SEP2)) + final")
println("       Total snapshots: $(N_SNAP)")

# Storage arrays
xsl_hist   = Matrix{Float64}(undef, N_TR,   N_SNAP)  # shoreline per transect
hrms_tr5   = Vector{Float64}(undef, N_SNAP)          # Hrms at RBR site (TR5)
r2_tr5     = Vector{Float64}(undef, N_SNAP)          # R2 proxy (TR5)
t_hist     = Vector{Float64}(undef, N_SNAP)

# Full profiles at Sep 2 (filled during run)
zb_sep2    = Vector{Vector{Float64}}(undef, N_TR)
xb_sep2    = Vector{Vector{Float64}}(undef, N_TR)

function record!(itime)
    si = snap_idx[itime]
    for i in 1:N_TR
        xsl_hist[i, si] = shoreline_x(transects[i])
    end
    m5 = transects[N_TR]
    x_target = clamp(rbr_x_cshore, 0.0, m5.state.xb[m5.state.jmax[1]])
    hrms_tr5[si] = hrms_at_x(m5, x_target)
    r2_tr5[si]   = r2_estimate(m5)
    t_hist[si]   = itime == 0 ? 0.0 : F.timebc[itime + 1]
end

record!(0)

# ── 5. Run simulation ─────────────────────────────────────────────────────────
println("\n[4/5]  Running $(N_STEPS) BC windows …")
t_wall0 = time()

for itime in 1:N_STEPS
    step_transect_grid!(grid, itime)

    # Capture Sep 2 full profiles
    if itime == I_SEP2
        for i in 1:N_TR
            jm = transects[i].state.jmax[1]
            zb_sep2[i] = copy(transects[i].state.zb[1:jm, 1])
            xb_sep2[i] = copy(transects[i].state.xb[1:jm])
        end
        println("\n       Sep 2 profiles captured at " *
                "t = $(round(F.timebc[I_SEP2 + 1] / 86400; digits=1)) days")
    end

    itime ∈ snaps_at && record!(itime)

    if itime % (SNAP_EVERY * 4) == 0
        pct = round(100 * itime / N_STEPS; digits=1)
        td  = round(F.timebc[itime + 1] / 86400; digits=1)
        θd  = round(rad2deg(F.wangbc[min(itime + 1, N_BC)]); digits=1)
        print("\r       $(pct)% — day $(td)  θ = $(θd)°")
    end
end

elapsed = round(time() - t_wall0; digits=1)
println("\n       Done ($(elapsed) s).  $(N_SNAP) snapshots.")

# ─── Save simulation checkpoint ──────────────────────────────────────────────
# Serialise key arrays (Julia stdlib Serialization) so post-processing figures
# can be regenerated without re-running the ~13-min simulation.
const CHECKPOINT_FILE = joinpath(OUTDIR, "q2d_hcast_checkpoint.jls")
let ck = Dict{String, Any}(
        "xsl_hist"     => xsl_hist,
        "xsl0"         => xsl0,
        "hrms_tr5"     => hrms_tr5,
        "r2_tr5"       => r2_tr5,
        "t_hist"       => t_hist,
        "y_pos"        => y_pos,
        "y_sp"         => y_sp,
        "xb_sep2"      => xb_sep2,
        "zb_sep2"      => zb_sep2,
        "xp17"         => xp17,    "zp17" => zp17,
        "xp29"         => xp29,    "zp29" => zp29,
        "xp_common"    => xp_common,
        "profiles_x"   => [profiles[i][1] for i in 1:N_TR],
        "profiles_z"   => [profiles[i][2] for i in 1:N_TR],
        "rbr_x_cshore" => rbr_x_cshore,
        "awac_timebc"  => F.timebc,
        "awac_hs"      => F.hs_awac,
        "awac_wangbc"  => F.wangbc,
    )
    open(CHECKPOINT_FILE, "w") do io; serialize(io, ck); end
    println("Checkpoint saved → $CHECKPOINT_FILE")
end

# ─── Post-process ─────────────────────────────────────────────────────────────
dxsl_raw = xsl_hist .- xsl0     # raw: +ve = landward (CSHORE convention)
dxsl     = -dxsl_raw            # plot: +ve = seaward (accretion)
t_day    = t_hist ./ 86400.0
y_km     = y_pos ./ 1e3

println("\nFinal shoreline change [+ve = seaward]:")
for i in 1:N_TR
    @printf("  TR %d (y=%3.0f m):  Δx_sl = %+.2f m\n",
            i, y_pos[i], dxsl[i, end])
end

# ─── Load validation data ─────────────────────────────────────────────────────
println("\n[5/5]  Loading validation data …")

# ── 5a. Sep 2 survey profiles (Line 17 = TR1, Line 29 = TR5) ─────────────────
# Profile index 32 in the MAT file = Sep 2 (Aug 2 + 31 days)
const SEP2_IDX = 32
xp17_sep2, zp17_sep2, _ = load_and_prep_profile(
    joinpath(SEDEX_DIR, "SEDEX_Line17_bathytopo_time_interp.mat"), SEP2_IDX)
xp29_sep2, zp29_sep2, _ = load_and_prep_profile(
    joinpath(SEDEX_DIR, "SEDEX_Line29_bathytopo_time_interp.mat"), SEP2_IDX)
println("       Sep 2 survey profiles loaded (Lines 17 & 29)")

# ── 5b. RBR wave height (inner surf zone Hs timeseries) ──────────────────────
rbr_t_sec   = Float64[]
rbr_hs_obs  = Float64[]
try
    df_intertidal = CSV.read(
        joinpath(SEDEX_DIR, "Intertidal", "continuous_products",
                 "sedex_15min_continuous.csv"), DataFrame;
        types = Dict(:time_bin_end_utc => String,
                     :sensor_id        => String,
                     :platform         => String,
                     :wave_hs_ss_m     => Float64))

    # Filter: RBR sensor 41404 (seaward-most sensor, closest to Line 29 x pos)
    df_rbr = filter(row -> !ismissing(row.platform) &&
                            row.platform == "rbr" &&
                            !ismissing(row.sensor_id) &&
                            row.sensor_id == "41404" &&
                            !ismissing(row.wave_hs_ss_m), df_intertidal)

    # Time parsing: "2016-08-03T18:15:00Z" format
    awac_t0_dt = DateTime(2016, 8, 3, 0, 18, 5)   # AWAC first record
    df_format  = dateformat"yyyy-mm-ddTHH:MM:SSZ"
    for row in eachrow(df_rbr)
        try
            dt = DateTime(String(row.time_bin_end_utc), df_format)
            t_s = Dates.value(dt - awac_t0_dt) / 1000.0   # ms → s
            push!(rbr_t_sec,  t_s)
            push!(rbr_hs_obs, Float64(row.wave_hs_ss_m))
        catch; end
    end
    println("       RBR 41404: $(length(rbr_hs_obs)) wave-height records")
catch e
    println("       WARNING: RBR data load failed — $e")
end

# ── 5c. Argus runup (2 % exceedance elevation timeseries) ────────────────────
runup_t_sec  = Float64[]
runup_rp90   = Float64[]
try
    df_intertidal_r = CSV.read(
        joinpath(SEDEX_DIR, "Intertidal", "continuous_products",
                 "sedex_15min_continuous.csv"), DataFrame)
    df_ru = filter(row -> !ismissing(row.platform) &&
                           row.platform == "runup" &&
                           !ismissing(row.runup_z_p90_m), df_intertidal_r)
    awac_t0_dt = DateTime(2016, 8, 3, 0, 18, 5)
    df_format  = dateformat"yyyy-mm-ddTHH:MM:SSZ"
    for row in eachrow(df_ru)
        try
            dt  = DateTime(String(row.time_bin_end_utc), df_format)
            t_s = Dates.value(dt - awac_t0_dt) / 1000.0
            push!(runup_t_sec, t_s)
            push!(runup_rp90,  Float64(row.runup_z_p90_m))
        catch; end
    end
    println("       Argus runup: $(length(runup_rp90)) records (90th-pct elevation)")
catch e
    println("       WARNING: Runup data load failed — $e")
end

# ─── Skill metrics ────────────────────────────────────────────────────────────
function skill_score(z_ini::Vector{Float64},
                     z_obs::Vector{Float64},
                     z_mod::Vector{Float64})
    valid = .!isnan.(z_obs) .& .!isnan.(z_mod)
    sum(valid) < 3 && return (bss=NaN, rmse=NaN, r=NaN)
    err  = z_mod[valid] .- z_obs[valid]
    base = z_ini[valid] .- z_obs[valid]
    rmse = sqrt(mean(err .^ 2))
    bss  = 1.0 - sum(err .^ 2) / max(sum(base .^ 2), 1e-12)
    r    = cor(z_mod[valid], z_obs[valid])
    return (bss = bss, rmse = rmse, r = r)
end

println("\n─── Morphology Skill (Sep 2) ───────────────────────────────────────")
sk17 = (bss=NaN, rmse=NaN, r=NaN)
sk29 = (bss=NaN, rmse=NaN, r=NaN)

if isassigned(zb_sep2, 1)
    # TR1 vs Line 17
    x1_mod = xb_sep2[1]
    z1_mod = zb_sep2[1]
    z1_ini = interp_profile(xp17, zp17, x1_mod)
    z1_obs = interp_profile(xp17_sep2, zp17_sep2, x1_mod)
    sk17   = skill_score(z1_ini, z1_obs, z1_mod)
    @printf("  Line 17 (TR1):  RMSE = %.3f m   BSS = %+.3f   r = %+.3f\n",
            sk17.rmse, sk17.bss, sk17.r)

    # TR5 vs Line 29
    x5_mod = xb_sep2[N_TR]
    z5_mod = zb_sep2[N_TR]
    z5_ini = interp_profile(xp29, zp29, x5_mod)
    z5_obs = interp_profile(xp29_sep2, zp29_sep2, x5_mod)
    sk29   = skill_score(z5_ini, z5_obs, z5_mod)
    @printf("  Line 29 (TR5):  RMSE = %.3f m   BSS = %+.3f   r = %+.3f\n",
            sk29.rmse, sk29.bss, sk29.r)
else
    println("  Sep 2 profiles not captured — check I_SEP2 = $I_SEP2")
end

# ─── Figure 1: Morphology comparison at Sep 2 ────────────────────────────────
println("\nSaving morphology figure …")
fig_morph = Figure(size = (1300, 560), fontsize = 13)

for (panel, tr_i, xp_obs, zp_obs, xp_ini, zp_ini, lname, sk) in [
        (1, 1,    xp17_sep2, zp17_sep2, xp17, zp17, "Line 17 (TR1)", sk17),
        (2, N_TR, xp29_sep2, zp29_sep2, xp29, zp29, "Line 29 (TR5)", sk29)]

    ax = Axis(fig_morph[1, panel];
        xlabel = "Cross-shore distance x (m)",
        ylabel = "Elevation (m NAVD88)",
        title  = "$lname — Model vs Survey  (Sep 2)")

    x_mod = isassigned(xb_sep2, tr_i) ? xb_sep2[tr_i] : xp_common
    z_mod = isassigned(zb_sep2, tr_i) ? zb_sep2[tr_i] : zp_ini
    z_ini = interp_profile(xp_ini, zp_ini, x_mod)

    # Ocean fill
    band!(ax, x_mod, fill(-12.0, length(x_mod)), min.(z_ini, 0.0);
          color = (:lightblue, 0.25))
    hlines!(ax, [0.0]; color = (:steelblue, 0.4), linestyle = :dash,
            linewidth = 1.0)
    # Survey lines
    lines!(ax, xp_ini, zp_ini;
           color = (:gray40, 0.75), linestyle = :dash,
           linewidth = 1.5, label = "Initial (Aug 3)")
    lines!(ax, xp_obs, zp_obs;
           color = :black, linewidth = 2.0, label = "Observed (Sep 2)")
    lines!(ax, x_mod, z_mod;
           color = :crimson, linewidth = 2.2, label = "Model (Sep 2)")
    # Skill annotation
    txt = isnan(sk.bss) ? "No Sep 2 data" :
          @sprintf("RMSE = %.3f m   BSS = %+.3f   r = %+.3f", sk.rmse, sk.bss, sk.r)
    text!(ax, x_mod[end] * 0.97, maximum(z_ini) - 0.4;
          text = txt, align = (:right, :top), fontsize = 11, color = :gray30)
    axislegend(ax; position = :lt, framevisible = true, framecolor = :gray80,
               fontsize = 10)
    ylims!(ax, -10.5, maximum(z_ini) + 1.0)
end

morph_path = joinpath(OUTDIR, "q2d_hcast_morph_sep2.png")
save(morph_path, fig_morph; px_per_unit = 2)
println("  → $morph_path")

# ─── Figure 2: RBR Hs timeseries comparison ───────────────────────────────────
println("Saving Hs timeseries figure …")
fig_hs = Figure(size = (1100, 480), fontsize = 13)

ax_hs = Axis(fig_hs[1, 1];
    xlabel = "Time (days from 3 Aug 2016)",
    ylabel = "Hs  (m)",
    title  = "Inner surf zone wave height at RBR 41404 (x ≈ $(round(Int,rbr_x_cshore)) m)")

# Model: Hrms × √2 ≈ Hs at sensor location (TR5)
model_hs_ts = hrms_tr5 .* sqrt(2)
lines!(ax_hs, t_day, model_hs_ts;
       color = :crimson, linewidth = 2.0, label = "Model Hs (TR5, x=$(round(Int,rbr_x_cshore)) m)")

# Offshore AWAC (for reference)
t_awac_day = F.timebc ./ 86400.0
lines!(ax_hs, t_awac_day, F.hs_awac;
       color = (:gray50, 0.55), linewidth = 1.2, linestyle = :dash,
       label = "Offshore Hs (AWAC)")

# Observed RBR
if !isempty(rbr_hs_obs)
    scatter!(ax_hs, rbr_t_sec ./ 86400.0, rbr_hs_obs;
             color = :steelblue, markersize = 5,
             label = "Observed Hs (RBR 41404)")
end

axislegend(ax_hs; position = :lt, framevisible = true, framecolor = :gray80,
           fontsize = 10)
xlims!(ax_hs, 0.0, t_end_days)
ylims!(ax_hs, 0.0, max(maximum(filter(x -> !isnan(x), model_hs_ts)) * 1.4,
                       !isempty(rbr_hs_obs) ? maximum(rbr_hs_obs) * 1.4 : 1.0, 1.0))

hs_path = joinpath(OUTDIR, "q2d_hcast_hs_timeseries.png")
save(hs_path, fig_hs; px_per_unit = 2)
println("  → $hs_path")

# ─── Figure 3: Argus runup comparison ────────────────────────────────────────
println("Saving runup comparison figure …")
fig_ru = Figure(size = (1100, 460), fontsize = 13)

ax_ru = Axis(fig_ru[1, 1];
    xlabel = "Time (days from 3 Aug 2016)",
    ylabel = "Runup elevation z (m NAVD88)",
    title  = "Runup 90th-percentile elevation:  Model (shoreline proxy) vs Argus")

lines!(ax_ru, t_day, r2_tr5;
       color = :crimson, linewidth = 2.0, label = "Model z_sl (TR5 shoreline, proxy)")

if !isempty(runup_rp90)
    scatter!(ax_ru, runup_t_sec ./ 86400.0, runup_rp90;
             color = :steelblue, markersize = 5,
             label = "Observed z_p90 (Argus)")
end

hlines!(ax_ru, [0.0]; color = (:gray50, 0.4), linestyle = :dot, linewidth = 1.0)
axislegend(ax_ru; position = :lt, framevisible = true, framecolor = :gray80)
xlims!(ax_ru, 0.0, t_end_days)

ru_path = joinpath(OUTDIR, "q2d_hcast_runup.png")
save(ru_path, fig_ru; px_per_unit = 2)
println("  → $ru_path")

# ─── Figure 4: Hovmöller Δx_sl(y, t) ─────────────────────────────────────────
println("Saving Hovmöller figure …")
fig_hov = Figure(size = (860, 500), fontsize = 13)

ax_hov = Axis(fig_hov[1, 1];
    xlabel = "Alongshore position y (m)",
    ylabel = "Time (days from 3 Aug 2016)",
    title  = "Shoreline change Δx_sl (m)  [+ve = seaward accretion]\n" *
             "5 transects, 50 m spacing, Line 17 → Line 29")

clim_hov = max(maximum(abs.(dxsl)), 0.1)
hm = heatmap!(ax_hov, y_pos, t_day, dxsl';
    colormap   = :RdBu,
    colorrange = (-clim_hov, clim_hov))
Colorbar(fig_hov[1, 2], hm; label = "Δx_sl (m)", width = 15)

# Mark Line 17 and Line 29 positions
vlines!(ax_hov, [y_pos[1]];    color = :black, linestyle = :dash, linewidth = 1.5)
vlines!(ax_hov, [y_pos[N_TR]]; color = :black, linestyle = :dash, linewidth = 1.5)
text!(ax_hov, y_pos[1]    + 3, t_day[end] * 0.97; text = "Line 17", fontsize = 10)
text!(ax_hov, y_pos[N_TR] - 3, t_day[end] * 0.97; text = "Line 29", fontsize = 10,
      align = (:right, :top))

hov_path = joinpath(OUTDIR, "q2d_hcast_hovmoller.png")
save(hov_path, fig_hov; px_per_unit = 2)
println("  → $hov_path")

# ─── Figure 5: Plan-form animation ───────────────────────────────────────────
println("Building plan-form animation …")
fig_anim = Figure(size = (1200, 540), fontsize = 13)

ax_sl = Axis(fig_anim[1, 1];
    xlabel = "Alongshore position y (m)",
    ylabel = "Shoreline position x_sl (m)",
    title  = "Plan-form shoreline  [SEDEX2 Q2D hindcast]")

ax_hs2 = Axis(fig_anim[1, 2];
    xlabel = "Alongshore position y (m)",
    ylabel = "Wave angle θ (°)",
    title  = "Offshore wave angle (AWAC)")

# Static references
lines!(ax_sl, y_pos, xsl0; color = (:gray40, 0.65), linestyle = :dash,
       linewidth = 1.5, label = "Initial (Aug 3)")

xsl_obs  = Observable(xsl_hist[:, 1])
ang_obs  = Observable(rad2deg(F.wangbc[1]))
txt_lbl  = Label(fig_anim[2, :],
    @lift(@sprintf("t = 0.0 days  |  θ = %+.1f°", $ang_obs));
    halign = :center, fontsize = 14, font = :bold)

lines!(ax_sl, y_pos, xsl_obs;  color = :crimson,   linewidth = 2.5, label = "Model")
band!(ax_sl, y_pos, Observable(xsl0), xsl_obs; color = (:crimson, 0.18))
axislegend(ax_sl; position = :lt, framevisible = true, framecolor = :gray80)

# Wave angle vs time (full record, with current position marker)
t_awac_day  = F.timebc ./ 86400.0
ang_deg_all = rad2deg.(F.wangbc)
lines!(ax_hs2, t_awac_day, ang_deg_all; color = :steelblue, linewidth = 1.2)
hlines!(ax_hs2, [0.0]; color = (:gray50, 0.5), linestyle = :dash, linewidth = 1)
time_marker_x = Observable(0.0f0)
time_marker_y = Observable(Float32(ang_deg_all[1]))
scatter!(ax_hs2, time_marker_x, time_marker_y; color = :crimson, markersize = 12)
xlims!(ax_hs2, 0.0, t_end_days)

xlims!(ax_sl, y_pos[1] - 5, y_pos[end] + 5)
ylims!(ax_sl, minimum(xsl0) - 25, maximum(xsl0) + 35)

gif_path = joinpath(OUTDIR, "q2d_hcast_animation.gif")
record(fig_anim, gif_path, 1:N_SNAP; framerate = 8) do si
    xsl_obs[]      = xsl_hist[:, si]
    t_s            = t_hist[si]
    t_d            = t_s / 86400.0
    bc_i           = clamp(round(Int, t_s / 3600.0) + 1, 1, N_BC)
    θ_d            = rad2deg(F.wangbc[bc_i])
    ang_obs[]      = θ_d
    time_marker_x[] = Float32(t_d)
    time_marker_y[] = Float32(θ_d)
    txt_lbl.text[] = @sprintf(
        "t = %.1f days  |  θ_AWAC = %+.1f°  |  RMSE_17 = %.3f m",
        t_d, θ_d, isnan(sk17.rmse) ? 0.0 : sk17.rmse)
end
println("  → $gif_path")

# ─── Summary ──────────────────────────────────────────────────────────────────
println("\n" * "=" ^ 70)
println("  Q2D SEDEX2 hindcast complete.")
println("  Wall time: $(elapsed) s")
println("  Outputs:")
for f in [morph_path, hs_path, ru_path, hov_path, gif_path]
    println("    $f")
end
println("=" ^ 70)

println("""
Notes / next steps
──────────────────
 • Calibrate EFFB, EFFF, SLP, BLP against Line 17 & 29 Sep 2 morphology.
 • gamma_sr is used; compare to :ruessink2003 for sensitivity.
 • infilt+iperm (groundwater) may need soil hydraulic parameters — check
   CSHORE Fortran defaults or add an aquifer config.
 • Wave angle uses AWAC mean direction (sea_surface_wave_mean_direction).
   If peak direction is preferred swap the field in load_awac_forcing().
 • Extend to MBES-derived transects (see q2d_sedex2_multibeam.jl) for
   richer spatial context; use MBES offshore + Line profiles for beach face.
 • Vector ADV longshore currents: no stateplane position in current CSV;
   add cross-shore positions from raw Vector files to enable v-comparison.
 • Argus runup comparison uses shoreline z as a proxy for z_sl; a proper R2
   requires integrating the CSHORE swash-zone statistics.
""")
