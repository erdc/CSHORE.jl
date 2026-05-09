#!/usr/bin/env julia
#==============================================================================
q2d_sedex2_hindcast.jl
Comprehensive Q2D morphodynamic hindcast — SEDEX2 Oysterville, WA, 2016.

Experiment period: 3 Aug – 13 Sep 2016 (~41 days).
Forcing:  AWAC mooring bulk wave parameters + tidal water level (hourly,
          interpolated to 15-min BC windows to match RBR/intertidal cadence).
Profiles: Lines 17 and 29 merged bathytopo surveys (Aug 3 initial condition).
          TR1 = Line 17  (Y_sp = 142750 m)
          TR2 = Line 29  (Y_sp = 142950 m)
Sediment: 5 grain-size classes, 0.15 mm (offshore) → 0.25 mm (beach face).
Physics:  oblique waves (iangle=1), surface roller (iroll=1),
          infragravity (IgConfig — Green's law + energy balance + swash aug),
          overtopping (iover=1), Boussinesq groundwater model (GroundwaterConfig),
          beach-face infiltration (infilt=1, iover=1); low K limits inland wave penetration,
          profile change (iprofl=1), γ = gamma_sr.
Resolution: dx = 0.5 m,  dy = 200 m (2 transects).

Coordinate conventions
  ─────────────────────
  State-plane: X = easting (increases landward on W-facing coast),
               Y = northing (increases northward = +y direction for Q2D).
  CSHORE: x = 0 at offshore boundary, x increases landward.
  Wave angle (wangbc): positive → longshore transport in +y (northward).
      Shore normal is 90° (east-facing in nautical convention → waves from W).
      CSHORE angle = 270° − AWAC_direction_deg

Groundwater IC
  ─────────────
  The Boussinesq solver cold-start sets gw_eta ≈ tidal SWL (≈0 m) everywhere.
  Equilibration from SWL to observed WT (~2.5–2.6 m NAVD88) takes L²/α ≈ 61
  days >> 41-day hindcast, so the model never recovers.  We pre-seed gw_eta
  with a linear profile (mean_swl at the shoreline → GW_ETA_LANDWARD at the
  profile end) before the first step; the all-zero check in step_groundwater!
  then skips re-initialization.

Validation outputs
  ─────────────────
  1.  q2d_hcast_morph_sep2.png        — Sep 2 profile (Lines 17 & 29)
  2.  q2d_hcast_awac_forcing.png      — AWAC forcing overview (Hs, Tp, SWL, angle)
  3.  q2d_hcast_hs_ss_rbr.png        — Sea-swell Hs at all 6 RBR sensors
  4.  q2d_hcast_hs_ig_rbr.png        — Infragravity Hs at all 6 RBR sensors
  5.  q2d_hcast_wsetup_rbr.png       — Wave setup η̄ model vs observed at 6 RBR sensors
  6.  q2d_hcast_runup.png             — CSHORE z_r (swash tip) vs Argus z_p90 runup elevation
  7.  q2d_hcast_shoreline_evo.png     — Shoreline change Δx_sl(t) TR1 & TR2
  8.  q2d_hcast_groundwater.png       — Modelled vs observed water table (3 HOBO sensors)
  9.  q2d_hcast_scatter_hs_ss.png    — Model-obs scatter Hs_ss (all 6 sensors)
  10. q2d_hcast_scatter_hs_ig.png    — Model-obs scatter Hs_ig (all 6 sensors)
  11. q2d_hcast_animation.gif         — Plan-form shoreline animation

Run
───
  julia --project examples/q2d_sedex2_hindcast.jl
==============================================================================#

import Pkg;
Pkg.activate(joinpath(@__DIR__, ".."), io=devnull);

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
const GW_DIR = joinpath(SEDEX_DIR, "Groundwater", "Processed Data", "MAT")
const OUTDIR = joinpath(@__DIR__, "q2d_hindcast_output")
mkpath(OUTDIR)

# ─── Geographic / coordinate constants ───────────────────────────────────────
const LINE17_X_SP_OFFSHORE = 224457.2    # X_sp at offshore end of Line 17
const LINE29_X_SP_OFFSHORE = 224433.2    # X_sp at offshore end of Line 29
const LINE17_Y_SP = 142750.0
const LINE29_Y_SP = 142950.0

# HOBO groundwater sensors (all near Y_sp≈142955, Line 29)
const GW_SENSORS = (
    (serial="10932579", x_sp=226878.157, z_surface=3.407),
    (serial="10932580", x_sp=226858.046, z_surface=3.031),
    (serial="10932581", x_sp=226908.501, z_surface=4.358),
)
const N_GW = length(GW_SENSORS)

# Groundwater initial condition and boundary condition.
# IC: initialize all nodes at mean high water (MHW) = 2.1 m NAVD88.
#     This gives a physically plausible starting point that the Boussinesq
#     solver can evolve from; avoids the cold-start reset to SWL≈0 m.
# BC: fixed WT at the landward boundary = raised to 3.0 m so that the
#     quasi-steady WT at sensor x≈1580–1631 m reproduces observed ~2.5 m NAVD88.
const GW_ETA_IC = 2.6   # initial WT everywhere (m NAVD88) — observed pre-storm mean
const GW_ETA_LANDWARD = 3.25  # fixed landward BC (m NAVD88) — tuned to match obs mean WT ~2.5m

const GW_ETA_IC = 3.5   # initial WT everywhere (m NAVD88) — observed pre-storm mean
const GW_ETA_LANDWARD = 3.7  # fixed landward BC (m NAVD88) — tuned to match obs mean WT ~2.5m

#const GW_ETA_LANDWARD = 5.0  # fixed landward BC (m NAVD88) — tuned to match obs mean WT ~2.5m

# Line 17 profile landward extension.
# The raw survey ends at x≈1631 m (z≈4.5 m), right at the GW sensor locations.
# The GW solver's landward BC is then applied at the sensor, leaving no buffer.
# Extend the profile by EXTEND_L17_M metres beyond the survey end by
# continuing at the mean backshore slope of the last EXTEND_GRAD_M metres.
const EXTEND_L17_M = 300.0  # extra landward extent to append (m)
const EXTEND_GRAD_M = 50.0   # slope estimated over this window (m)

# RBR pressure sensors (intertidal cross-shore array, near Line 29)
# All sensors sorted by x_stateplane (offshore→landward).
# site labels follow SEDEX2 sensor metadata CSV.
const RBR_SENSORS = (
    (id="77857", x_sp=226644.973, z_bed=0.000, label="77857 (NP1)"),
    (id="41404", x_sp=226664.956, z_bed=0.513, label="41404 (NP2a)"),
    (id="77858", x_sp=226664.956, z_bed=0.513, label="77858 (NP2b)"),
    (id="41405", x_sp=226685.033, z_bed=0.898, label="41405 (PVC1)"),
    (id="41406", x_sp=226705.210, z_bed=0.893, label="41406 (PVC2)"),
    (id="41407", x_sp=226725.338, z_bed=1.066, label="41407 (PVC3)"),
)
const N_RBR = length(RBR_SENSORS)

# ─── Q2D / model parameters ───────────────────────────────────────────────────
const N_TR = 2            # TR1 = Line 17, TR2 = Line 29
const DY = 200.0        # alongshore spacing (m) = Y_sp difference
const DX = 0.5          # cross-shore grid spacing (m)
const SEAWARD_DEPTH = -8.8         # clip profiles at AWAC mooring depth (mean still-water depth ≈ 8.8 m → z ≈ -8.8 m NAVD88)
const SMOOTH_WIN_M = 10.0         # Gaussian smoothing window (m)
const DT_BC_H = 0.25         # BC window width (h) = 15 min
const SNAP_EVERY = 1            # snapshot every BC window = 15 min (full resolution)

# ─── Sediment / wave-breaking parameters (calibrated) ────────────────────────
const D_FINE = 0.10e-3   # fine class (offshore)
const D_COARSE = 0.18e-3   # coarse class (beach face)
const AWAC_FILE = joinpath(SEDEX_DIR, "Raw Data", "sedex_awac_out.mat")
const EFFB = 0.010263  # bed-load efficiency
const EFFF = 0.067620  # suspended-load efficiency
const SLP = 0.006924  # suspended-load parameter
const BLP = 0.005577  # bed-load parameter
const TANPHI = 0.606017  # sediment friction angle (tan φ)
# Wave-breaking / nonlinearity (γ = GAMMA_SR_SLOPE · √(Hs/L), :steepness_sr)
const GAMMA_SR_SLOPE = 7.258598
# Velocity-skewness / asymmetry transport corrections (iasym=1, Ruessink 2012)
const FAC_SK = 1.557865  # skewness factor
const FAC_AS = 1.370968  # asymmetry factor
const ALPHA_SK = 0.437020  # crest-height skewness correction
const BIPHASE_RELAX_L = 161.9047  # biphase relaxation length (m)

# ─── Groundwater hydraulics ───────────────────────────────────────────────────
const K_GW = 2.41e-4    # hydraulic conductivity (m/s)
const NE_GW = 0.324475   # effective (drainable) porosity (-)
const D_GW = 3.0        # aquifer thickness below datum (m; fixed)

# ─── Infragravity tuning ──────────────────────────────────────────────────────
# Layer 1 (Green's-law shoaling, always active):
const KAPPA_IG = 0.14   # offshore IG/SS height ratio  — sweep-calibrated (bias zero-crossing 0.10–0.20)
const GAMMA_IG = 0.30   # depth-saturation cap H_ig/h  (↓ tighter cap in shallow water)
# Layer 2 (1D energy balance, active when ig_energy_balance=true):
const KAPPA_SOURCE_IG = 0.30   # SW-breaking → IG source coupling  (↓ reduces surf-zone IG growth)
const F_BF_IG = 0.01   # IG bottom-friction dissipation     (↑ increases IG damping)


const FAC_SK = 0.5
const FAC_AS = 0.5
const SLP = 0.01
const BLP = 0.001
const GAMMA_SR_SLOPE = 3.0
const BIPHASE_RELAX_L = 0.0



# ─── Helpers — interpolation ─────────────────────────────────────────────────
@inline function interp1_safe(xs::AbstractVector{Float64},
    ys::AbstractVector{Float64},
    xq::Float64)::Float64
    il = searchsortedlast(xs, xq)
    ir = il + 1
    il < 1 && return ys[1]
    ir > length(xs) && return ys[end]
    t = (xq - xs[il]) / (xs[ir] - xs[il])
    return ys[il] * (1 - t) + ys[ir] * t
end

function interp_profile(xp_src::Vector{Float64}, zp_src::Vector{Float64},
    x_tgt::Vector{Float64})::Vector{Float64}
    [interp1_safe(xp_src, zp_src, xq) for xq in x_tgt]
end

"""
    extend_profile_landward(xp, zp, extend_m, grad_window_m, dx) → (xp_ext, zp_ext)

Append `extend_m` metres of synthetic backshore to the profile by continuing
at the mean dz/dx computed over the last `grad_window_m` metres of the survey.
The elevation is capped at the survey maximum so the extension never exceeds
the observed dune crest.
"""
function extend_profile_landward(xp::Vector{Float64}, zp::Vector{Float64},
    extend_m::Float64, grad_window_m::Float64,
    dx::Float64=DX)
    n = length(xp)
    # Estimate backshore gradient from last grad_window_m metres
    n_grad = max(2, round(Int, grad_window_m / dx))
    i0 = max(1, n - n_grad + 1)
    dzdx = (zp[n] - zp[i0]) / (xp[n] - xp[i0])
    dzdx = clamp(dzdx, -0.10, 0.10)   # guard against noise spikes

    z_max = maximum(zp)
    x_new = collect(xp[end]+dx:dx:xp[end]+extend_m)
    z_new = Float64[min(zp[end] + dzdx * (xi - xp[end]), z_max) for xi in x_new]

    return vcat(xp, x_new), vcat(zp, z_new)
end

# ─── Profile loading ──────────────────────────────────────────────────────────
"""
    load_and_prep_profile(fname, profile_idx; ..., clip_offset_override=nothing)

Load, interpolate, smooth, and clip a bathytopo profile.

`clip_offset_override`: when provided, the profile is clipped at the nearest
grid node to this x-value (m) and that same value is subtracted as the origin,
rather than auto-detecting the seaward_depth contour.  Pass the IC clip_offset
when loading comparison survey profiles so both sit in the same geographic
reference frame and the dune/berm aligns correctly.
"""
function load_and_prep_profile(fname::String, profile_idx::Int;
    dx::Float64=DX,
    smooth_win_m=SMOOTH_WIN_M,
    seaward_depth=SEAWARD_DEPTH,
    clip_offset_override=nothing)
    morph = matread(fname)["morph"]
    xraw = vec(Float64.(morph["xz_xdata"]))   # distance: dune→offshore
    zall = Float64.(morph["xz_zdata_interp"]) # (n_profiles × n_pts)
    zraw = zall[profile_idx, :]

    # Reverse: xs=0 at offshore, increases landward
    xs_full = xraw[1] .- xraw
    zs_full = copy(zraw)

    iok = findall(!isnan, zs_full)
    isempty(iok) && error("All-NaN profile in $fname, index $profile_idx")
    xs_ok = xs_full[iok]
    zs_ok = zs_full[iok]
    xg = collect(xs_ok[1]:dx:xs_ok[end])
    zg = [interp1_safe(xs_ok, zs_ok, xi) for xi in xg]

    # Gaussian smoothing
    σ = max(smooth_win_m / dx / (2 * sqrt(2 * log(2))), 1e-3)
    hw = round(Int, 3σ)
    kernel = [exp(-0.5 * (i / σ)^2) for i in -hw:hw]
    kernel ./= sum(kernel)
    n = length(zg)
    zsm = similar(zg)
    for i in 1:n
        s = 0.0
        wt = 0.0
        for k in -hw:hw
            j = clamp(i + k, 1, n)
            s += kernel[k+hw+1] * zg[j]
            wt += kernel[k+hw+1]
        end
        zsm[i] = s / wt
    end

    # Clip: use override (IC offset) when provided so comparison profiles
    # share the same geographic x=0 as the model run.
    if clip_offset_override !== nothing
        idx_clip = argmin(abs.(xg .- clip_offset_override))
    else
        idx_clip = findfirst(z -> z >= seaward_depth, zsm)
        idx_clip === nothing && (idx_clip = 1)
    end
    clip_offset = xg[idx_clip]

    xp = xg[idx_clip:end] .- clip_offset
    zp = zsm[idx_clip:end]
    return xp, zp, clip_offset
end

# ─── AWAC forcing ────────────────────────────────────────────────────────────
function load_awac_forcing()
    wdat = matread(joinpath(SEDEX_DIR,
        "SEDEX2_Mooring_BulkWaveParameters_AWAC.mat"))["data"]
    tdat = matread(joinpath(SEDEX_DIR,
        "SEDEX2_Mooring_Tides_AWAC.mat"))["data"]

    t_matlab = vec(Float64.(wdat["time"]))
    Hs = vec(Float64.(wdat["sea_surface_wave_significant_height"]))
    Tm = vec(Float64.(wdat["sea_surface_wave_mean_period"]))
    dir_mean = vec(Float64.(wdat["sea_surface_wave_mean_direction"]))
    swl = vec(Float64.(tdat["water_level_elevation"]))

    timebc = (t_matlab .- t_matlab[1]) .* 86400.0

    function fill_nans!(v::Vector{Float64}, default::Float64)
        n = length(v)
        for i in 1:n
            isnan(v[i]) || continue
            il = 0
            for j in (i-1):-1:1
                !isnan(v[j]) && (il = j; break)
            end
            ir = 0
            for j in (i+1):n
                !isnan(v[j]) && (ir = j; break)
            end
            if il > 0 && ir > 0
                t = Float64(i - il) / Float64(ir - il)
                v[i] = v[il] * (1 - t) + v[ir] * t
            elseif il > 0
                v[i] = v[il]
            elseif ir > 0
                v[i] = v[ir]
            else
                v[i] = default
            end
        end
    end

    fill_nans!(Hs, max(0.5, mean(filter(!isnan, Hs))))
    fill_nans!(Tm, mean(filter(!isnan, Tm)))
    fill_nans!(dir_mean, 270.0)
    fill_nans!(swl, 0.0)
    clamp!(Hs, 0.0, 15.0)
    clamp!(Tm, 3.0, 25.0)
    clamp!(swl, -2.0, 4.0)

    ang_deg = 270.0 .- dir_mean
    wangbc = deg2rad.(ang_deg)
    hrmsbc = Hs ./ sqrt(2)

    # Interpolate hourly → 15-min
    dt_fine = DT_BC_H * 3600.0
    t_fine = collect(0.0:dt_fine:timebc[end])
    itf(v) = [interp1_safe(timebc, v, ti) for ti in t_fine]

    return (timebc=t_fine,
        hrmsbc=itf(hrmsbc),
        tpbc=itf(Tm),
        swlbc=itf(swl),
        wangbc=itf(wangbc),
        hs_awac=itf(Hs),
        t_matlab=t_matlab)   # keep AWAC epoch for GW alignment
end

# ─── Groundwater sensor data (HOBO, from groundwater CSV) ───────────────────
"""
    load_gw_data_csv(awac_t0_dt) → Vector of NamedTuples

Load all 3 HOBO groundwater sensors from groundwater_15min_observed.csv.
Returns one NamedTuple per sensor: serial, t_sec, wt_navd88
"""
function load_gw_data_csv(awac_t0_dt::DateTime)
    fname = joinpath(SEDEX_DIR, "Intertidal", "continuous_products",
        "groundwater_15min_observed.csv")
    df = CSV.read(fname, DataFrame)
    fmt = dateformat"yyyy-mm-ddTHH:MM:SSZ"
    sensors = NamedTuple[]
    for s in GW_SENSORS
        rows = filter(row -> !ismissing(row.sensor_id_x) &&
                                 string(row.sensor_id_x) == s.serial &&
                                 !ismissing(row.water_level_navd88_mean_m), df)
        t_sec = Float64[]
        wt_navd = Float64[]
        for row in eachrow(rows)
            try
                dt = DateTime(String(row.time_bin_end_utc), fmt)
                ts = Dates.value(dt - awac_t0_dt) / 1000.0
                push!(t_sec, ts)
                push!(wt_navd, Float64(row.water_level_navd88_mean_m))
            catch
            end
        end
        # Sort by time so all downstream callers get monotone time vectors
        ord = sortperm(t_sec)
        push!(sensors, (
            serial=s.serial,
            x_sp=s.x_sp,
            z_surface=s.z_surface,
            t_sec=t_sec[ord],
            wt_navd88=wt_navd[ord],
        ))
    end
    return sensors
end

# ─── RBR sensor wave heights (SS + IG) from 15-min continuous CSV ────────────
"""
    load_rbr_data(awac_t0_dt) → Vector of NamedTuples (one per RBR sensor)

Each tuple: id, t_sec, hs_ss, hs_ig, eta_mean (wave setup), wl_mean (total mean WL)
"""
function load_rbr_data(awac_t0_dt::DateTime)
    fname = joinpath(SEDEX_DIR, "Intertidal", "continuous_products",
        "sedex_15min_continuous.csv")
    df = CSV.read(fname, DataFrame)
    fmt = dateformat"yyyy-mm-ddTHH:MM:SSZ"
    out = NamedTuple[]
    for s in RBR_SENSORS
        rows = filter(row -> !ismissing(row.platform) &&
                                 row.platform == "rbr" &&
                                 !ismissing(row.sensor_id) &&
                                 string(row.sensor_id) == s.id, df)
        t_sec = Float64[]
        hs_ss = Float64[]
        hs_ig = Float64[]
        eta_mean = Float64[]   # wave setup (mean WL - tide)
        wl_mean = Float64[]   # total mean water level (tide + setup)
        for row in eachrow(rows)
            try
                dt = DateTime(String(row.time_bin_end_utc), fmt)
                ts = Dates.value(dt - awac_t0_dt) / 1000.0
                ss = (!ismissing(row.wave_hs_ss_m) ? Float64(row.wave_hs_ss_m) : NaN)
                ig = (!ismissing(row.wave_hs_ig_m) ? Float64(row.wave_hs_ig_m) : NaN)
                eta = (!ismissing(row.eta_mean_m) ? Float64(row.eta_mean_m) : NaN)
                wl = (!ismissing(row.water_level_navd88_mean_m) ? Float64(row.water_level_navd88_mean_m) : NaN)
                push!(t_sec, ts)
                push!(hs_ss, ss)
                push!(hs_ig, ig)
                push!(eta_mean, eta)
                push!(wl_mean, wl)
            catch
            end
        end
        # Sort by time so downstream scatter/lines see monotone time vectors
        ord = sortperm(t_sec)
        push!(out, (id=s.id, label=s.label, x_sp=s.x_sp, z_bed=s.z_bed,
            t_sec=t_sec[ord],
            hs_ss=hs_ss[ord],
            hs_ig=hs_ig[ord],
            eta_mean=eta_mean[ord],
            wl_mean=wl_mean[ord]))
    end
    return out
end

# ─── AWAC alongshore current ─────────────────────────────────────────────────
function load_awac_current(dn0::Float64, dn1::Float64, t_end_s::Float64)
    ac = matread(AWAC_FILE)
    t_dn = vec(Float64.(ac["datetime"]))
    spd = Float64.(ac["speed"])
    dir = Float64.(ac["dir"])
    V_along = spd .* cos.(dir .* (π / 180.0))
    v_da = [
        let r = V_along[i, :]
            v = r[.!isnan.(r)]
            isempty(v) ? 0.0 : mean(v)
        end
        for i in 1:size(V_along, 1)
    ]
    v_da = abs.(v_da)
    cidx = findall(τ -> dn0 <= τ <= dn1, t_dn)
    tc = (t_dn[cidx] .- dn0) .* 86400.0
    vc = v_da[cidx]
    ok = isfinite.(vc)
    tc = tc[ok]
    vc = vc[ok]
    tc[1] > 0.0 && (pushfirst!(tc, 0.0); pushfirst!(vc, vc[1]))
    tc[end] < t_end_s && (push!(tc, t_end_s); push!(vc, vc[end]))
    return tc, vc
end

# ─── Grain-size fractions ─────────────────────────────────────────────────────
function make_fractions(zp::Vector{Float64})
    lo = minimum(zp)
    hi = maximum(zp)
    W = hi > lo ? clamp.((zp .- lo) ./ (hi - lo), 0.0, 1.0) : fill(0.5, length(zp))
    return hcat(1.0 .- W, W)
end

# ─── Build CshoreBMI config ───────────────────────────────────────────────────
function make_hindcast_config(xp::Vector{Float64}, zp::Vector{Float64},
    F::NamedTuple,
    tc::Vector{Float64}, vc::Vector{Float64})
    fracs = make_fractions(zp)
    d50 = mean(D_FINE .* (1.0 .- fracs[:, 2]) .+ D_COARSE .* fracs[:, 2])
    sed = make_sediment(d50=d50,
        effb=EFFB,
        efff=EFFF,
        slp=SLP,
        blp=BLP,
        tanphi=TANPHI)
    mf = MultifractionConfig(
        grain_sizes=[D_FINE, D_COARSE],
        initial_fractions=[0.5, 0.5],
        initial_fractions_spatial=fracs,
        nlayers=3,
        layer_thickness=0.2,
        porosity=0.4,
        n_pickup_smooth=15,
        transport_formula=:original,
    )
    build_config(
        bathymetry_x=xp,
        bathymetry_z=zp,
        dx=DX,
        timebc=copy(F.timebc),
        hrmsbc=copy(F.hrmsbc),
        tpbc=copy(F.tpbc),
        swlbc=copy(F.swlbc),
        wangbc=copy(F.wangbc),
        options=OptionFlags(
            iprofl=1,   # morphodynamic
            iangle=1,   # oblique waves + longshore current
            iroll=1,   # surface roller (required for IG source coupling)
            iover=1,   # iterated overtopping
            infilt=1,   # beach-face infiltration ON
            iasym=1,   # Ruessink (2012) skewness/asymmetry
            iwcint=1,   # wave-current interaction
            icurrent=1,   # imposed alongshore current at offshore BC
            iv_transport=1,   # vmean contributes to transport
            inl_dispersion=0,  # linear dispersion (Kirby-Dalrymple nonlinear OFF)
        ),
        # ── Infragravity: Green's law shoaling + energy balance + swash aug ──
        ig=IgConfig(
            kappa_ig=KAPPA_IG,
            gamma_ig=GAMMA_IG,
            ig_energy_balance=true,
            kappa_source=KAPPA_SOURCE_IG,
            f_bf_ig=F_BF_IG,
            ig_swash_active=true,
            ustd_ig_in_transport=true,
        ),
        # ── Boussinesq beach groundwater model ───────────────────────────────
        # Seaward BC: ocean SWL + wave setup (auto in step_groundwater!).
        # Landward BC: fixed WT at dune / profile end.
        # GW IC: pre-seeded (see below) to equilibrium linear profile so the
        # cold-start check (all zero → reset to SWL) is bypassed.
        groundwater=GroundwaterConfig(
            K=K_GW,
            ne=NE_GW,
            D=D_GW,
            gw_eta_landward=GW_ETA_IC,  # fixed landward Dirichlet BC (m NAVD88)
            gw_eta_initial=GW_ETA_LANDWARD,  # fixed landward Dirichlet BC (m NAVD88)
        ),
        sediment=sed,
        multifraction=mf,
        friction=0.015,
        gamma_method=:steepness_sr,
        gamma_sr_slope=GAMMA_SR_SLOPE,
        breaker_delay=0.0,
        facSK=FAC_SK,
        facAS=FAC_AS,
        alpha_sk=ALPHA_SK,
        biphase_relax_L=BIPHASE_RELAX_L,
        current=CurrentInput(time=copy(tc), vbc=copy(vc)),
    )
end

# ─── State accessors ──────────────────────────────────────────────────────────
function shoreline_x(m::CshoreBMI)::Float64
    jsl = m.state.jswl[1]
    jsl >= 2 && return m.state.xb[jsl]
    for j in 1:m.state.jmax[1]
        m.state.zb[j, 1] >= 0.0 && return m.state.xb[j]
    end
    return m.state.xb[m.state.jmax[1]]
end

function hrms_at_x(m::CshoreBMI, x_target::Float64)::Float64
    nn = m.state.jmax[1]
    nn < 1 && return 0.0
    j = argmin(abs.(m.state.xb[1:nn] .- x_target))
    return m.state.hrms[j, 1]
end

function hrms_ig_at_x(m::CshoreBMI, x_target::Float64)::Float64
    nn = m.state.jmax[1]
    nn < 1 && return 0.0
    j = argmin(abs.(m.state.xb[1:nn] .- x_target))
    return m.state.hrms_ig[j]
end

function r2_estimate(m::CshoreBMI)::Float64
    # Return the bed elevation at the maximum swash extent node jdry.
    # wetdry! sets jdry as the landward limit of the swash band (where swash
    # wave height → 0), so zb[jdry] includes both mean wave setup AND the
    # wave-driven swash excursion — more comparable to Argus z_p90 than zr
    # (which is only the outer wave-energy cutoff at the mean setup level).
    nn = m.state.jmax[1]
    nn < 2 && return 0.0
    jdry = clamp(m.state.jdry, 1, nn)
    return m.state.zb[jdry, 1]
end

function gw_eta_at_x(m::CshoreBMI, x_target::Float64)::Float64
    nn = m.state.jmax[1]
    nn < 1 && return NaN
    j = argmin(abs.(m.state.xb[1:nn] .- x_target))
    return m.state.gw_eta[j, 1]
end

function wsetup_at_x(m::CshoreBMI, x_target::Float64)::Float64
    nn = m.state.jmax[1]
    nn < 1 && return NaN
    j = argmin(abs.(m.state.xb[1:nn] .- x_target))
    return m.state.wsetup[j]
end

# ─── ──────────────────────────────────────────────────────────────────────────
#                              MAIN SIMULATION
# ─── ──────────────────────────────────────────────────────────────────────────
println("="^70)
println("  Q2D SEDEX2 Hindcast — Oysterville WA, 3 Aug – 13 Sep 2016")
println("  TR1 = Line 17  |  TR2 = Line 29  |  IG + Groundwater active")
println("="^70)

# ── 1. Load AWAC forcing ──────────────────────────────────────────────────────
println("\n[1/5]  Loading AWAC forcing …")
F = load_awac_forcing()
tc, vc = load_awac_current(F.t_matlab[1], F.t_matlab[end], F.timebc[end])
N_BC = length(F.timebc)
N_STEPS = N_BC - 1
t_end_days = round(F.timebc[end] / 86400; digits=1)
println("       $(N_BC) 15-min BC windows  ($(t_end_days) days)")
println("       Hs: $(round(minimum(F.hs_awac),digits=2))–$(round(maximum(F.hs_awac),digits=2)) m " *
        "(mean $(round(mean(F.hs_awac),digits=2)) m)")
println("       Wave angle: $(round(minimum(rad2deg.(F.wangbc)),digits=1))–" *
        "$(round(maximum(rad2deg.(F.wangbc)),digits=1))°  " *
        "(mean $(round(mean(rad2deg.(F.wangbc)),digits=1))°)")
println("       SWL: $(round(minimum(F.swlbc),digits=2))–$(round(maximum(F.swlbc),digits=2)) m NAVD88")

# ── 2. Load profiles ──────────────────────────────────────────────────────────
println("\n[2/5]  Loading profiles (Aug 3 initial condition, index 2) …")
const IC_IDX = 2
const SEP2_IDX = 32

xp17_raw, zp17_raw, xclip17 = load_and_prep_profile(
    joinpath(SEDEX_DIR, "SEDEX_Line17_bathytopo_time_interp.mat"), IC_IDX)
xp29, zp29, xclip29 = load_and_prep_profile(
    joinpath(SEDEX_DIR, "SEDEX_Line29_bathytopo_time_interp.mat"), IC_IDX)

# Extend Line 17 landward so the GW solver's landward BC is well beyond
# the sensor array (sensors at x≈1580–1631 m; raw survey ends at x≈1631 m).
xp17, zp17 = extend_profile_landward(xp17_raw, zp17_raw, EXTEND_L17_M, EXTEND_GRAD_M)

println("       Line 17 raw: $(length(xp17_raw)) nodes  x∈[0,$(round(xp17_raw[end];digits=0))]m  z_max=$(round(maximum(zp17_raw);digits=1))m")
println("       Line 17 ext: $(length(xp17)) nodes  x∈[0,$(round(xp17[end];digits=0))]m  " *
        "z∈[$(round(minimum(zp17);digits=1)),$(round(maximum(zp17);digits=1))]m  " *
        "(clip=$(round(xclip17;digits=0))m  +$(round(Int,EXTEND_L17_M))m ext)")
println("       Line 29: $(length(xp29)) nodes  x∈[0,$(round(xp29[end];digits=0))]m  " *
        "z∈[$(round(minimum(zp29);digits=1)),$(round(maximum(zp29);digits=1))]m  " *
        "(clip=$(round(xclip29;digits=0))m)")

y_pos = [0.0, DY]   # relative alongshore positions (m)

# Sensor CSHORE x positions (clipped frame, Line 29 = TR2)
rbr_x_cshore = Float64[(s.x_sp - LINE29_X_SP_OFFSHORE) - xclip29 for s in RBR_SENSORS]
gw_x_cshore = Float64[(s.x_sp - LINE29_X_SP_OFFSHORE) - xclip29 for s in GW_SENSORS]

println("       RBR sensors (TR2 CSHORE frame):")
for (k, s) in enumerate(RBR_SENSORS)
    @printf("         %-18s  x_cshore = %6.0f m  z_bed = %.3f m NAVD88\n",
        s.label, rbr_x_cshore[k], s.z_bed)
end
println("       GW sensors (TR2 CSHORE frame):")
for (k, s) in enumerate(GW_SENSORS)
    @printf("         Sensor %s → x_cshore = %6.0f m  z_surf = %.3f m\n",
        s.serial, gw_x_cshore[k], s.z_surface)
end

# ── 3. Build CshoreBMI instances ─────────────────────────────────────────────
println("\n[3/5]  Building 2 CshoreBMI instances …")
transects = CshoreBMI[]
for (lbl, xp_i, zp_i) in [("TR1/Line17", xp17, zp17), ("TR2/Line29", xp29, zp29)]
    cfg = make_hindcast_config(xp_i, zp_i, F, tc, vc)
    push!(transects, CshoreBMI(cfg))
    println("       $(lbl): $(length(xp_i)) nodes  (DX=$(DX)m, IG+GW active)")
end

mean_ang = mean(F.wangbc)
grid = TransectGrid(
    transects, y_pos;
    angle_mode=WaveAngleShoreline,
    wave_angle_0=mean_ang,
    lsbc=LongshoreBoundary(),
)

xsl0 = [shoreline_x(m) for m in transects]
@printf("       TR1 initial shoreline: %.1f m\n", xsl0[1])
@printf("       TR2 initial shoreline: %.1f m\n", xsl0[2])

# ── 3b. Pre-seed groundwater initial condition ────────────────────────────────
# The Boussinesq solver checks if gw_eta == 0 everywhere and, if so,
# initializes it to ≈ tidal SWL (0 m NAVD88).  We pre-seed all nodes to
# GW_ETA_IC (observed pre-storm mean = 2.5 m NAVD88) so this check is bypassed
# and the model starts from a physically realistic water-table elevation.
println("       Pre-seeding GW initial condition → $(GW_ETA_IC) m NAVD88 (MHW) everywhere …")
for (i, m) in enumerate(transects)
    jm = m.state.jmax[1]
    m.state.gw_eta[1:jm, 1] .= GW_ETA_IC
    @printf("         TR%d: %d nodes set to %.2f m NAVD88  (landward BC = %.2f m)\n",
        i, jm, GW_ETA_IC, GW_ETA_LANDWARD)
end

# ── 4. Snapshot setup ─────────────────────────────────────────────────────────
T_SEP2_S = 30 * 86400.0
I_SEP2 = min(round(Int, T_SEP2_S / (DT_BC_H * 3600.0)), N_STEPS)

snaps_at = sort(unique(vcat(0,
    collect(SNAP_EVERY:SNAP_EVERY:N_STEPS),
    I_SEP2,
    N_STEPS)))
N_SNAP = length(snaps_at)
snap_idx = Dict(s => i for (i, s) in enumerate(snaps_at))

println("\n       Snapshots: every $(SNAP_EVERY) windows ($(SNAP_EVERY*DT_BC_H)h) " *
        "+ Sep2 (i=$(I_SEP2)) + final → $(N_SNAP) total")

# Storage
xsl_hist = Matrix{Float64}(undef, N_TR, N_SNAP)
hrms_rbr = Matrix{Float64}(undef, N_RBR, N_SNAP)   # SS Hrms at each RBR
hrms_ig_rbr = Matrix{Float64}(undef, N_RBR, N_SNAP)   # IG Hrms at each RBR
wsetup_rbr = Matrix{Float64}(undef, N_RBR, N_SNAP)   # wave setup at each RBR
r2_tr2 = Vector{Float64}(undef, N_SNAP)
gw_hist = Matrix{Float64}(undef, N_GW, N_SNAP)   # modelled WT (3 HOBO sensors)
t_hist = Vector{Float64}(undef, N_SNAP)

zb_sep2 = Vector{Vector{Float64}}(undef, N_TR)
xb_sep2 = Vector{Vector{Float64}}(undef, N_TR)

function record!(itime)
    si = snap_idx[itime]
    for i in 1:N_TR
        xsl_hist[i, si] = shoreline_x(transects[i])
    end
    m2 = transects[2]   # TR2 = Line 29 (site of all sensors)
    xmax2 = m2.state.xb[m2.state.jmax[1]]

    # RBR array: SS Hrms, IG Hrms, wave setup
    for k in 1:N_RBR
        xr = clamp(rbr_x_cshore[k], 0.0, xmax2)
        hrms_rbr[k, si] = hrms_at_x(m2, xr)
        hrms_ig_rbr[k, si] = hrms_ig_at_x(m2, xr)
        wsetup_rbr[k, si] = wsetup_at_x(m2, xr)
    end

    # Runup proxy (shoreline elevation)
    r2_tr2[si] = r2_estimate(m2)

    # Groundwater table at each HOBO sensor position
    for k in 1:N_GW
        x_gw = clamp(gw_x_cshore[k], 0.0, xmax2)
        gw_hist[k, si] = gw_eta_at_x(m2, x_gw)
    end

    t_hist[si] = itime == 0 ? 0.0 : F.timebc[itime+1]
end

record!(0)

# ── 5. Run simulation ─────────────────────────────────────────────────────────
println("\n[4/5]  Running $(N_STEPS) BC windows (DT=$(DT_BC_H)h) …")
t_wall0 = time()

for itime in 1:N_STEPS
    step_transect_grid!(grid, itime)

    if itime == I_SEP2
        for i in 1:N_TR
            jm = transects[i].state.jmax[1]
            zb_sep2[i] = copy(transects[i].state.zb[1:jm, 1])
            xb_sep2[i] = copy(transects[i].state.xb[1:jm])
        end
        println("\n       Sep 2 profiles captured (t = " *
                "$(round(F.timebc[I_SEP2+1]/86400;digits=1)) days)")
    end

    itime ∈ snaps_at && record!(itime)

    if itime % (SNAP_EVERY * 4) == 0
        pct = round(100 * itime / N_STEPS; digits=1)
        td = round(F.timebc[itime+1] / 86400; digits=1)
        θd = round(rad2deg(F.wangbc[min(itime + 1, N_BC)]); digits=1)
        print("\r       $(pct)%  day=$(td)d  θ=$(θd)°")
    end
end

elapsed = round(time() - t_wall0; digits=1)
println("\n       Done ($(elapsed) s).  $(N_SNAP) snapshots captured.")

# ─── Checkpoint ───────────────────────────────────────────────────────────────
const CHECKPOINT_FILE = joinpath(OUTDIR, "q2d_hcast_checkpoint.jls")
let ck = Dict{String,Any}(
        "xsl_hist" => xsl_hist,
        "xsl0" => xsl0,
        "hrms_rbr" => hrms_rbr,
        "hrms_ig_rbr" => hrms_ig_rbr,
        "wsetup_rbr" => wsetup_rbr,
        "r2_tr2" => r2_tr2,
        "gw_hist" => gw_hist,
        "t_hist" => t_hist,
        "y_pos" => y_pos,
        "xb_sep2" => xb_sep2,
        "zb_sep2" => zb_sep2,
        "xp17" => xp17, "zp17" => zp17,
        "xp29" => xp29, "zp29" => zp29,
        "xclip17" => xclip17, "xclip29" => xclip29,
        "rbr_x_cshore" => rbr_x_cshore,
        "gw_x_cshore" => gw_x_cshore,
        "awac_timebc" => F.timebc,
        "awac_hs" => F.hs_awac,
        "awac_wangbc" => F.wangbc,
    )
    open(CHECKPOINT_FILE, "w") do io
        serialize(io, ck)
    end
    println("Checkpoint saved → $CHECKPOINT_FILE")
end

# ─── Post-process ─────────────────────────────────────────────────────────────
dxsl_raw = xsl_hist .- xsl0
dxsl = -dxsl_raw      # +ve = seaward (accretion)
t_day = t_hist ./ 86400.0

println("\nFinal shoreline change [+ve = seaward]:")
@printf("  TR1 (Line 17, y=0 m):    Δx_sl = %+.2f m\n", dxsl[1, end])
@printf("  TR2 (Line 29, y=200 m):  Δx_sl = %+.2f m\n", dxsl[2, end])

# ─── Load validation data ─────────────────────────────────────────────────────
println("\n[5/5]  Loading validation data …")

# AWAC epoch (UTC) for time alignment
const AWAC_T0_DT = DateTime(2016, 8, 3, 0, 18, 5)

# ── Sep 2 survey profiles ─────────────────────────────────────────────────────
xp17_sep2, zp17_sep2, _ = load_and_prep_profile(
    joinpath(SEDEX_DIR, "SEDEX_Line17_bathytopo_time_interp.mat"), SEP2_IDX;
    clip_offset_override=xclip17)
xp29_sep2, zp29_sep2, _ = load_and_prep_profile(
    joinpath(SEDEX_DIR, "SEDEX_Line29_bathytopo_time_interp.mat"), SEP2_IDX;
    clip_offset_override=xclip29)
println("       Sep 2 survey profiles loaded (Lines 17 & 29, index $(SEP2_IDX))")

# ── Groundwater sensor data (HOBO via CSV) ────────────────────────────────────
println("       Loading HOBO groundwater sensors …")
gw_sensors = load_gw_data_csv(AWAC_T0_DT)
for (k, s) in enumerate(gw_sensors)
    valid = count(!isnan, s.wt_navd88)
    t0d = isempty(s.t_sec) ? NaN : round(s.t_sec[1] / 86400; digits=2)
    t1d = isempty(s.t_sec) ? NaN : round(s.t_sec[end] / 86400; digits=2)
    @printf("         Sensor %s  x_cshore=%4.0fm  %d records  t∈[%.1f,%.1f]d\n",
        s.serial, gw_x_cshore[k], valid, t0d, t1d)
end

# ── RBR cross-shore array (SS + IG Hs) ───────────────────────────────────────
println("       Loading RBR wave data …")
rbr_obs = load_rbr_data(AWAC_T0_DT)
for (k, s) in enumerate(rbr_obs)
    n_ss = count(!isnan, s.hs_ss)
    n_ig = count(!isnan, s.hs_ig)
    @printf("         %-18s  %d Hs_ss records  %d Hs_ig records\n",
        s.label, n_ss, n_ig)
end

# ── Argus runup ───────────────────────────────────────────────────────────────
runup_t_sec = Float64[]
runup_rp90 = Float64[]
try
    df = CSV.read(
        joinpath(SEDEX_DIR, "Intertidal", "continuous_products",
            "sedex_15min_continuous.csv"), DataFrame)
    df_ru = filter(row -> !ismissing(row.platform) &&
                              row.platform == "runup" &&
                              !ismissing(row.runup_z_p90_m), df)
    fmt = dateformat"yyyy-mm-ddTHH:MM:SSZ"
    for row in eachrow(df_ru)
        try
            dt = DateTime(String(row.time_bin_end_utc), fmt)
            t_s = Dates.value(dt - AWAC_T0_DT) / 1000.0
            push!(runup_t_sec, t_s)
            push!(runup_rp90, Float64(row.runup_z_p90_m))
        catch
        end
    end
    println("       Argus runup: $(length(runup_rp90)) records")
catch e
    println("       WARNING: Runup load failed — $e")
end

# ─── Skill metrics ────────────────────────────────────────────────────────────
function skill_score(z_ini, z_obs, z_mod)
    valid = .!isnan.(z_obs) .& .!isnan.(z_mod)
    sum(valid) < 3 && return (bss=NaN, rmse=NaN, r=NaN)
    err = z_mod[valid] .- z_obs[valid]
    base = z_ini[valid] .- z_obs[valid]
    rmse = sqrt(mean(err .^ 2))
    bss = 1.0 - sum(err .^ 2) / max(sum(base .^ 2), 1e-12)
    r = cor(z_mod[valid], z_obs[valid])
    return (bss=bss, rmse=rmse, r=r)
end

println("\n─── Morphology Skill (Sep 2) ─────────────────────────────────────────")
sk17 = (bss=NaN, rmse=NaN, r=NaN)
sk29 = (bss=NaN, rmse=NaN, r=NaN)

if isassigned(zb_sep2, 1)
    xmod = xb_sep2[1]
    zmod = zb_sep2[1]
    zini = interp_profile(xp17, zp17, xmod)
    zobs = interp_profile(xp17_sep2, zp17_sep2, xmod)
    sk17 = skill_score(zini, zobs, zmod)
    @printf("  Line 17 (TR1)  RMSE = %.3f m   BSS = %+.3f   r = %+.3f\n",
        sk17.rmse, sk17.bss, sk17.r)
else
    println("  Line 17: Sep 2 profiles not captured (check I_SEP2=$I_SEP2)")
end

if isassigned(zb_sep2, 2)
    xmod = xb_sep2[2]
    zmod = zb_sep2[2]
    zini = interp_profile(xp29, zp29, xmod)
    zobs = interp_profile(xp29_sep2, zp29_sep2, xmod)
    sk29 = skill_score(zini, zobs, zmod)
    @printf("  Line 29 (TR2)  RMSE = %.3f m   BSS = %+.3f   r = %+.3f\n",
        sk29.rmse, sk29.bss, sk29.r)
else
    println("  Line 29: Sep 2 profiles not captured (check I_SEP2=$I_SEP2)")
end

# ─── Figure 1: Sep 2 profile comparison ──────────────────────────────────────
println("\nSaving figures …")
fig_morph = Figure(size=(1300, 560), fontsize=13)
for (panel, tr_i, xp_obs, zp_obs, xp_ini, zp_ini, lname, sk) in [
    (1, 1, xp17_sep2, zp17_sep2, xp17, zp17, "Line 17 — TR1", sk17),
    (2, 2, xp29_sep2, zp29_sep2, xp29, zp29, "Line 29 — TR2", sk29)]
    ax = Axis(fig_morph[1, panel];
        xlabel="Cross-shore x (m)",
        ylabel="Elevation (m NAVD88)",
        title="$lname — Model vs Survey (Sep 2)")
    x_mod = isassigned(xb_sep2, tr_i) ? xb_sep2[tr_i] : xp_ini
    z_mod = isassigned(zb_sep2, tr_i) ? zb_sep2[tr_i] : zp_ini
    z_ini = interp_profile(xp_ini, zp_ini, x_mod)
    band!(ax, x_mod, fill(-12.0, length(x_mod)), min.(z_ini, 0.0);
        color=(:lightblue, 0.25))
    hlines!(ax, [0.0]; color=(:steelblue, 0.4), linestyle=:dash, linewidth=1)
    lines!(ax, xp_ini, zp_ini; color=(:gray40, 0.75), linestyle=:dash,
        linewidth=1.5, label="Initial (Aug 3)")
    lines!(ax, xp_obs, zp_obs; color=:black, linewidth=2.0, label="Observed (Sep 2)")
    lines!(ax, x_mod, z_mod; color=:crimson, linewidth=2.2, label="Model (Sep 2)")
    txt = isnan(sk.bss) ? "No skill data" :
          @sprintf("RMSE=%.3fm  BSS=%+.3f  r=%+.3f", sk.rmse, sk.bss, sk.r)
    text!(ax, x_mod[end] * 0.97, maximum(z_ini) - 0.4;
        text=txt, align=(:right, :top), fontsize=11, color=:gray30)
    axislegend(ax; position=:lt, framevisible=true, framecolor=:gray80, fontsize=10)
    ylims!(ax, -10.5, maximum(z_ini) + 1.0)
end
save(joinpath(OUTDIR, "q2d_hcast_morph_sep2.png"), fig_morph; px_per_unit=2)
println("  → q2d_hcast_morph_sep2.png")

# ─── Figure 2a: RBR cross-shore array — Sea-swell Hs ────────────────────────
# 6 panels (2 rows × 3 cols), one per sensor, offshore → landward.
function make_rbr_figure(title_str::String, mod_data, obs_getter,
    mod_color, obs_color, ylabel_str)
    fig = Figure(size=(1400, 700), fontsize=12)
    Label(fig[0, :], title_str; fontsize=14, font=:bold, halign=:center)
    for k in 1:N_RBR
        s = RBR_SENSORS[k]
        obs = rbr_obs[k]
        row_k = div(k - 1, 3) + 1
        col_k = mod(k - 1, 3) + 1
        ax = Axis(fig[row_k, col_k];
            xlabel=row_k == 2 ? "Days from 3 Aug 2016" : "",
            ylabel=col_k == 1 ? ylabel_str : "",
            title="$(s.label)  x≈$(round(Int, rbr_x_cshore[k]))m  z_bed=$(s.z_bed)m")

        # Model
        lines!(ax, t_day, mod_data[k, :] .* sqrt(2);
            color=mod_color, linewidth=1.8, label="Model")

        # Observed — sort by time so connected lines (if any) are monotone
        if !isempty(obs.t_sec)
            hs_obs = obs_getter(obs)
            mask = .!isnan.(hs_obs)
            if any(mask)
                ord = sortperm(obs.t_sec[mask])
                t_obs_d = obs.t_sec[mask][ord] ./ 86400.0
                scatter!(ax, t_obs_d, hs_obs[mask][ord];
                    color=(obs_color, 0.75), markersize=4, label="Observed")
            end
        end

        hlines!(ax, [0.0]; color=(:gray60, 0.4), linewidth=0.8)
        xlims!(ax, 0.0, t_end_days)
        k == 1 && axislegend(ax; position=:lt, framevisible=true,
            framecolor=:gray80, fontsize=10)
    end
    return fig
end

fig_hs_ss = make_rbr_figure(
    "RBR Cross-Shore Array — Sea-Swell Hs  |  TR2 = Line 29",
    hrms_rbr,
    obs -> obs.hs_ss,
    :crimson, :steelblue, "Hs_ss (m)")
save(joinpath(OUTDIR, "q2d_hcast_hs_ss_rbr.png"), fig_hs_ss; px_per_unit=2)
println("  → q2d_hcast_hs_ss_rbr.png")

# ─── Figure 2b: RBR cross-shore array — Infragravity Hs ──────────────────────
fig_hs_ig = make_rbr_figure(
    "RBR Cross-Shore Array — Infragravity Hs  |  TR2 = Line 29",
    hrms_ig_rbr,
    obs -> obs.hs_ig,
    :darkorange, :teal, "Hs_ig (m)")
save(joinpath(OUTDIR, "q2d_hcast_hs_ig_rbr.png"), fig_hs_ig; px_per_unit=2)
println("  → q2d_hcast_hs_ig_rbr.png")

# ─── Figure 3: Argus runup ────────────────────────────────────────────────────
fig_ru = Figure(size=(1100, 460), fontsize=13)
ax_ru = Axis(fig_ru[1, 1];
    xlabel="Days from 3 Aug 2016",
    ylabel="Runup elevation (m NAVD88)",
    title="Runup elevation: CSHORE z_r (swash tip) vs Argus z_p90 (TR2 = Line 29)")
lines!(ax_ru, t_day, r2_tr2;
    color=:crimson, linewidth=2.0, label="Model z_r (runup tip, TR2)")
if !isempty(runup_rp90)
    scatter!(ax_ru, runup_t_sec ./ 86400, runup_rp90;
        color=:steelblue, markersize=5, label="Observed z_p90 (Argus)")
end
hlines!(ax_ru, [0.0]; color=(:gray50, 0.4), linestyle=:dot, linewidth=1)
axislegend(ax_ru; position=:lt, framevisible=true, framecolor=:gray80)
xlims!(ax_ru, 0.0, t_end_days)
save(joinpath(OUTDIR, "q2d_hcast_runup.png"), fig_ru; px_per_unit=2)
println("  → q2d_hcast_runup.png")

# ─── Figure 4: Shoreline evolution — TR1 & TR2 ───────────────────────────────
fig_sl = Figure(size=(1100, 460), fontsize=13)
ax_sl2 = Axis(fig_sl[1, 1];
    xlabel="Days from 3 Aug 2016",
    ylabel="Shoreline change Δx_sl (m)  [+ve = seaward]",
    title="Shoreline evolution — Lines 17 (TR1) & 29 (TR2)")
lines!(ax_sl2, t_day, dxsl[1, :];
    color=:royalblue, linewidth=2.2, label="TR1 — Line 17")
lines!(ax_sl2, t_day, dxsl[2, :];
    color=:firebrick, linewidth=2.2, label="TR2 — Line 29")
hlines!(ax_sl2, [0.0]; color=(:gray50, 0.5), linestyle=:dash, linewidth=1)
# Mark Sep 2
vlines!(ax_sl2, [30.0]; color=(:black, 0.5), linestyle=:dot, linewidth=1.5)
text!(ax_sl2, 30.2, minimum(dxsl) * 0.9; text="Sep 2", fontsize=10, color=:gray30)
axislegend(ax_sl2; position=:lt, framevisible=true, framecolor=:gray80)
xlims!(ax_sl2, 0.0, t_end_days)
save(joinpath(OUTDIR, "q2d_hcast_shoreline_evo.png"), fig_sl; px_per_unit=2)
println("  → q2d_hcast_shoreline_evo.png")

# ─── Figure 5: Groundwater comparison ────────────────────────────────────────
# Each panel: modelled gw_eta vs observed water_level_navd88_mean_m (HOBO CSV).
# Note: tidal penetration scale L = sqrt(α·T/π) ≈ 12 m (α=K·D/ne=0.01 m²/s,
# T_M2=44640 s); sensors at x≈1580–1630 m from shore → no tidal oscillation
# expected.  Compare mean levels and storm-scale trends only.
println("Building groundwater figure …")

# Optional: compute 24-h running mean for observations to suppress tidal noise
function running_mean(t::Vector{Float64}, v::Vector{Float64}, window_s::Float64)
    out = fill(NaN, length(t))
    for i in eachindex(t)
        mask = abs.(t .- t[i]) .<= window_s / 2.0
        vals = v[mask]
        ok = .!isnan.(vals)
        any(ok) && (out[i] = mean(vals[ok]))
    end
    return out
end

fig_gw = Figure(size=(1200, 760), fontsize=13)
gw_colors = [:royalblue, :darkorange, :seagreen]

for k in 1:N_GW
    ax_gw = Axis(fig_gw[k, 1];
        xlabel=k == N_GW ? "Days from 3 Aug 2016" : "",
        ylabel="Water table (m NAVD88)",
        title="HOBO $(GW_SENSORS[k].serial)  " *
              "x≈$(round(Int,gw_x_cshore[k]))m  " *
              "z_surf=$(GW_SENSORS[k].z_surface)m")

    # Model
    lines!(ax_gw, t_day, gw_hist[k, :];
        color=:crimson, linewidth=2.0, label="Model GW table (TR2)")

    # Observed: 24-h running mean line only.
    # The raw 15-min data has ~96 pts/day with tidal oscillations (±0.05 m at
    # 12.4h period); plotted as a scatter it forms an unreadable dense blob that
    # visually appears chaotic even though the data is perfectly sorted.
    # The 24-h smoothed mean cleanly captures the storm-scale WT signal.
    s = gw_sensors[k]
    if !isempty(s.t_sec)
        ord_all = sortperm(s.t_sec)
        t_all_s = s.t_sec[ord_all]
        wt_all = s.wt_navd88[ord_all]

        in_win = (t_all_s .>= 0.0) .& (t_all_s .<= F.timebc[end])
        t_obs = t_all_s[in_win] ./ 86400.0   # days; monotone
        wt_obs = wt_all[in_win]

        if any(.!isnan.(wt_obs))
            # 24-h running mean — one clean line, tidal noise removed
            wt_24h = running_mean(t_all_s[in_win], wt_obs, 86400.0)
            lines!(ax_gw, t_obs, wt_24h;
                color=gw_colors[k], linewidth=2.2, label="Observed (24-h mean)")
        end
    end

    # Ground surface reference
    hlines!(ax_gw, [GW_SENSORS[k].z_surface]; color=(:gray40, 0.6), linestyle=:dot,
        linewidth=1.5, label="Ground surface")
    # MSL
    hlines!(ax_gw, [0.0]; color=(:steelblue, 0.3), linestyle=:dash, linewidth=1)

    axislegend(ax_gw; position=:lt, framevisible=true, framecolor=:gray80, fontsize=10)
    xlims!(ax_gw, 0.0, t_end_days)
    # y limits: span both obs and model so neither is clipped off-panel
    mod_vals = filter(!isnan, gw_hist[k, :])
    obs_valid = !isempty(s.t_sec) ? filter(!isnan, s.wt_navd88) : Float64[]
    ylo_obs = isempty(obs_valid) ? -0.5 : minimum(obs_valid) - 0.3
    ylo_mod = isempty(mod_vals) ? -0.5 : minimum(mod_vals) - 0.3
    ylo = min(ylo_obs, ylo_mod)
    ylims!(ax_gw, ylo, GW_SENSORS[k].z_surface + 0.5)
end

Label(fig_gw[0, 1],
    "Groundwater Table: CSHORE Boussinesq Model vs HOBO Sensors (TR2 = Line 29)\n" *
    "(GW IC = $(GW_ETA_IC) m MHW everywhere; landward BC = $(GW_ETA_LANDWARD) m; " *
    "tidal oscillations not expected at sensor distance ≈1600 m)";
    fontsize=13, font=:bold, halign=:center)
save(joinpath(OUTDIR, "q2d_hcast_groundwater.png"), fig_gw; px_per_unit=2)
println("  → q2d_hcast_groundwater.png")

# ─── Figure 6a: AWAC offshore forcing overview ───────────────────────────────
println("Building AWAC forcing overview figure …")
let t_d = F.timebc ./ 86400.0
    fig_awac = Figure(size=(1300, 800), fontsize=12)
    Label(fig_awac[0, :],
        "Offshore Forcing — AWAC Mooring  |  SEDEX2 Oysterville WA  |  Aug–Sep 2016";
        fontsize=14, font=:bold, halign=:center)

    ax1 = Axis(fig_awac[1, 1]; ylabel="Hs (m)", title="Significant wave height",
        xticklabelsvisible=false)
    lines!(ax1, t_d, F.hs_awac; color=:steelblue, linewidth=1.5)
    ylims!(ax1, 0.0, nothing)
    xlims!(ax1, 0.0, t_end_days)

    ax2 = Axis(fig_awac[2, 1]; ylabel="Tp (s)", title="Peak period",
        xticklabelsvisible=false)
    lines!(ax2, t_d, F.tpbc; color=:darkorange, linewidth=1.5)
    xlims!(ax2, 0.0, t_end_days)

    ax3 = Axis(fig_awac[3, 1]; ylabel="SWL (m NAVD88)", title="Tidal water level",
        xticklabelsvisible=false)
    lines!(ax3, t_d, F.swlbc; color=:teal, linewidth=1.0)
    hlines!(ax3, [0.0]; color=(:gray50, 0.4), linestyle=:dash, linewidth=1)
    xlims!(ax3, 0.0, t_end_days)

    ax4 = Axis(fig_awac[4, 1]; ylabel="Wave angle (°)", xlabel="Days from 3 Aug 2016",
        title="Wave angle (+ = northward longshore transport)")
    lines!(ax4, t_d, rad2deg.(F.wangbc); color=:purple, linewidth=1.2)
    hlines!(ax4, [0.0]; color=(:gray50, 0.4), linestyle=:dash, linewidth=1)
    xlims!(ax4, 0.0, t_end_days)

    rowgap!(fig_awac.layout, 6)
    save(joinpath(OUTDIR, "q2d_hcast_awac_forcing.png"), fig_awac; px_per_unit=2)
    println("  → q2d_hcast_awac_forcing.png")
end

# ─── Figure 6b: Wave setup at RBR sensors ────────────────────────────────────
# Model: wsetup_rbr (wave setup η̄)
# Observed: eta_mean_m (15-min bins) from RBR CSV
println("Building wave setup comparison figure …")
fig_setup = make_rbr_figure(
    "Wave Setup η̄ at RBR Array  |  TR2 = Line 29",
    wsetup_rbr,
    obs -> obs.eta_mean,
    :firebrick, :royalblue, "η̄ (m)")
save(joinpath(OUTDIR, "q2d_hcast_wsetup_rbr.png"), fig_setup; px_per_unit=2)
println("  → q2d_hcast_wsetup_rbr.png")

# ─── Figure 6c: Model-obs scatter (Hs_ss & Hs_ig) ────────────────────────────
# Interpolate model snapshot time series to observation timestamps, then scatter.
println("Building model-obs scatter figures …")

function interp1_model(t_mod::Vector{Float64}, v_mod::Vector{Float64},
    t_obs::Float64)::Float64
    length(t_mod) < 2 && return NaN
    i = searchsortedfirst(t_mod, t_obs)
    i <= 1 && return v_mod[1]
    i > length(t_mod) && return v_mod[end]
    α = (t_obs - t_mod[i-1]) / (t_mod[i] - t_mod[i-1])
    return v_mod[i-1] * (1 - α) + v_mod[i] * α
end

function make_scatter_figure(title_str::String, mod_ts, obs_getter,
    xlabel_str::String, ylabel_str::String,
    mod_color, obs_color)
    fig = Figure(size=(1400, 700), fontsize=12)
    Label(fig[0, :], title_str; fontsize=14, font=:bold, halign=:center)
    all_mod = Float64[]
    all_obs = Float64[]
    for k in 1:N_RBR
        s = RBR_SENSORS[k]
        obs = rbr_obs[k]
        row_k = div(k - 1, 3) + 1
        col_k = mod(k - 1, 3) + 1
        ax = Axis(fig[row_k, col_k];
            xlabel=row_k == 2 ? "Model $(xlabel_str)" : "",
            ylabel=col_k == 1 ? "Observed $(ylabel_str)" : "",
            title="$(s.label)  x≈$(round(Int, rbr_x_cshore[k]))m  z=$(s.z_bed)m",
            aspect=1)
        hs_obs = obs_getter(obs)
        if !isempty(obs.t_sec)
            mask = .!isnan.(hs_obs)
            if any(mask)
                t_ok = obs.t_sec[mask]
                v_obs = hs_obs[mask]
                # Interpolate model snapshot series to each observation time
                v_mod = [interp1_model(t_hist, mod_ts[k, :], ti) for ti in t_ok]
                ok2 = .!isnan.(v_mod) .& (v_mod .>= 0)
                if any(ok2)
                    scatter!(ax, v_mod[ok2], v_obs[ok2];
                        color=(mod_color, 0.35), markersize=4, label="")
                    # 1:1 line over data range
                    vmax = max(maximum(v_mod[ok2]), maximum(v_obs[ok2])) * 1.05
                    lines!(ax, [0.0, vmax], [0.0, vmax];
                        color=:black, linewidth=1.5, linestyle=:dash, label="1:1")
                    # Linear regression
                    m_ok = v_mod[ok2]
                    o_ok = v_obs[ok2]
                    mx = mean(m_ok)
                    ox = mean(o_ok)
                    b = sum((m_ok .- mx) .* (o_ok .- ox)) / sum((m_ok .- mx) .^ 2)
                    a = ox - b * mx
                    r = cor(m_ok, o_ok)
                    rmse_k = sqrt(mean((m_ok .- o_ok) .^ 2))
                    text!(ax, vmax * 0.05, vmax * 0.88;
                        text=@sprintf("r=%.2f  RMSE=%.3f m", r, rmse_k),
                        fontsize=9, color=:gray20)
                    append!(all_mod, m_ok)
                    append!(all_obs, o_ok)
                    xlims!(ax, 0.0, vmax)
                    ylims!(ax, 0.0, vmax)
                end
            end
        end
        k == 1 && axislegend(ax; position=:lt, framevisible=true,
            framecolor=:gray80, fontsize=9)
    end
    # Overall skill in title
    if !isempty(all_mod)
        r_all = cor(all_mod, all_obs)
        rmse_all = sqrt(mean((all_mod .- all_obs) .^ 2))
        bias_all = mean(all_mod .- all_obs)
        Label(fig[3, :],
            @sprintf("All sensors: r=%.3f  RMSE=%.3f m  bias=%+.3f m",
                r_all, rmse_all, bias_all);
            fontsize=11, halign=:center)
    end
    return fig
end

fig_scatter_ss = make_scatter_figure(
    "Model vs Observed Hs_ss — Sea-Swell  |  TR2 = Line 29",
    hrms_rbr .* sqrt(2),   # convert Hrms → Hs
    obs -> obs.hs_ss,
    "Hs_ss (m)", "Hs_ss (m)", :crimson, :steelblue)
save(joinpath(OUTDIR, "q2d_hcast_scatter_hs_ss.png"), fig_scatter_ss; px_per_unit=2)
println("  → q2d_hcast_scatter_hs_ss.png")

fig_scatter_ig = make_scatter_figure(
    "Model vs Observed Hs_ig — Infragravity  |  TR2 = Line 29",
    hrms_ig_rbr .* sqrt(2),
    obs -> obs.hs_ig,
    "Hs_ig (m)", "Hs_ig (m)", :darkorange, :teal)
save(joinpath(OUTDIR, "q2d_hcast_scatter_hs_ig.png"), fig_scatter_ig; px_per_unit=2)
println("  → q2d_hcast_scatter_hs_ig.png")

# ─── Figure 7: Plan-form animation ───────────────────────────────────────────
println("Building animation …")
fig_anim = Figure(size=(1200, 500), fontsize=13)

ax_sl = Axis(fig_anim[1, 1];
    xlabel="Alongshore y (m)",
    ylabel="Shoreline x_sl (m)",
    title="Plan-form shoreline  [SEDEX2 Q2D hindcast]")

ax_ang = Axis(fig_anim[1, 2];
    xlabel="Days from 3 Aug 2016",
    ylabel="Wave angle θ (°)",
    title="Offshore wave angle (AWAC)")

lines!(ax_sl, y_pos, xsl0; color=(:gray40, 0.65), linestyle=:dash,
    linewidth=1.5, label="Initial (Aug 3)")

xsl_obs = Observable(xsl_hist[:, 1])
lines!(ax_sl, y_pos, xsl_obs; color=:crimson, linewidth=3.0, label="Model")
scatter!(ax_sl, y_pos, xsl_obs; color=:crimson, markersize=14)
axislegend(ax_sl; position=:lt, framevisible=true, framecolor=:gray80)
xlims!(ax_sl, y_pos[1] - 20, y_pos[end] + 20)
ylims!(ax_sl, minimum(xsl0) - 25, maximum(xsl0) + 35)

t_awac_day = F.timebc ./ 86400.0
ang_deg_all = rad2deg.(F.wangbc)
lines!(ax_ang, t_awac_day, ang_deg_all; color=:steelblue, linewidth=1.2)
hlines!(ax_ang, [0.0]; color=(:gray50, 0.5), linestyle=:dash, linewidth=1)
time_marker_x = Observable(0.0f0)
time_marker_y = Observable(Float32(ang_deg_all[1]))
scatter!(ax_ang, time_marker_x, time_marker_y; color=:crimson, markersize=12)
xlims!(ax_ang, 0.0, t_end_days)

txt_lbl = Label(fig_anim[2, :], "t = 0.0 days";
    halign=:center, fontsize=14, font=:bold)

gif_path = joinpath(OUTDIR, "q2d_hcast_animation.gif")
record(fig_anim, gif_path, 1:N_SNAP; framerate=8) do si
    xsl_obs[] = xsl_hist[:, si]
    t_s = t_hist[si]
    t_d = t_s / 86400.0
    bc_i = clamp(round(Int, t_s / (DT_BC_H * 3600.0)) + 1, 1, N_BC)
    θ_d = rad2deg(F.wangbc[bc_i])
    time_marker_x[] = Float32(t_d)
    time_marker_y[] = Float32(θ_d)
    txt_lbl.text[] = @sprintf(
        "t = %.1f days  |  θ = %+.1f°  |  ΔxTR1=%+.1fm  ΔxTR2=%+.1fm",
        t_d, θ_d, dxsl[1, si], dxsl[2, si])
end
println("  → q2d_hcast_animation.gif")

# ─── Summary ──────────────────────────────────────────────────────────────────
println("\n" * "="^70)
println("  Q2D SEDEX2 hindcast complete.  Wall time: $(elapsed) s")
println("  Physics: IG (energy balance + swash aug) + Boussinesq GW + infilt")
println("  GW IC:   $(GW_ETA_IC) m NAVD88 (MHW) everywhere; landward BC = $(GW_ETA_LANDWARD) m")
println("  Outputs in: $OUTDIR")
println("  Files:")
for f in ["q2d_hcast_morph_sep2.png",
    "q2d_hcast_awac_forcing.png",
    "q2d_hcast_hs_ss_rbr.png",
    "q2d_hcast_hs_ig_rbr.png",
    "q2d_hcast_wsetup_rbr.png",
    "q2d_hcast_runup.png",
    "q2d_hcast_shoreline_evo.png",
    "q2d_hcast_groundwater.png",
    "q2d_hcast_scatter_hs_ss.png",
    "q2d_hcast_scatter_hs_ig.png",
    "q2d_hcast_animation.gif",
    "q2d_hcast_checkpoint.jls"]
    println("    $f")
end
println("="^70)

println("""
Notes / next steps
──────────────────
 • GW IC: all nodes pre-seeded to $(GW_ETA_IC) m NAVD88 (MHW) before first step.
   Compare 24-h smoothed observations vs model in q2d_hcast_groundwater.png.
   If model mean too low → increase K (faster equilibration) or D (larger transmissivity).
   If mean too high → decrease GW_ETA_LANDWARD.
   Tidal oscillations are NOT expected at sensor distance ~1600 m from shore
   (tidal penetration scale L ≈ 27 m for K=5e-3, D=3, ne=0.30).
 • IG physics: kappa_ig=0.35, gamma_ig=0.30, energy balance + swash active.
   Compare model Hs_ig vs observed at each RBR sensor.
   Increasing kappa_ig boosts offshore IG input; gamma_ig controls saturation.
 • Morphology: SLP=0.025, BLP=0.008 — tune against Sep 2 BSS for both lines.
 • RBR cross-shore array ($(N_RBR) sensors, x≈$(round(Int,minimum(rbr_x_cshore)))–$(round(Int,maximum(rbr_x_cshore))) m from offshore):
   sensors closer to shore are intermittently submerged; NaN periods = dry.
""")
