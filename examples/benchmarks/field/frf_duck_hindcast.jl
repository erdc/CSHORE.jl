#==============================================================================
frf_duck_hindcast.jl — Multi-year cross-shore hindcast at FRF Duck NC,
                       driven by ERDC THREDDS observations.

Builds a survey-to-survey hindcast of cross-shore profile evolution along
the alongshore line yFRF ≈ 960 m, using:

  * 8m-array directional wave gauge   (Hs, Tp, mean direction)
  * NOAA Duck Pier tide gauge          (water level NAVD88)
  * FRF derived wind product           (10-m wind speed and direction)
  * Survey transects                   (cross-shore beach profiles, ~monthly)

For each pair of consecutive surveys at y ≈ 960:
  1. Build a CSHORE grid by interpolating survey N onto a uniform 2 m grid,
     extrapolating offshore to the 8m-array depth.
  2. Slice the hourly forcing series to the inter-survey window.
  3. Run CSHORE forward; save the model profile at the time of survey N+1.
  4. Compute skill (RMSE, BSS) of model-vs-observation at survey N+1.
  5. Reset bathymetry to survey N+1 and continue (so per-segment skill is
     not contaminated by accumulated drift from earlier segments).

WINDOWS
-------
* `sandyduck` (default): 1996-09 → 2002-12, ~6 yr, no major nourishment.
* `dunex`              : 2019-01 → 2021-12, ~3 yr, modern instrumentation
                         (note: post Town-of-Duck 2017 nourishment — verify
                         that fill did not extend onto the FRF property).

Set via `WINDOW=sandyduck|dunex|test julia …`. Cap segments via
`MAX_SEGMENTS=N` (default 0 = run all).

OUTPUTS
-------
`examples/benchmarks/output/frf_duck_<window>/`:
  - `forcing_waves.csv`, `forcing_waterlevel.csv`, `forcing_wind.csv`
  - `surveys.csv`               one row per survey: date, # points, ȳ
  - `grain_distribution_seg1.csv` per-node target D50 + 6-class fractions
  - `intermediate_profiles.nc`  observed-init + observed-final + modelled-final
                                z(x) for each segment
  - `skill_summary.csv`         per-segment RMSE / BSS / Δvolume
  - `forcing_overview.png`      Hs/SWL/wind time-series with survey markers
  - `profile_evolution.png`     overlay of all observed profiles
  - `skill_timeline.png`        RMSE through the hindcast

CITATION
--------
* Birkemeier et al. (1985, 1997). Field Research Facility, Duck NC.
* Long & Oltman-Shay (1991), Plant et al. (2002). 8m-array.
* Larson & Kraus (1989). CSHORE physics basis.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Dates, Statistics
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              CurrentInput,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
using DataFrames
using SpecialFunctions: erf
import CSV
import NCDatasets
const CM = CSHORE.CairoMakie

include(joinpath(@__DIR__, "frf_thredds.jl"))

# ------------------------------------------------------------------
# Configuration
# ------------------------------------------------------------------
const WINDOW = lowercase(get(ENV, "WINDOW", "sandyduck"))

const WINDOW_BOUNDS = Dict(
    "sandyduck" => (DateTime(1996, 9, 1),  DateTime(2002,12,31, 23,59)),
    "dunex"     => (DateTime(2019, 1, 1),  DateTime(2021,12,31, 23,59)),
    # 2020 sub-window of DUNEX overlapping sig940-300 currents coverage —
    # the only window where USE_CURRENTS=true actually provides V data.
    "dunex2020" => (DateTime(2020, 4, 1),  DateTime(2021, 1,31, 23,59)),
    # Short window for smoke-tests / CI. ~5 surveys in this range.
    "test"      => (DateTime(1996, 8, 1),  DateTime(1996,12,31, 23,59)),
)

haskey(WINDOW_BOUNDS, WINDOW) ||
    error("Unknown WINDOW=$(WINDOW). Set WINDOW=sandyduck or WINDOW=dunex.")
const T_START, T_END = WINDOW_BOUNDS[WINDOW]

const Y_TARGET     = 960.0    # alongshore profile line (m, FRF coords)
const Y_TOL        = 10.0
const DX           = 2.0      # CSHORE uniform cross-shore spacing (m)
const FRICTION     = 0.003    # f_b² for sandy beach
const OFFSHORE_Z   = -8.0     # bathymetry extrapolation depth (matches 8m-array)
const MAX_SEGMENTS = parse(Int, get(ENV, "MAX_SEGMENTS", "0"))  # 0 = all

# MODE controls how the model is anchored to the survey record:
#   "reset"      — survey-to-survey re-initialisation (default; per-segment skill).
#                  Each segment starts from the OBSERVED bathymetry of survey N
#                  and is compared at the time of survey N+1.
#   "continuous" — single uninterrupted run. Bathymetry initialised from
#                  survey 1; all forcing concatenated to the end of the
#                  window; snapshots taken at every later survey date and
#                  compared to obs WITHOUT resetting state. Shows accumulated
#                  drift — much more demanding skill test.
const MODE = lowercase(get(ENV, "MODE", "reset"))
MODE in ("reset", "continuous") ||
    error("Unknown MODE=$MODE; use 'reset' or 'continuous'.")

# USE_CURRENTS: when "true", route measured alongshore current (V) from a
# Signature ADCP into CSHORE via ICURRENT=1 (`CurrentInput`). The model
# back-solves the alongshore surface gradient that produces the observed V,
# tightening the constraint on the longshore-momentum balance and therefore
# on the longshore sediment transport.
#
# COVERAGE: only the FRF sig940-300 station (xFRF=300, y=940) overlaps the
# DUNEX window (2020-2021 portion). For SandyDuck (1996-2002) no current
# measurements are available on this THREDDS, so USE_CURRENTS=true is a
# no-op there (the fetcher will warn and return empty).
const USE_CURRENTS    = lowercase(get(ENV, "USE_CURRENTS", "false")) == "true"
const CURRENT_STATION = get(ENV, "CURRENT_STATION", "sig940-300")

# ---- Cross-shore grain-size distribution (FRF observation-driven) -----------
#
# 6 log-spaced grain-size classes spanning 0.10–0.50 mm in steps of 0.5 phi.
# Class i has D50_i = 0.5 * 2^(-phi_i) mm. The per-node initial composition
# (`initial_fractions_spatial`) is built from a log-normal grain-size PDF
# centred on the elevation-dependent target D50 below, with σ_φ = 0.5
# (well-sorted Duck NC beach sand, typical of Stauble & Cialone 1996).
#
# Target D50 versus elevation (NAVD88):
#   z ≤ -8 m   →  0.15 mm   (8m-array offshore boundary)
#   z =  +1 m  →  0.35 mm   (upper beach / berm)
#   z ≥ +5 m   →  0.30 mm   (dune)
# Linear interpolation in z between break-points.
# Phi-clean classes (φ = -log2(D_mm), 0.5 φ apart): φ = 3.5, 3.0, 2.5, 2.0, 1.5, 1.0
const GRAIN_CLASSES_MM = [0.088, 0.125, 0.177, 0.250, 0.354, 0.500]
const SIGMA_PHI        = 0.5
const D50_BREAKPOINTS  = [(-8.0, 0.15), (1.0, 0.35), (5.0, 0.30)]
const REPRESENTATIVE_D50_MM = 0.25   # used by SedimentConfig (single-value fields)

const CACHE   = joinpath(@__DIR__, "data", "frf_duck")

# New physics flags (env-var controlled; 0 = off/default, 1 = on)
const ISKEW_SPATIAL      = parse(Int, get(ENV, "ISKEW_SPATIAL",      "0"))
const IFRICTION_SPATIAL  = parse(Int, get(ENV, "IFRICTION_SPATIAL",  "0"))
# Friction regime parameters (used when IFRICTION_SPATIAL=1)
const F_MIN          = parse(Float64, get(ENV, "F_MIN",          string(FRICTION)))
const F_SHEET        = parse(Float64, get(ENV, "F_SHEET",        "0.015"))
const THETA_SHEET    = parse(Float64, get(ENV, "THETA_SHEET",    "1.0"))
const F_RIPPLE_EXP   = parse(Float64, get(ENV, "F_RIPPLE_EXP",  "0.5"))
const UR_SK_REF      = parse(Float64, get(ENV, "UR_SK_REF",      "0.20"))
const FACSK          = parse(Float64, get(ENV, "FACSK",           "1.0"))
# Wave breaking parameters (gamma controls breaker index)
const GAMMA_METHOD   = Symbol(get(ENV, "GAMMA_METHOD",   "constant"))
const GAMMA          = parse(Float64, get(ENV, "GAMMA",            "0.78"))

const _CURR_TAG = USE_CURRENTS ?
    "_currents" * (CURRENT_STATION == "sig940-300" ? "" : "_$(replace(CURRENT_STATION,"-"=>""))") :
    ""
const _GAMMA_TAG = (GAMMA_METHOD == :constant && GAMMA != 0.78) ?
    "_gamma$(replace(string(round(GAMMA;digits=2)),"."=>"p"))" :
    (GAMMA_METHOD == :ruessink2003 ? "_gammaRuessink" : "")
const _OUT_SUFFIX = (MODE == "reset" ? "" : "_$(MODE)") *
                    _CURR_TAG *
                    (ISKEW_SPATIAL  == 1 ? "_skewspatial" : "") *
                    (IFRICTION_SPATIAL == 1 ? "_fricspatial" : "") *
                    (FACSK != 1.0 ? "_facSK$(replace(string(round(FACSK;digits=2)),"."=>"p"))" : "") *
                    _GAMMA_TAG
const OUTROOT = joinpath(@__DIR__, "..", "output",
                          "frf_duck_$(WINDOW)$(_OUT_SUFFIX)")
mkpath(OUTROOT)

println("=" ^ 72)
println("FRF Duck multidecadal hindcast — window=$(WINDOW)")
println("Time range:    $T_START → $T_END")
println("Profile line:  yFRF = $Y_TARGET ± $Y_TOL m")
println("Output dir:    $OUTROOT")
println("Physics:       facSK=$(FACSK)  iskew_spatial=$(ISKEW_SPATIAL) (ur_sk_ref=$(UR_SK_REF))")
println("               ifriction_spatial=$(IFRICTION_SPATIAL) (f_min=$(F_MIN) f_sheet=$(F_SHEET) θ_sheet=$(THETA_SHEET) exp=$(F_RIPPLE_EXP))")
println("               gamma_method=$(GAMMA_METHOD)  gamma=$(GAMMA)")
println("=" ^ 72)

# ------------------------------------------------------------------
# 1. Fetch observations (cached after first run)
# ------------------------------------------------------------------
println("\n[1/5] Fetching observations …")
@time waves = fetch_waves_8m(T_START, T_END; cache_dir=CACHE)
@time wlts  = fetch_waterlevel(T_START, T_END; cache_dir=CACHE)
@time wind  = fetch_winds(T_START, T_END; cache_dir=CACHE)
@time surveys = fetch_surveys(T_START, T_END;
                              ytarget=Y_TARGET, ytol=Y_TOL, cache_dir=CACHE)
currents = if USE_CURRENTS
    @time df = fetch_currents(T_START, T_END;
                              station=CURRENT_STATION, cache_dir=CACHE)
    df
else
    DataFrame(time = DateTime[], V_alongshore = Float64[],
              U_crossshore = Float64[], speed = Float64[])
end
have_currents = USE_CURRENTS && nrow(currents) >= 6

@printf("  waves:    %d hourly records\n",   nrow(waves))
@printf("  wl:       %d records (%s cadence ~6 min)\n", nrow(wlts), nrow(wlts) > 0 ? "" : "no")
@printf("  wind:     %d records\n",          nrow(wind))
@printf("  surveys:  %d cross-shore profiles\n", length(surveys))
USE_CURRENTS && @printf("  currents: %d records from %s (icurrent=%s)\n",
                        nrow(currents), CURRENT_STATION,
                        have_currents ? "ON" : "OFF (no usable data)")
length(surveys) < 2 && error("Need at least 2 surveys to build a hindcast — got $(length(surveys)).")

# ------------------------------------------------------------------
# 2. Save digested forcing & survey index for reference
# ------------------------------------------------------------------
println("\n[2/5] Writing digested forcing tables to $OUTROOT …")
CSV.write(joinpath(OUTROOT, "forcing_waves.csv"), waves)
CSV.write(joinpath(OUTROOT, "forcing_waterlevel.csv"), wlts)
CSV.write(joinpath(OUTROOT, "forcing_wind.csv"), wind)
nrow(currents) > 0 && CSV.write(joinpath(OUTROOT, "forcing_currents.csv"), currents)
CSV.write(joinpath(OUTROOT, "surveys.csv"),
    DataFrame(date = [s.date for s in surveys],
              survey_num = [s.survey_num for s in surveys],
              n_points = [length(s.x_frf) for s in surveys],
              y_mean   = [s.y_mean for s in surveys],
              x_min    = [minimum(s.x_frf) for s in surveys],
              x_max    = [maximum(s.x_frf) for s in surveys],
              z_min    = [minimum(s.z) for s in surveys],
              z_max    = [maximum(s.z) for s in surveys]))

# ------------------------------------------------------------------
# 3. Helpers — interpolation, grid building, forcing slicing
# ------------------------------------------------------------------
function linear_interp(xp::AbstractVector, yp::AbstractVector, xi::Real)
    xi <= xp[1]   && return yp[1]
    xi >= xp[end] && return yp[end]
    i = searchsortedlast(xp, xi)
    i = clamp(i, 1, length(xp)-1)
    w = (xi - xp[i]) / (xp[i+1] - xp[i])
    return (1-w)*yp[i] + w*yp[i+1]
end

"""
    build_profile_grid(survey, dx, offshore_z) → (x_cshore, z_cshore, xfrf_ref)

Resample a survey onto a uniform `dx` grid spanning the survey extent,
then linearly extrapolate the OFFSHORE end (largest `xFRF`) out to depth
`offshore_z` using the local slope of the deepest 30 m of survey points.

Returns coordinates in CSHORE convention: `x_cshore` is monotonically
increasing with `x_cshore[1] = 0` at the OFFSHORE-MOST node (CSHORE's `j=1`
seaward boundary; see `src/physics/hydro.jl:140`) and `x_cshore[end]` at
the LANDWARD-MOST survey point. `xfrf_ref` is the reference xFRF that maps
between the two systems: `xFRF = xfrf_ref − x_cshore`.

The shoreward end is left where the survey ended (typically dune toe or
beyond — surveys cover the upper beach).
"""
function build_profile_grid(s::Survey; dx::Float64=DX, offshore_z::Float64=OFFSHORE_Z)
    xs, zs = s.x_frf, s.z
    # Slope from the deepest (largest x) 30 m of survey
    deep_mask = xs .>= (xs[end] - 30.0)
    if count(deep_mask) >= 3
        x_deep = xs[deep_mask]; z_deep = zs[deep_mask]
        slope = (z_deep[end] - z_deep[1]) / (x_deep[end] - x_deep[1])
    else
        slope = -0.01  # fallback gentle slope
    end
    slope >= 0 && (slope = -0.01)  # safety: must descend offshore
    x_off = xs[end] + (offshore_z - zs[end]) / slope
    x_off = max(x_off, xs[end] + 5*dx)

    # Build the FRF-coord version (xFRF increases seaward)
    x_frf_full = collect(xs[1] : dx : x_off)
    z_frf_full = similar(x_frf_full)
    @inbounds for i in eachindex(x_frf_full)
        if x_frf_full[i] <= xs[end]
            z_frf_full[i] = linear_interp(xs, zs, x_frf_full[i])
        else
            z_frf_full[i] = zs[end] + slope * (x_frf_full[i] - xs[end])
        end
    end
    # Convert to CSHORE convention: offshore at j=1, x increasing landward
    xfrf_ref  = x_frf_full[end]                  # offshore-most xFRF
    x_cshore  = xfrf_ref .- reverse(x_frf_full)  # 0 at offshore, increases landward
    z_cshore  = reverse(z_frf_full)              # offshore z at index 1, dune at end
    return x_cshore, z_cshore, xfrf_ref
end

"""
    target_d50_mm(z) → Float64

Cross-shore D50 (mm) target as a piecewise-linear function of elevation z
(m NAVD88), using `D50_BREAKPOINTS`. Outside the breakpoint range the
nearest endpoint is held constant.
"""
function target_d50_mm(z::Real)
    bp = D50_BREAKPOINTS
    z <= bp[1][1]   && return bp[1][2]
    z >= bp[end][1] && return bp[end][2]
    for k in 1:length(bp)-1
        z0, d0 = bp[k]
        z1, d1 = bp[k+1]
        if z <= z1
            f = (z - z0) / (z1 - z0)
            return d0 + f * (d1 - d0)
        end
    end
    return bp[end][2]
end

"""
    build_spatial_fractions(z_nodes, classes_mm; sigma_phi) → Matrix (np, nf)

Build per-node initial-fraction matrix consistent with `target_d50_mm(z)` at
each cross-shore node. For each node we place a log-normal grain-size PDF
(in φ-units) centred on -log2(D50_target) with width `sigma_phi`, then
integrate that PDF across each class' φ-window to get the class fraction.
Rows are renormalised to sum exactly to 1.
"""
function build_spatial_fractions(z_nodes::AbstractVector, classes_mm::Vector{Float64};
                                 sigma_phi::Float64=0.5)
    nf = length(classes_mm)
    np = length(z_nodes)
    phi = -log2.(classes_mm)             # φ centre per class
    order = sortperm(phi)                # ascending φ ↔ descending D
    phi_sorted = phi[order]
    # Class boundaries: midpoints in φ; outer edges extended by half-step
    edges = Vector{Float64}(undef, nf+1)
    edges[1]   = phi_sorted[1] - 0.5*(phi_sorted[2] - phi_sorted[1])
    edges[end] = phi_sorted[end] + 0.5*(phi_sorted[end] - phi_sorted[end-1])
    for k in 2:nf
        edges[k] = 0.5 * (phi_sorted[k-1] + phi_sorted[k])
    end
    # Standard normal CDF via erf
    Φ(x) = 0.5 * (1 + erf(x / sqrt(2)))
    fracs = zeros(np, nf)
    for i in 1:np
        mu = -log2(target_d50_mm(z_nodes[i]))
        for k_sorted in 1:nf
            lo = (edges[k_sorted]   - mu) / sigma_phi
            hi = (edges[k_sorted+1] - mu) / sigma_phi
            f_k = Φ(hi) - Φ(lo)
            fracs[i, order[k_sorted]] = f_k
        end
        s = sum(view(fracs, i, :))
        if s > 0
            fracs[i, :] ./= s
        end
    end
    return fracs
end

"""
    build_current_input(t0, timebc, currents_df) → Union{Nothing, CurrentInput}

Build a `CurrentInput` (alongshore-V boundary forcing) on the segment's
`timebc` grid. Returns `nothing` if `currents_df` doesn't actually cover
the segment (so callers can skip wiring ICURRENT=1).

`currents_df` must have columns `:time::DateTime` and `:V_alongshore` (m/s,
+y = alongshore-north). `timebc` is the hourly grid in seconds-from-t0.
"""
function build_current_input(t0::DateTime, timebc::Vector{Float64},
                             df::DataFrame)
    nrow(df) >= 6 || return nothing
    # Segment must overlap the currents-data extent
    df_t0 = first(df.time); df_t1 = last(df.time)
    seg_t1 = t0 + Second(round(Int, timebc[end]))
    (df_t1 < t0 || df_t0 > seg_t1) && return nothing
    # Resample V onto timebc seconds-from-t0
    tsec_src = datetime2unix.(df.time) .- datetime2unix(t0)
    v_src = Float64.(df.V_alongshore)
    v_grid = [linear_interp(tsec_src, v_src, t) for t in timebc]
    # Forward + backward fill any out-of-range NaNs
    last_good = NaN
    for i in eachindex(v_grid)
        if isnan(v_grid[i]); v_grid[i] = last_good
        else                 last_good = v_grid[i]
        end
    end
    last_good = NaN
    for i in length(v_grid):-1:1
        if isnan(v_grid[i]); v_grid[i] = last_good
        else                 last_good = v_grid[i]
        end
    end
    # Replace any residual NaN with 0 (no current rather than crash)
    replace!(x -> isnan(x) ? 0.0 : x, v_grid)
    return CurrentInput(time = copy(timebc), vbc = v_grid)
end

"""
    slice_forcing(t0, t1, df, t_col=:time)

Subset `df` to rows with time in [t0, t1].
"""
slice_forcing(t0::DateTime, t1::DateTime, df::DataFrame; t_col::Symbol=:time) =
    df[(df[!, t_col] .>= t0) .& (df[!, t_col] .<= t1), :]

"""
    resample_hourly(t0, t1, df, value_cols) → DataFrame

Interpolate `df` (assumed sorted by :time) onto an hourly grid spanning
[t0, t1] for each column in `value_cols`. Forward-fills NaN gaps.
"""
function resample_hourly(t0::DateTime, t1::DateTime, df::DataFrame,
                         value_cols::Vector{Symbol})
    t_grid = collect(t0:Hour(1):t1)
    out = DataFrame(time = t_grid)
    if isempty(df)
        for c in value_cols
            out[!, c] = fill(NaN, length(t_grid))
        end
        return out
    end
    t_unix_src = datetime2unix.(df.time)
    t_unix_dst = datetime2unix.(t_grid)
    for c in value_cols
        v_src = Float64.(df[!, c])
        v_dst = [linear_interp(t_unix_src, v_src, t) for t in t_unix_dst]
        # Forward-fill leading + interior NaN gaps; backward-fill trailing.
        # The downstream driver also replaces any residual NaN with sane
        # defaults, so this just minimises spurious zero patches.
        last_good = NaN
        @inbounds for i in eachindex(v_dst)
            if isnan(v_dst[i]); v_dst[i] = last_good
            else                last_good = v_dst[i]
            end
        end
        last_good = NaN
        @inbounds for i in length(v_dst):-1:1
            if isnan(v_dst[i]); v_dst[i] = last_good
            else                last_good = v_dst[i]
            end
        end
        out[!, c] = v_dst
    end
    return out
end

# ------------------------------------------------------------------
# 4. Survey-to-survey hindcast loop
# ------------------------------------------------------------------
println("\n[3/5] Running hindcast — MODE=$MODE …")
n_segments_total = length(surveys) - 1
n_segments = MAX_SEGMENTS == 0 ? n_segments_total : min(MAX_SEGMENTS, n_segments_total)
@printf("  %d total survey-to-survey segments available\n", n_segments_total)

# Storage
seg_records = NamedTuple[]
profile_obs_initial = Vector{Vector{Float64}}()
profile_obs_final   = Vector{Vector{Float64}}()
profile_mod_final   = Vector{Vector{Float64}}()
profile_x_grids     = Vector{Vector{Float64}}()
profile_segment_id  = Int[]

t_run0 = time()

# ============================================================================
# Branch: MODE == "continuous"
#
# One CSHORE run from survey 1 forward through all forcing. Snapshots taken
# at each subsequent survey date and compared to obs WITHOUT resetting bed.
# Per-checkpoint skill is therefore an accumulated-drift measure, not a
# segment-by-segment skill.
# ============================================================================
if MODE == "continuous"
let
    s1 = surveys[1]
    sLast = surveys[end]

    # Single grid covering survey 1 + offshore extrapolation
    x_grid, z0, xfrf_ref = build_profile_grid(s1; dx=DX, offshore_z=OFFSHORE_Z)

    # Hourly forcing for the whole window
    t0_full, t1_full = s1.date, sLast.date
    fwave_h = resample_hourly(t0_full, t1_full,
                              slice_forcing(t0_full, t1_full, waves),
                              [:Hs, :Tp, :dir_landward])
    fwl_h   = resample_hourly(t0_full, t1_full,
                              slice_forcing(t0_full, t1_full, wlts),
                              [:swl_navd88])

    nbc = nrow(fwave_h)
    timebc = collect(0.0 : 3600.0 : (nbc-1) * 3600.0)
    Hrms_bc = Float64.(fwave_h.Hs) ./ sqrt(2.0)
    Tp_bc   = Float64.(fwave_h.Tp)
    ang_bc  = Float64.(fwave_h.dir_landward)
    swl_bc  = Float64.(fwl_h.swl_navd88)
    replace!(x -> isnan(x) ? 0.05 : x, Hrms_bc)
    replace!(x -> isnan(x) ? 6.0  : x, Tp_bc)
    replace!(x -> isnan(x) ? 0.0  : x, ang_bc)
    replace!(x -> isnan(x) ? 0.0  : x, swl_bc)

    @printf("  continuous run: %d hourly BC windows  (%.1f years)\n",
            nbc, (nbc-1)/8766)

    # Multifraction sediment (cross-shore D50 distribution, same as reset mode)
    grain_sizes_m = GRAIN_CLASSES_MM .* 1e-3
    fracs_spatial = build_spatial_fractions(z0, GRAIN_CLASSES_MM; sigma_phi=SIGMA_PHI)
    mf = MultifractionConfig(
        grain_sizes = grain_sizes_m,
        nlayers = 3,
        layer_thickness = 0.3,
        porosity = 0.4,
        initial_fractions = fill(1.0/length(grain_sizes_m), length(grain_sizes_m)),
        initial_fractions_spatial = fracs_spatial,
    )
    ci = have_currents ? build_current_input(t0_full, timebc, currents) : nothing
    cfg = build_config(
        dx = DX,
        bathymetry_x = x_grid,
        bathymetry_z = copy(z0),
        friction = FRICTION,
        timebc = timebc,
        tpbc = Tp_bc,
        hrmsbc = Hrms_bc,
        swlbc = swl_bc,
        wangbc = ang_bc,
        options = OptionFlags(
            iprofl = 1,
            iangle = maximum(abs, ang_bc) > 1.0 ? 1 : 0,
            iover  = 1,
            iasym  = 1,
            iroll  = 1,
            icurrent          = ci === nothing ? 0 : 1,
            iskew_spatial     = ISKEW_SPATIAL,
            ifriction_spatial = IFRICTION_SPATIAL,
        ),
        current = ci,
        sediment = make_sediment(d50 = REPRESENTATIVE_D50_MM*1e-3, sporo=0.4),
        multifraction = mf,
        rcrest = maximum(z0),
        facSK = FACSK,
        ur_sk_ref    = UR_SK_REF,
        f_min        = F_MIN,
        f_sheet      = F_SHEET,
        theta_sheet  = THETA_SHEET,
        f_ripple_exp = F_RIPPLE_EXP,
        gamma        = GAMMA,
        gamma_method = GAMMA_METHOD,
        max_dzb_per_step = 0.05,
    )
    ci !== nothing && @printf("  ICURRENT=1: V boundary forcing from %s (%d hourly steps)\n",
                              CURRENT_STATION, length(ci.vbc))

    # Diagnostic: same first-segment grain CSV
    let
        diag = DataFrame(
            x_cshore = x_grid,
            xFRF     = xfrf_ref .- x_grid,
            z_navd88 = z0,
            target_D50_mm = target_d50_mm.(z0),
        )
        for (k, dmm) in enumerate(GRAIN_CLASSES_MM)
            diag[!, Symbol("frac_$(round(dmm; digits=3))mm")] = fracs_spatial[:, k]
        end
        CSV.write(joinpath(OUTROOT, "grain_distribution_seg1.csv"), diag)
    end

    state = initialize_state(cfg)
    apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    # Pre-compute the BC-window index closest to each subsequent survey date.
    # checkpoint_itimes[k] = index such that timebc[i] crosses surveys[k+1].date
    checkpoint_itimes = Int[]
    checkpoint_surveys = Survey[]
    for s in surveys[2:end]
        s_secs = datetime2unix(s.date) - datetime2unix(t0_full)
        i_check = clamp(round(Int, s_secs / 3600) + 1, 2, nbc)
        push!(checkpoint_itimes, i_check)
        push!(checkpoint_surveys, s)
    end
    checkpoint_set = Set(checkpoint_itimes)
    checkpoint_lookup = Dict(it => k for (k, it) in enumerate(checkpoint_itimes))

    # NOTE: we DO NOT push an "initial snapshot" — survey 1's bathymetry is
    # already preserved in segment 1's z_obs_initial column, so adding it
    # separately would create a mismatch with skill_df. Plot scripts that
    # need the initial state should read profile_obs_initial[1].

    # Time-step
    last_print = time()
    for itime in 1:(nbc - 1)
        try
            step_bc_window!(state, cfg, itime)
        catch err
            @warn "  continuous: CSHORE crashed at itime=$itime ($err) — aborting"
            break
        end
        if (itime + 1) in checkpoint_set
            k = checkpoint_lookup[itime + 1]
            sCheck = checkpoint_surveys[k]

            jm = state.jmax[1]
            x_mod_cshore = state.xb[1:jm]
            z_mod        = copy(state.zb[1:jm, 1])
            xfrf_at_node = xfrf_ref .- x_mod_cshore

            z_obs_at_xmod  = [linear_interp(sCheck.x_frf, sCheck.z, x) for x in xfrf_at_node]
            z_init_at_xmod = [linear_interp(s1.x_frf, s1.z, x) for x in xfrf_at_node]
            in_overlap = (xfrf_at_node .>= max(minimum(s1.x_frf), minimum(sCheck.x_frf))) .&
                         (xfrf_at_node .<= min(maximum(s1.x_frf), maximum(sCheck.x_frf)))

            rmse(a, b) = sqrt(mean((a .- b).^2))
            rmse_seg     = rmse(z_mod[in_overlap],        z_obs_at_xmod[in_overlap])
            rmse_persist = rmse(z_init_at_xmod[in_overlap], z_obs_at_xmod[in_overlap])
            bss = 1 - (rmse_seg^2 / max(rmse_persist^2, 1e-9))

            surf = (xfrf_at_node .>= 100.0) .& (xfrf_at_node .<= 300.0)
            dvol_obs = sum(z_obs_at_xmod[surf] .- z_init_at_xmod[surf]) * DX
            dvol_mod = sum(z_mod[surf]         .- z_init_at_xmod[surf]) * DX

            elapsed_hrs = itime * 1.0
            push!(seg_records, (
                seg_id     = k,
                date_start = s1.date,
                date_end   = sCheck.date,
                survey_n   = s1.survey_num,
                survey_np1 = sCheck.survey_num,
                seg_hours  = round(Int, elapsed_hrs),
                Hs_max  = maximum(view(Hrms_bc, 1:itime)) * sqrt(2.0),
                Hs_mean = mean(view(Hrms_bc, 1:itime)) * sqrt(2.0),
                swl_mean = mean(view(swl_bc, 1:itime)),
                swl_max  = maximum(view(swl_bc, 1:itime)),
                rmse_m         = rmse_seg,
                rmse_persist_m = rmse_persist,
                bss            = bss,
                dvol_obs       = dvol_obs,
                dvol_mod       = dvol_mod,
                walltime_s     = NaN,
            ))

            order = sortperm(xfrf_at_node)
            push!(profile_x_grids,     xfrf_at_node[order])
            push!(profile_obs_initial, z_init_at_xmod[order])
            push!(profile_obs_final,   z_obs_at_xmod[order])
            push!(profile_mod_final,   z_mod[order])
            push!(profile_segment_id,  k)

            if k == 1 || k % 5 == 0 || k == length(checkpoint_itimes)
                @printf("  checkpoint %3d/%d  %s  RMSE=%.3fm  BSS=%+.2f  (%.1fs since last)\n",
                        k, length(checkpoint_itimes),
                        Dates.format(sCheck.date, "yyyy-mm-dd"),
                        rmse_seg, bss, time() - last_print)
                last_print = time()
            end
        end
    end

    @printf("\n  Continuous run wall time: %.1f s for %d snapshots\n",
            time() - t_run0, length(seg_records))
end  # let

# ============================================================================
# Branch: MODE == "reset" (default — survey-to-survey re-initialisation)
# ============================================================================
elseif MODE == "reset"
let
for iseg in 1:n_segments
    sN  = surveys[iseg]
    sN1 = surveys[iseg+1]
    seg_dt = sN1.date - sN.date
    seg_hours = round(Int, Dates.value(seg_dt) / (3600 * 1000))
    seg_hours < 6 && (@warn "  segment $iseg: $seg_hours h between surveys — skipping (too short)"; continue)

    # Build initial grid (use OVERLAP between survey N and survey N+1 in x)
    # so we have observed truth at the same x-locations to compare
    x_overlap_lo = max(minimum(sN.x_frf), minimum(sN1.x_frf))
    x_overlap_hi = min(maximum(sN.x_frf), maximum(sN1.x_frf))
    if x_overlap_hi - x_overlap_lo < 100.0
        @warn "  segment $iseg: surveys $(sN.survey_num)→$(sN1.survey_num) have <100 m overlap; skipping"
        continue
    end
    x_grid, z0, xfrf_ref = build_profile_grid(sN; dx=DX, offshore_z=OFFSHORE_Z)

    # Hourly forcing on this segment's time grid
    t0, t1 = sN.date, sN1.date
    fwave  = slice_forcing(t0, t1, waves)
    nrow(fwave) < 6 && (@warn "  segment $iseg: <6 wave records — skipping"; continue)

    fwave_h = resample_hourly(t0, t1, fwave, [:Hs, :Tp, :dir_landward])
    fwl_h   = resample_hourly(t0, t1, slice_forcing(t0, t1, wlts), [:swl_navd88])
    fwind_h = resample_hourly(t0, t1, slice_forcing(t0, t1, wind), [:U10, :dir_landward])

    timebc = collect(0.0 : 3600.0 : seg_hours * 3600.0)
    nbc = length(timebc)
    # Interpolate fwave_h → timebc grid (already on the right grid up to last hour)
    Hrms_bc = (Float64.(fwave_h.Hs[1:min(nbc, nrow(fwave_h))]) ./ sqrt(2.0))
    Tp_bc   = Float64.(fwave_h.Tp[1:min(nbc, nrow(fwave_h))])
    ang_bc  = Float64.(fwave_h.dir_landward[1:min(nbc, nrow(fwave_h))])
    swl_bc  = Float64.(fwl_h.swl_navd88[1:min(nbc, nrow(fwl_h))])

    # Pad if any series is shorter than nbc (forward-fill)
    pad_to_nbc!(v) = while length(v) < nbc; push!(v, isempty(v) ? 0.0 : v[end]); end
    pad_to_nbc!(Hrms_bc); pad_to_nbc!(Tp_bc); pad_to_nbc!(ang_bc); pad_to_nbc!(swl_bc)

    # Defensive sanitisation (replace any residual NaNs with sensible defaults
    # rather than blow up CSHORE)
    replace!(x -> isnan(x) ? 0.05 : x, Hrms_bc)
    replace!(x -> isnan(x) ? 6.0  : x, Tp_bc)
    replace!(x -> isnan(x) ? 0.0  : x, ang_bc)
    replace!(x -> isnan(x) ? 0.0  : x, swl_bc)

    # Build CSHORE config — 6-class multifraction sediment with cross-shore
    # D50 distribution (offshore fines → upper-beach coarse → dune fines).
    grain_sizes_m = GRAIN_CLASSES_MM .* 1e-3
    fracs_spatial = build_spatial_fractions(z0, GRAIN_CLASSES_MM; sigma_phi=SIGMA_PHI)
    mf = MultifractionConfig(
        grain_sizes = grain_sizes_m,
        nlayers = 3,
        layer_thickness = 0.3,
        porosity = 0.4,
        initial_fractions = fill(1.0/length(grain_sizes_m), length(grain_sizes_m)),
        initial_fractions_spatial = fracs_spatial,
    )
    ci = have_currents ? build_current_input(t0, timebc, currents) : nothing
    cfg = build_config(
        dx = DX,
        bathymetry_x = x_grid,
        bathymetry_z = copy(z0),
        friction = FRICTION,
        timebc = timebc,
        tpbc = Tp_bc,
        hrmsbc = Hrms_bc,
        swlbc = swl_bc,
        wangbc = ang_bc,
        options = OptionFlags(
            iprofl = 1,
            iangle = maximum(abs, ang_bc) > 1.0 ? 1 : 0,
            iover  = 1,
            iasym  = 1,
            iroll  = 1,
            icurrent          = ci === nothing ? 0 : 1,
            iskew_spatial     = ISKEW_SPATIAL,
            ifriction_spatial = IFRICTION_SPATIAL,
        ),
        current = ci,
        sediment = make_sediment(d50 = REPRESENTATIVE_D50_MM*1e-3, sporo=0.4),
        multifraction = mf,
        rcrest = maximum(z0),
        facSK = FACSK,
        ur_sk_ref    = UR_SK_REF,
        f_min        = F_MIN,
        f_sheet      = F_SHEET,
        theta_sheet  = THETA_SHEET,
        f_ripple_exp = F_RIPPLE_EXP,
        gamma        = GAMMA,
        gamma_method = GAMMA_METHOD,
        max_dzb_per_step = 0.05,
    )

    # On the first segment, dump the cross-shore grain-size distribution as
    # a diagnostic CSV so we can verify the prescribed pattern landed correctly.
    if iseg == 1
        diag = DataFrame(
            x_cshore = x_grid,
            xFRF     = xfrf_ref .- x_grid,
            z_navd88 = z0,
            target_D50_mm = target_d50_mm.(z0),
        )
        for (k, dmm) in enumerate(GRAIN_CLASSES_MM)
            diag[!, Symbol("frac_$(round(dmm; digits=3))mm")] = fracs_spatial[:, k]
        end
        CSV.write(joinpath(OUTROOT, "grain_distribution_seg1.csv"), diag)
    end

    state = initialize_state(cfg)
    apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    # Time-step
    seg_t0 = time()
    try
        for itime in 1:(nbc - 1)
            step_bc_window!(state, cfg, itime)
        end
    catch err
        @warn "  segment $iseg: CSHORE crashed — $err — skipping"
        continue
    end
    seg_walltime = time() - seg_t0

    # Extract model final profile (in CSHORE coords) and convert to xFRF
    jm = state.jmax[1]
    x_mod_cshore = state.xb[1:jm]
    z_mod        = state.zb[1:jm, 1]
    xfrf_at_node = xfrf_ref .- x_mod_cshore   # node-by-node xFRF coordinate

    # Interpolate observed surveys at each model node's xFRF
    z_obs_at_xmod  = [linear_interp(sN1.x_frf, sN1.z, x) for x in xfrf_at_node]
    z_init_at_xmod = [linear_interp(sN.x_frf,  sN.z,  x) for x in xfrf_at_node]
    # Overlap mask: survey N AND survey N+1 both have data at this xFRF
    in_overlap = (xfrf_at_node .>= x_overlap_lo) .& (xfrf_at_node .<= x_overlap_hi)

    # Skill metrics on the overlap region
    rmse(a, b) = sqrt(mean((a .- b).^2))
    rmse_seg = rmse(z_mod[in_overlap],        z_obs_at_xmod[in_overlap])
    rmse_persist = rmse(z_init_at_xmod[in_overlap], z_obs_at_xmod[in_overlap])
    bss = 1 - (rmse_seg^2 / max(rmse_persist^2, 1e-9))   # Brier skill vs persistence

    # Volume change in surf zone (xFRF 100–300 m, the typical FRF bar/trough range)
    surf = (xfrf_at_node .>= 100.0) .& (xfrf_at_node .<= 300.0)
    dvol_obs = sum(z_obs_at_xmod[surf] .- z_init_at_xmod[surf]) * DX
    dvol_mod = sum(z_mod[surf]         .- z_init_at_xmod[surf]) * DX

    push!(seg_records, (
        seg_id = iseg,
        date_start = sN.date, date_end = sN1.date,
        survey_n = sN.survey_num, survey_np1 = sN1.survey_num,
        seg_hours = seg_hours,
        Hs_max = maximum(Hrms_bc) * sqrt(2.0),
        Hs_mean = mean(Hrms_bc) * sqrt(2.0),
        swl_mean = mean(swl_bc), swl_max = maximum(swl_bc),
        rmse_m = rmse_seg,
        rmse_persist_m = rmse_persist,
        bss = bss,
        dvol_obs = dvol_obs, dvol_mod = dvol_mod,
        walltime_s = seg_walltime,
    ))

    # Cache profiles for output writing — store in xFRF coords for downstream
    # plotting, with profiles ordered shore→offshore (xFRF increasing) so the
    # netCDF columns read naturally
    order = sortperm(xfrf_at_node)
    push!(profile_x_grids,     xfrf_at_node[order])
    push!(profile_obs_initial, z_init_at_xmod[order])
    push!(profile_obs_final,   z_obs_at_xmod[order])
    push!(profile_mod_final,   z_mod[order])
    push!(profile_segment_id,  iseg)

    if iseg == 1 || iseg % 10 == 0 || iseg == n_segments
        @printf("  segment %3d/%d  %s → %s  Hsmax=%.2fm  RMSE=%.3fm  BSS=%+.2f  (%.1fs)\n",
                iseg, n_segments, Dates.format(sN.date,"yyyy-mm-dd"),
                Dates.format(sN1.date,"yyyy-mm-dd"),
                maximum(Hrms_bc)*sqrt(2.0), rmse_seg, bss, seg_walltime)
    end
end

@printf("\n  Total wall time: %.1f s for %d successful segments\n",
        time() - t_run0, length(seg_records))
end  # let
end  # end of MODE branch

# ------------------------------------------------------------------
# 5. Persist outputs
# ------------------------------------------------------------------
println("\n[4/5] Writing outputs …")
isempty(seg_records) && error("No successful segments — no outputs to write.")
skill_df = DataFrame(seg_records)
CSV.write(joinpath(OUTROOT, "skill_summary.csv"), skill_df)

# NetCDF: per-segment x/z arrays (variable length → store as flat with offsets)
let
    ncpath = joinpath(OUTROOT, "intermediate_profiles.nc")
    NCDatasets.NCDataset(ncpath, "c") do ds
        nseg = length(profile_segment_id)
        nx_max = maximum(length.(profile_x_grids))
        NCDatasets.defDim(ds, "segment", nseg)
        NCDatasets.defDim(ds, "x_node", nx_max)
        seg_id_var = NCDatasets.defVar(ds, "segment_id", Int, ("segment",))
        date_start = NCDatasets.defVar(ds, "date_start", Float64, ("segment",))
        date_end   = NCDatasets.defVar(ds, "date_end",   Float64, ("segment",))
        x_var = NCDatasets.defVar(ds, "x_frf", Float64, ("x_node","segment"); fillvalue=NaN)
        z_init = NCDatasets.defVar(ds, "z_obs_initial", Float64, ("x_node","segment"); fillvalue=NaN)
        z_obs  = NCDatasets.defVar(ds, "z_obs_final",   Float64, ("x_node","segment"); fillvalue=NaN)
        z_mod  = NCDatasets.defVar(ds, "z_mod_final",   Float64, ("x_node","segment"); fillvalue=NaN)
        date_start.attrib["units"] = "seconds since 1970-01-01 00:00:00 UTC"
        date_end.attrib["units"]   = "seconds since 1970-01-01 00:00:00 UTC"
        x_var.attrib["units"] = "m (FRF coords, seaward-increasing)"
        z_obs.attrib["units"] = "m NAVD88"
        z_mod.attrib["units"] = "m NAVD88"
        for k in 1:nseg
            seg_id_var[k] = profile_segment_id[k]
            date_start[k] = datetime2unix(skill_df.date_start[k])
            date_end[k]   = datetime2unix(skill_df.date_end[k])
            n = length(profile_x_grids[k])
            x_var[1:n, k]  = profile_x_grids[k]
            z_init[1:n, k] = profile_obs_initial[k]
            z_obs[1:n, k]  = profile_obs_final[k]
            z_mod[1:n, k]  = profile_mod_final[k]
        end
    end
    println("  wrote $ncpath")
end

# ------------------------------------------------------------------
# 6. Summary plots
# ------------------------------------------------------------------
println("\n[5/5] Plotting …")

# Forcing overview
let
    fig = CM.Figure(size=(1400, 900), backgroundcolor=:white)
    ax1 = CM.Axis(fig[1,1], ylabel="Hs (m)",
                  title="FRF Duck — $WINDOW window — forcing overview")
    CM.lines!(ax1, datetime2unix.(waves.time)./86400 ./ 365.25 .+ 1970.0,
              waves.Hs; color=:steelblue, linewidth=0.6)
    for s in surveys
        CM.vlines!(ax1, [datetime2unix(s.date)/86400/365.25 + 1970.0];
                   color=:black, linewidth=0.4, linestyle=:dot)
    end
    CM.hidexdecorations!(ax1; grid=false)

    ax2 = CM.Axis(fig[2,1], ylabel="SWL NAVD88 (m)")
    CM.lines!(ax2, datetime2unix.(wlts.time)./86400 ./ 365.25 .+ 1970.0,
              wlts.swl_navd88; color=:teal, linewidth=0.4)
    CM.hidexdecorations!(ax2; grid=false)

    ax3 = CM.Axis(fig[3,1], ylabel="Wind U10 (m/s)", xlabel="Year")
    CM.lines!(ax3, datetime2unix.(wind.time)./86400 ./ 365.25 .+ 1970.0,
              wind.U10; color=:goldenrod, linewidth=0.3)

    CM.rowgap!(fig.layout, 5)
    CM.save(joinpath(OUTROOT, "forcing_overview.png"), fig; px_per_unit=2)
end

# Profile evolution overlay
let
    fig = CM.Figure(size=(1200, 700), backgroundcolor=:white)
    ax = CM.Axis(fig[1,1], xlabel="xFRF (m)", ylabel="Elevation NAVD88 (m)",
                 title="FRF y≈$Y_TARGET m — observed cross-shore profiles ($(length(surveys)) surveys)")
    cmap = CM.cgrad(:viridis, length(surveys); categorical=true)
    for (k, s) in enumerate(surveys)
        CM.lines!(ax, s.x_frf, s.z; color=cmap[k], linewidth=0.7,
                  label=k == 1 || k == length(surveys) ? Dates.format(s.date,"yyyy-mm") : nothing)
    end
    CM.axislegend(ax; position=:rt, labelsize=9)
    CM.save(joinpath(OUTROOT, "profile_evolution.png"), fig; px_per_unit=2)
end

# Skill timeline
let
    fig = CM.Figure(size=(1400, 700), backgroundcolor=:white)
    ax1 = CM.Axis(fig[1,1], ylabel="RMSE (m)",
                  title="FRF Duck — $WINDOW — segment-by-segment skill")
    CM.lines!(ax1, skill_df.date_end, skill_df.rmse_m;
              color=:firebrick, linewidth=1.5, label="model")
    CM.lines!(ax1, skill_df.date_end, skill_df.rmse_persist_m;
              color=:gray, linewidth=1.2, linestyle=:dash, label="persistence")
    CM.axislegend(ax1; position=:lt)
    CM.hidexdecorations!(ax1; grid=false)
    ax2 = CM.Axis(fig[2,1], ylabel="BSS", xlabel="Survey end date")
    CM.lines!(ax2, skill_df.date_end, skill_df.bss; color=:darkblue, linewidth=1.5)
    CM.hlines!(ax2, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
    CM.rowgap!(fig.layout, 5)
    CM.save(joinpath(OUTROOT, "skill_timeline.png"), fig; px_per_unit=2)
end

@printf("\nDone.  Mean RMSE = %.3f m   Mean BSS = %+.2f   (n=%d segments)\n",
        mean(filter(!isnan, skill_df.rmse_m)),
        mean(filter(!isnan, skill_df.bss)),
        nrow(skill_df))
println("Outputs in: $OUTROOT")
