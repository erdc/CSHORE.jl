#==============================================================================
frf_validation_waves.jl — Cross-shore hydrodynamic validation against
                          FRF lidar wave products.

Re-runs a single dunex2020 segment from the hindcast, captures the model's
spatial wave and setup fields at each timestep, then compares against:

  * lidarHydrodynamics  — gridded Hs (sea/swell + IG), water level,
                          skewness, asymmetry along the pier transect
  * lidarWaveGauge080–140 — five virtual gauges in the inner surf zone
  * lidarWaveRunup        — 2% exceedence total water level

Run:
    julia --project=examples examples/benchmarks/field/frf_validation_waves.jl

ENV variables:
    WINDOW=dunex2020   (must match a completed hindcast window)
    SEG_ID=8           (which survey-to-survey segment; default = 8, most energetic)
    EXPERIMENT=skewspatial_fricspatial   (output dir suffix of the hindcast to compare)
    USE_CURRENTS=false
    CURRENT_STATION=awac-6m
    ISKEW_SPATIAL=1
    IFRICTION_SPATIAL=1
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
import NCDatasets: NCDataset
const CM = CSHORE.CairoMakie

include(joinpath(@__DIR__, "frf_thredds.jl"))

# ── configuration ─────────────────────────────────────────────────────────────
const WINDOW          = lowercase(get(ENV, "WINDOW", "dunex2020"))
const SEG_ID          = parse(Int, get(ENV, "SEG_ID", "8"))
const USE_CURRENTS    = lowercase(get(ENV, "USE_CURRENTS", "false")) == "true"
const CURRENT_STATION = get(ENV, "CURRENT_STATION", "awac-6m")
const ISKEW_SPATIAL   = parse(Int, get(ENV, "ISKEW_SPATIAL",   "1"))
const IFRICTION_SPATIAL = parse(Int, get(ENV, "IFRICTION_SPATIAL", "1"))
const FACSK           = parse(Float64, get(ENV, "FACSK", "1.0"))
const GAMMA_METHOD    = Symbol(get(ENV, "GAMMA_METHOD", "constant"))
const GAMMA           = parse(Float64, get(ENV, "GAMMA", "0.78"))
const F_MIN           = parse(Float64, get(ENV, "F_MIN", "0.003"))
const F_SHEET         = parse(Float64, get(ENV, "F_SHEET", "0.015"))
const THETA_SHEET     = parse(Float64, get(ENV, "THETA_SHEET", "1.0"))
const F_RIPPLE_EXP    = parse(Float64, get(ENV, "F_RIPPLE_EXP", "0.5"))
const UR_SK_REF       = parse(Float64, get(ENV, "UR_SK_REF", "0.20"))

const WINDOW_BOUNDS = Dict(
    "dunex2020" => (DateTime(2020, 4, 1), DateTime(2021, 1, 31, 23, 59)),
    "dunex"     => (DateTime(2019, 1, 1), DateTime(2021, 12, 31, 23, 59)),
    "sandyduck" => (DateTime(1996, 9, 1), DateTime(2002, 12, 31, 23, 59)),
)
haskey(WINDOW_BOUNDS, WINDOW) || error("Unknown WINDOW=$WINDOW")
const T_START, T_END = WINDOW_BOUNDS[WINDOW]

const Y_TARGET   = 960.0
const Y_TOL      = 10.0
const DX         = 2.0
const FRICTION   = 0.003
const OFFSHORE_Z = -8.0
const GRAIN_CLASSES_MM = [0.088, 0.125, 0.177, 0.250, 0.354, 0.500]
const SIGMA_PHI        = 0.5
const D50_BREAKPOINTS  = [(-8.0, 0.15), (1.0, 0.35), (5.0, 0.30)]

# Determine experiment suffix (matches the hindcast output directory)
const _CURR_TAG = USE_CURRENTS ?
    "_currents" * (CURRENT_STATION == "sig940-300" ? "" :
                   "_$(replace(CURRENT_STATION,"-"=>""))") : ""
const _GAMMA_TAG = (GAMMA_METHOD == :constant && GAMMA != 0.78) ?
    "_gamma$(replace(string(round(GAMMA;digits=2)),"."=>"p"))" :
    (GAMMA_METHOD == :ruessink2003 ? "_gammaRuessink" : "")
const _OUT_SUFFIX = _CURR_TAG *
    (ISKEW_SPATIAL   == 1 ? "_skewspatial"  : "") *
    (IFRICTION_SPATIAL == 1 ? "_fricspatial" : "") *
    (FACSK != 1.0 ? "_facSK$(replace(string(round(FACSK;digits=2)),"."=>"p"))" : "") *
    _GAMMA_TAG

const CACHE   = joinpath(@__DIR__, "data", "frf_duck")
const OUTBASE = joinpath(@__DIR__, "..", "output")
const OUTROOT = joinpath(OUTBASE, "frf_duck_$(WINDOW)$(_OUT_SUFFIX)")

isdir(OUTROOT) ||
    error("Hindcast output not found: $OUTROOT — run frf_duck_hindcast.jl first.")

println("Validation for: $(basename(OUTROOT))   segment $SEG_ID")

# ── utility functions (mirrors frf_duck_hindcast.jl) ──────────────────────────
function linear_interp(xp::AbstractVector, yp::AbstractVector, xi::Real)
    xi <= xp[1]   && return yp[1]
    xi >= xp[end] && return yp[end]
    i = searchsortedlast(xp, xi)
    i = clamp(i, 1, length(xp)-1)
    w = (xi - xp[i]) / (xp[i+1] - xp[i])
    return (1-w)*yp[i] + w*yp[i+1]
end

function target_d50_mm(z::Real)
    bp = D50_BREAKPOINTS
    z <= bp[1][1]   && return bp[1][2]
    z >= bp[end][1] && return bp[end][2]
    for k in 1:length(bp)-1
        z0, d0 = bp[k]; z1, d1 = bp[k+1]
        z <= z1 && return d0 + (d1-d0)*(z-z0)/(z1-z0)
    end
    return bp[end][2]
end

function build_spatial_fractions(z_nodes::AbstractVector, classes_mm::Vector{Float64};
                                  sigma_phi::Float64=0.5)
    nf = length(classes_mm); np = length(z_nodes)
    phi = -log2.(classes_mm); order = sortperm(phi); phi_sorted = phi[order]
    edges = Vector{Float64}(undef, nf+1)
    edges[1]   = phi_sorted[1]   - 0.5*(phi_sorted[2]   - phi_sorted[1])
    edges[end] = phi_sorted[end] + 0.5*(phi_sorted[end] - phi_sorted[end-1])
    for k in 2:nf; edges[k] = 0.5*(phi_sorted[k-1]+phi_sorted[k]); end
    Φ(x) = 0.5*(1+erf(x/sqrt(2)))
    fracs = zeros(np, nf)
    for i in 1:np
        mu = -log2(target_d50_mm(z_nodes[i]))
        for ks in 1:nf
            fracs[i, order[ks]] = Φ((edges[ks+1]-mu)/sigma_phi) - Φ((edges[ks]-mu)/sigma_phi)
        end
        s = sum(view(fracs,i,:)); s > 0 && (fracs[i,:] ./= s)
    end
    return fracs
end

function build_profile_grid(s::Survey; dx::Float64=DX, offshore_z::Float64=OFFSHORE_Z)
    xs, zs = s.x_frf, s.z
    deep_mask = xs .>= (xs[end] - 30.0)
    slope = count(deep_mask) >= 3 ?
        (zs[deep_mask][end]-zs[deep_mask][1])/(xs[deep_mask][end]-xs[deep_mask][1]) : -0.01
    slope >= 0 && (slope = -0.01)
    x_off = max(xs[end] + (offshore_z - zs[end])/slope, xs[end] + 5*dx)
    x_frf_full = collect(xs[1] : dx : x_off)
    z_frf_full = [x <= xs[end] ? linear_interp(xs,zs,x) : zs[end]+slope*(x-xs[end])
                  for x in x_frf_full]
    xfrf_ref = x_frf_full[end]
    return xfrf_ref .- reverse(x_frf_full), reverse(z_frf_full), xfrf_ref
end

slice_forcing(t0, t1, df) = df[(df.time .>= t0) .& (df.time .<= t1), :]

function resample_hourly(t0, t1, df, value_cols)
    t_grid = collect(t0:Hour(1):t1)
    out = DataFrame(time = t_grid)
    isempty(df) && (for c in value_cols; out[!,c]=fill(NaN,length(t_grid)); end; return out)
    t_unix_src = datetime2unix.(df.time)
    for c in value_cols
        v = [linear_interp(t_unix_src, Float64.(df[!,c]), datetime2unix(t)) for t in t_grid]
        last_good = NaN
        for i in eachindex(v); isnan(v[i]) ? (v[i]=last_good) : (last_good=v[i]); end
        last_good = NaN
        for i in length(v):-1:1; isnan(v[i]) ? (v[i]=last_good) : (last_good=v[i]); end
        out[!,c] = v
    end
    return out
end

function build_current_input(t0, timebc, df)
    nrow(df) >= 6 || return nothing
    seg_t1 = t0 + Second(round(Int, timebc[end]))
    (last(df.time) < t0 || first(df.time) > seg_t1) && return nothing
    tsec = datetime2unix.(df.time) .- datetime2unix(t0)
    v    = [linear_interp(tsec, Float64.(df.V_alongshore), t) for t in timebc]
    last_good = NaN
    for i in eachindex(v); isnan(v[i]) ? (v[i]=last_good) : (last_good=v[i]); end
    last_good = NaN
    for i in length(v):-1:1; isnan(v[i]) ? (v[i]=last_good) : (last_good=v[i]); end
    replace!(x -> isnan(x) ? 0.0 : x, v)
    return CurrentInput(time=copy(timebc), vbc=v)
end

# ── 1. load data ──────────────────────────────────────────────────────────────
println("[1/5] Fetching forcing, surveys, and lidar data …")
println("  (Using: 8m-array waves + NOAA pier tide + FRF wind — all standard forcing sources)")

waves    = fetch_waves_8m(T_START, T_END;  cache_dir=CACHE)
wlts     = fetch_waterlevel(T_START, T_END; cache_dir=CACHE)
wind     = fetch_winds(T_START, T_END;     cache_dir=CACHE)
surveys  = fetch_surveys(T_START, T_END;   ytarget=Y_TARGET, ytol=Y_TOL, cache_dir=CACHE)
currents = USE_CURRENTS ?
    fetch_currents(T_START, T_END; station=CURRENT_STATION, cache_dir=CACHE) :
    DataFrame(time=DateTime[], V_alongshore=Float64[], U_crossshore=Float64[], speed=Float64[])

length(surveys) >= SEG_ID + 1 ||
    error("Only $(length(surveys)) surveys; SEG_ID=$SEG_ID is out of range.")

sN  = surveys[SEG_ID]
sN1 = surveys[SEG_ID + 1]
t0, t1 = sN.date, sN1.date
seg_hours = round(Int, Dates.value(t1-t0) / (3600*1000))
_fmt(d) = Dates.format(d, "yyyy-mm-dd")
println("  Segment $SEG_ID: $(_fmt(t0)) → $(_fmt(t1))  ($seg_hours h)")

# fetch lidar and AWAC current data for this segment
println("  Fetching lidarHydrodynamics …")
lidar_hydro = fetch_lidar_hydro(t0, t1; cache_dir=CACHE,
                                ytarget=Y_TARGET, ytol=40.0,
                                xfrf_min=50.0, xfrf_max=700.0)
println("  lidarHydrodynamics: $(nrow(lidar_hydro)) rows loaded")

println("  Fetching AWAC currents at multiple depths …")
awac_dfs = Dict{String,DataFrame}()
for station in ("awac-4.5m", "awac-6m", "awac-11m")
    try
        df = fetch_currents(t0, t1; station=station, cache_dir=CACHE)
        nrow(df) > 0 && (awac_dfs[station] = df)
    catch; end
end
println("  AWAC stations: $(join(collect(keys(awac_dfs)), ", "))")

println("  Fetching lidarWaveGauge …")
gauge_dfs = Dict{Int,DataFrame}()
for gc in (80, 90, 100, 110, 140)
    df = fetch_lidar_wave_gauge(gc, t0, t1; cache_dir=CACHE)
    nrow(df) > 0 && (gauge_dfs[gc] = df)
end
println("  lidarWaveGauge: $(length(gauge_dfs)) gauges with data")

println("  Fetching paros pier wave gauges …")
paros_df = fetch_paros_pier(t0, t1; cache_dir=CACHE)
if nrow(paros_df) > 0
    paros_by_x = Dict()
    for row in eachrow(paros_df)
        x = row.xFRF
        if !haskey(paros_by_x, x)
            paros_by_x[x] = DataFrame()
        end
    end
    for x in keys(paros_by_x)
        paros_sub = filter(r -> r.xFRF == x, paros_df)
        paros_by_x[x] = paros_sub
    end
    println("  paros_pier: $(length(paros_by_x)) stations")
else
    paros_by_x = Dict()
    println("  paros_pier: no data")
end

println("  Fetching lidarWaveRunup …")
runup_df = fetch_lidar_runup(t0, t1; cache_dir=CACHE)
println("  lidarWaveRunup: $(nrow(runup_df)) records")

# ── 2. build CSHORE config for this segment ────────────────────────────────────
println("[2/5] Building CSHORE config …")

x_grid, z0, xfrf_ref = build_profile_grid(sN)

fwave  = slice_forcing(t0, t1, waves)
fwl    = slice_forcing(t0, t1, wlts)
fwind  = slice_forcing(t0, t1, wind)

fwave_h = resample_hourly(t0, t1, fwave, [:Hs, :Tp, :dir_landward])
fwl_h   = resample_hourly(t0, t1, fwl,   [:swl_navd88])
fwind_h = resample_hourly(t0, t1, fwind, [:U10, :dir_landward])

timebc  = collect(0.0 : 3600.0 : seg_hours * 3600.0)
nbc     = length(timebc)
Hrms_bc = Float64.(fwave_h.Hs[1:min(nbc,nrow(fwave_h))]) ./ sqrt(2)
Tp_bc   = Float64.(fwave_h.Tp[1:min(nbc,nrow(fwave_h))])
ang_bc  = Float64.(fwave_h.dir_landward[1:min(nbc,nrow(fwave_h))])
swl_bc  = Float64.(fwl_h.swl_navd88[1:min(nbc,nrow(fwl_h))])

pad!(v) = while length(v) < nbc; push!(v, isempty(v) ? 0.0 : v[end]); end
pad!(Hrms_bc); pad!(Tp_bc); pad!(ang_bc); pad!(swl_bc)
replace!(x -> isnan(x) ? 0.05 : x, Hrms_bc)
replace!(x -> isnan(x) ? 6.0  : x, Tp_bc)
replace!(x -> isnan(x) ? 0.0  : x, ang_bc)
replace!(x -> isnan(x) ? 0.0  : x, swl_bc)

fracs_spatial = build_spatial_fractions(z0, GRAIN_CLASSES_MM; sigma_phi=SIGMA_PHI)
mf = MultifractionConfig(
    grain_sizes = GRAIN_CLASSES_MM .* 1e-3,
    nlayers = 3, layer_thickness = 0.3, porosity = 0.4,
    initial_fractions = fill(1/length(GRAIN_CLASSES_MM), length(GRAIN_CLASSES_MM)),
    initial_fractions_spatial = fracs_spatial,
)
ci = USE_CURRENTS ? build_current_input(t0, timebc, currents) : nothing
cfg = build_config(
    dx = DX, bathymetry_x = x_grid, bathymetry_z = copy(z0),
    friction = FRICTION,
    timebc = timebc, tpbc = Tp_bc, hrmsbc = Hrms_bc, swlbc = swl_bc, wangbc = ang_bc,
    options = OptionFlags(
        iprofl=1, iangle=maximum(abs,ang_bc) > 1.0 ? 1 : 0,
        iover=1, iasym=1, iroll=1,
        icurrent = ci===nothing ? 0 : 1,
        iskew_spatial     = ISKEW_SPATIAL,
        ifriction_spatial = IFRICTION_SPATIAL,
    ),
    facSK        = FACSK,
    ur_sk_ref    = UR_SK_REF,
    f_min        = F_MIN, f_sheet = F_SHEET,
    theta_sheet  = THETA_SHEET, f_ripple_exp = F_RIPPLE_EXP,
    gamma        = GAMMA,
    gamma_method = GAMMA_METHOD,
    multifraction = mf,
    current = ci,
)

# ── 3. run with spatial output capture ────────────────────────────────────────
println("[3/5] Running CSHORE with spatial output capture …")

state = initialize_state(cfg)
apply_initial_bathymetry!(state, cfg)
compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

jmax = state.jmax[1]
x_cshore = state.xb[1:jmax]
xfrf_nodes = xfrf_ref .- x_cshore   # node xFRF coordinates

# Accumulate spatial snapshots (each column = one BC-window)
hrms_snaps   = Vector{Float64}[]
setup_snaps  = Vector{Float64}[]
vmean_snaps  = Vector{Float64}[]
ursell_snaps = Vector{Float64}[]
skew_snaps   = Vector{Float64}[]
asym_snaps   = Vector{Float64}[]

for itime in 1:(nbc-1)
    try
        step_bc_window!(state, cfg, itime)
    catch err
        @warn "step $itime failed: $err — stopping here"
        break
    end
    push!(hrms_snaps,   copy(state.hrms[1:jmax]))
    push!(setup_snaps,  copy(state.wsetup[1:jmax]))
    push!(vmean_snaps,  copy(state.vmean[1:jmax]))
    push!(ursell_snaps, copy(state.ursell[1:jmax]))
    push!(skew_snaps,   copy(state.skewness[1:jmax]))
    push!(asym_snaps,   copy(state.asymmetry[1:jmax]))
end

nsnap = length(hrms_snaps)
println("  Captured $nsnap spatial snapshots")

# Time-mean profiles (Hs = Hrms * √2)
Hs_mod    = mean(hrms_snaps)   .* sqrt(2)
setup_mod = mean(setup_snaps)
vmean_mod = mean(vmean_snaps)
skew_mod  = mean(skew_snaps)
asym_mod  = mean(asym_snaps)

# ── 4. aggregate lidar observations ───────────────────────────────────────────
println("[4/5] Aggregating lidar observations …")

# Time-averaged cross-shore profiles from lidarHydrodynamics
lidar_profile = DataFrame()
if nrow(lidar_hydro) > 0
    # Bin xFRF to 2m bins, take median per bin
    lidar_hydro.xbin = round.(lidar_hydro.xFRF ./ 2) .* 2
    lidar_profile = combine(groupby(lidar_hydro, :xbin),
        :waveHs      => (x -> median(filter(!isnan, x))) => :waveHs,
        :waveHsIG    => (x -> median(filter(!isnan, x))) => :waveHsIG,
        :waveHsTotal => (x -> median(filter(!isnan, x))) => :waveHsTotal,
        :waterLevel  => (x -> median(filter(!isnan, x))) => :waterLevel,
        :waveSkewness  => (x -> median(filter(!isnan, x))) => :waveSkewness,
        :waveAsymmetry => (x -> median(filter(!isnan, x))) => :waveAsymmetry,
    )
    sort!(lidar_profile, :xbin)
    # Compute setup relative to offshore mean water level
    offshore_WL = nrow(lidar_profile) > 0 ?
        median(lidar_profile.waterLevel[lidar_profile.xbin .>= 500]) : 0.0
    lidar_profile.setup = lidar_profile.waterLevel .- offshore_WL
end

# Virtual wave gauge time-series at matched model nodes
gauge_ts = Dict{Int, NamedTuple}()
for (gc, gdf) in gauge_dfs
    # Find nearest model node
    idx = argmin(abs.(xfrf_nodes .- gc))
    # Time-series of model Hrms at that node (Hs = √2 Hrms)
    mod_Hs_ts = [sqrt(2) * snap[idx] for snap in hrms_snaps]
    t_bc = [t0 + Hour(i-1) for i in 1:nsnap]
    gauge_ts[gc] = (obs=gdf, mod_Hs=mod_Hs_ts, mod_time=t_bc, xFRF=gc)
end

# ── 5. figures ────────────────────────────────────────────────────────────────
println("[5/5] Plotting …")

outdir = OUTROOT
mkpath(outdir)

# ── figure 1: cross-shore profiles ────────────────────────────────────────────
fig1 = CM.Figure(size=(1100, 900), backgroundcolor=:white)
CM.Label(fig1[0,1:2],
    "FRF Duck — Segment $SEG_ID  ($(_fmt(t0)) → $(_fmt(t1)))\n$(basename(OUTROOT))",
    fontsize=13, halign=:center)

# Panel 1a: cross-shore bathymetry
ax_bed = CM.Axis(fig1[1,1:2], ylabel="z (m NAVD88)", xlabel="xFRF (m)",
                 title="Initial bathymetry", xreversed=false)
CM.lines!(ax_bed, xfrf_nodes, z0[1:jmax]; color=:saddlebrown, linewidth=1.5, label="survey N")
CM.hlines!(ax_bed, [0.0]; color=:steelblue, linestyle=:dash, linewidth=1)

# Panel 2: Hs sea/swell spatial profile
ax_hs = CM.Axis(fig1[2,1], ylabel="Hs (m)", xlabel="xFRF (m)",
                title="Sea/swell Hs — model vs lidar (time-median)")
CM.lines!(ax_hs, xfrf_nodes, Hs_mod; color=:steelblue, linewidth=2.5, label="CSHORE Hs")
if nrow(lidar_profile) > 0
    CM.scatter!(ax_hs, lidar_profile.xbin, lidar_profile.waveHs;
                color=:darkorange, markersize=5, label="lidar waveHs")
    CM.scatter!(ax_hs, lidar_profile.xbin, lidar_profile.waveHsIG;
                color=:firebrick, markersize=4, marker=:diamond, label="lidar HsIG")
    CM.scatter!(ax_hs, lidar_profile.xbin, lidar_profile.waveHsTotal;
                color=:gray40, markersize=3, label="lidar HsTotal")
end
# Virtual gauge Hs
for (gc, gt) in sort(collect(gauge_ts), by=x->x[1])
    obs_mean = mean(filter(!isnan, gt.obs.waveHs))
    CM.scatter!(ax_hs, [Float64(gc)], [obs_mean];
                color=:purple, markersize=10, marker=:star5,
                label="gauge $(gc)m")
end
CM.axislegend(ax_hs; position=:rt, labelsize=10)
CM.ylims!(ax_hs, 0, nothing)

# Panel 3: infragravity Hs
ax_ig = CM.Axis(fig1[2,2], ylabel="HsIG (m)", xlabel="xFRF (m)",
                title="Infragravity Hs — lidar (CSHORE = 0)")
if nrow(lidar_profile) > 0
    CM.scatter!(ax_ig, lidar_profile.xbin, lidar_profile.waveHsIG;
                color=:firebrick, markersize=5)
    for (gc, gt) in sort(collect(gauge_ts), by=x->x[1])
        obs_ig = mean(filter(!isnan, gt.obs.waveHsIG))
        isnan(obs_ig) || CM.scatter!(ax_ig, [Float64(gc)], [obs_ig];
                                     color=:purple, markersize=10, marker=:star5)
    end
    # Add IG/total fraction axis annotation
    frac_ig = lidar_profile.waveHsIG ./ max.(lidar_profile.waveHsTotal, 0.01)
    ax_ig2 = CM.Axis(fig1[2,2]; yaxisposition=:right, ylabel="HsIG / Hs_total",
                     backgroundcolor=(:white, 0))
    CM.lines!(ax_ig2, lidar_profile.xbin, frac_ig; color=:gray50,
              linestyle=:dash, linewidth=1.5, label="IG fraction")
end
CM.ylims!(ax_ig, 0, nothing)

# Panel 4: wave setup
ax_su = CM.Axis(fig1[3,1], ylabel="η̄ (m)", xlabel="xFRF (m)",
                title="Wave setup — model vs lidar")
CM.lines!(ax_su, xfrf_nodes, setup_mod; color=:steelblue, linewidth=2.5,
          label="CSHORE setup")
if nrow(lidar_profile) > 0
    CM.scatter!(ax_su, lidar_profile.xbin, lidar_profile.setup;
                color=:darkorange, markersize=5, label="lidar η̄")
end
CM.hlines!(ax_su, [0.0]; color=:black, linewidth=0.8, linestyle=:dot)
CM.axislegend(ax_su; position=:lt, labelsize=10)

# Panel 5: skewness / asymmetry
ax_sk = CM.Axis(fig1[3,2], ylabel="Sk / As", xlabel="xFRF (m)",
                title="Skewness & asymmetry — model vs lidar")
CM.lines!(ax_sk, xfrf_nodes, skew_mod; color=:steelblue, linewidth=2, label="model Sk")
CM.lines!(ax_sk, xfrf_nodes, asym_mod; color=:darkorange, linewidth=2,
          linestyle=:dash, label="model As")
if nrow(lidar_profile) > 0
    CM.scatter!(ax_sk, lidar_profile.xbin, lidar_profile.waveSkewness;
                color=:steelblue, markersize=4, label="lidar Sk")
    CM.scatter!(ax_sk, lidar_profile.xbin, lidar_profile.waveAsymmetry;
                color=:darkorange, markersize=4, label="lidar As")
end
CM.hlines!(ax_sk, [0.0]; color=:black, linewidth=0.8, linestyle=:dot)
CM.axislegend(ax_sk; position=:lt, labelsize=10)

# Panel 6: longshore current
ax_v = CM.Axis(fig1[4,1:2], ylabel="V (m/s)", xlabel="xFRF (m)",
               title="Time-mean longshore current (model)")
CM.lines!(ax_v, xfrf_nodes, vmean_mod; color=:seagreen, linewidth=2, label="model V")
CM.hlines!(ax_v, [0.0]; color=:black, linewidth=0.8, linestyle=:dot)
# If paros gauges had current — skip for now (no V obs in lidar products)
CM.axislegend(ax_v; position=:rt, labelsize=10)

file1 = joinpath(outdir, "validation_seg$(SEG_ID)_spatial.png")
CM.save(file1, fig1; px_per_unit=2)
println("  wrote $file1")

# ── figure 2: virtual gauge time series ───────────────────────────────────────
if !isempty(gauge_ts)
    fig2 = CM.Figure(size=(1100, 180 + 200*length(gauge_ts)), backgroundcolor=:white)
    CM.Label(fig2[0,1],
        "Virtual wave gauge time series — Segment $SEG_ID  ($(_fmt(t0)) → $(_fmt(t1)))",
        fontsize=12, halign=:center)

    t_yr = datetime2unix(t0) / 86400 / 365.25 + 1970.0

    for (row, (gc, gt)) in enumerate(sort(collect(gauge_ts), by=x->x[1]))
        ax = CM.Axis(fig2[row,1], ylabel="Hs (m)", xlabel="Date",
                     title="lidarWaveGauge$(lpad(gc,3,'0'))  xFRF≈$(gc)m")
        # Observed
        t_obs_yr = [datetime2unix(t)/86400/365.25+1970.0 for t in gt.obs.time]
        CM.lines!(ax, t_obs_yr, gt.obs.waveHs;
                  color=:darkorange, linewidth=1.5, label="lidar Hs")
        if !all(isnan, gt.obs.waveHsIG)
            CM.lines!(ax, t_obs_yr, gt.obs.waveHsIG;
                      color=:firebrick, linewidth=1, linestyle=:dash, label="lidar HsIG")
        end
        # Model
        t_mod_yr = [datetime2unix(t)/86400/365.25+1970.0 for t in gt.mod_time]
        CM.lines!(ax, t_mod_yr, gt.mod_Hs;
                  color=:steelblue, linewidth=1.5, label="CSHORE Hs")
        CM.ylims!(ax, 0, nothing)
        CM.axislegend(ax; position=:rt, labelsize=9)
    end

    file2 = joinpath(outdir, "validation_seg$(SEG_ID)_gauges.png")
    CM.save(file2, fig2; px_per_unit=2)
    println("  wrote $file2")
end

# ── figure 3: runup ────────────────────────────────────────────────────────────
if nrow(runup_df) > 0
    fig3 = CM.Figure(size=(1100, 350), backgroundcolor=:white)
    ax_ru = CM.Axis(fig3[1,1], ylabel="TWL 2% (m NAVD88)", xlabel="Date",
                    title="Runup: lidar totalWaterLevel vs CSHORE max water surface — Segment $SEG_ID")

    t_ru_yr = [datetime2unix(t)/86400/365.25+1970.0 for t in runup_df.time]
    CM.lines!(ax_ru, t_ru_yr, runup_df.totalWaterLevel;
              color=:firebrick, linewidth=1.5, label="lidar TWL₂%")
    # CSHORE maximum waterline = SWL + max setup at shoreline
    max_setup = [maximum(snap[max(1,state.jmax[1]-5):state.jmax[1]])
                 for snap in setup_snaps]
    swl_bc_t  = swl_bc[1:nsnap]
    t_mod_yr  = [datetime2unix(t0 + Hour(i-1))/86400/365.25+1970.0 for i in 1:nsnap]
    CM.lines!(ax_ru, t_mod_yr, swl_bc_t .+ max_setup;
              color=:steelblue, linewidth=1.5, label="CSHORE SWL + η_max")
    CM.axislegend(ax_ru; position=:lt, labelsize=10)

    file3 = joinpath(outdir, "validation_seg$(SEG_ID)_runup.png")
    CM.save(file3, fig3; px_per_unit=2)
    println("  wrote $file3")
end

# ── text summary ───────────────────────────────────────────────────────────────
println("\n── Spatial validation summary ──────────────────────────────────────")
println("  Model domain: xFRF $(round(minimum(xfrf_nodes),digits=0))–" *
        "$(round(maximum(xfrf_nodes),digits=0)) m  ($(jmax) nodes, dx=$(DX)m)")
println("  Forcing: 8m-array waves (Hs,Tp), NOAA pier tide, $(USE_CURRENTS ? "$(CURRENT_STATION) alongshore V" : "no current forcing")")
println("  Validation data:")
!isempty(lidar_hydro) && println("    • lidarHydrodynamics: $(nrow(lidar_hydro)) spatial points × hourly")
for (st, df) in awac_dfs
    println("    • $(st): $(nrow(df)) records (depth-resolved u,v, Hs, Tp)")
end
!isempty(gauge_dfs) && println("    • lidarWaveGauge: $(length(gauge_dfs)) virtual gauges (xFRF = $(join(sort(collect(keys(gauge_dfs))), ", ")))m")
if nrow(lidar_profile) > 0
    overlap = filter(r -> minimum(xfrf_nodes) <= r.xbin <= maximum(xfrf_nodes), lidar_profile)
    if nrow(overlap) > 0
        rmse_Hs = sqrt(mean([
            let idx = argmin(abs.(xfrf_nodes .- r.xbin))
                (Hs_mod[idx] - r.waveHs)^2
            end
            for r in eachrow(overlap) if !isnan(r.waveHs)
        ]))
        mean_HsIG = mean(filter(!isnan, overlap.waveHsIG))
        @printf("  Hs RMSE (model vs lidar, spatial): %.3f m\n", rmse_Hs)
        @printf("  Mean observed HsIG: %.3f m  (CSHORE has 0 — gap = %.3f m)\n",
                mean_HsIG, mean_HsIG)
        @printf("  Mean lidar Sk: %.3f   model Sk: %.3f\n",
                mean(filter(!isnan, overlap.waveSkewness)),
                mean(skew_mod[argmin(abs.(xfrf_nodes .- r.xbin))
                              for r in eachrow(overlap)]))
    end
end
for (gc, gt) in sort(collect(gauge_ts), by=x->x[1])
    obs_mean = mean(filter(!isnan, gt.obs.waveHs))
    obs_ig   = mean(filter(!isnan, gt.obs.waveHsIG))
    idx      = argmin(abs.(xfrf_nodes .- gc))
    mod_mean = mean(gt.mod_Hs)
    @printf("  Gauge %3dm (lidar): obs Hs=%.3f m  HsIG=%.3f m  model Hs=%.3f m  bias=%+.3f m\n",
            gc, obs_mean, isnan(obs_ig) ? 0.0 : obs_ig, mod_mean, mod_mean - obs_mean)
end

# Paros pier gauge comparisons
for (x, df) in sort(collect(paros_by_x), by=kv->kv[1])
    if nrow(df) > 0
        obs_hs = mean(filter(!isnan, df.Hs))
        obs_tp = mean(filter(!isnan, df.Tp))
        idx = argmin(abs.(xfrf_nodes .- x))
        mod_hs = mean([sqrt(2) * snap[idx] for snap in hrms_snaps])
        println("  Gauge $(round(Int,x))m (paros):   obs Hs=$(round(obs_hs, digits=3)) m  bias=$(round(mod_hs - obs_hs, digits=3)) m")
    end
end
if nrow(runup_df) > 0
    @printf("  Runup TWL (2%% obs): mean=%.3f m  max=%.3f m\n",
            mean(runup_df.totalWaterLevel), maximum(runup_df.totalWaterLevel))
end

println("\n── Current validation (model vs AWAC) ──────────────────────────────")
model_v_mean = mean(vmean_mod)
@printf("  Model V_alongshore (time-mean): %.4f m/s\n", model_v_mean)
for (st, df) in sort(collect(awac_dfs), by=x->x[1])
    obs_v = mean(filter(!isnan, df.V_alongshore))
    obs_u = mean(filter(!isnan, df.U_crossshore))
    println("  $st obs: V_alongshore=$(round(obs_v, digits=4)) m/s  U_crossshore=$(round(obs_u, digits=4)) m/s")
end

println("\nDone. Outputs in: $outdir")
