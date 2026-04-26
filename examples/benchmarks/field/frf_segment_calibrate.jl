#==============================================================================
frf_segment_calibrate.jl — GA calibration of CSHORE sediment-transport
parameters against the best-skill FRF Duck dunex2020 survey pair.

Default target: segment 5 (2020-06-23 → 2020-07-21)  BSS=+0.25 baseline

Optimises 5 parameters:
    1. effb   — breaking-wave bedload efficiency       [5e-4,  0.03]
    2. efff   — friction-driven bedload efficiency     [1e-5,  0.06]
    3. slp    — suspended-load slope-bias              [0.01,  1.20]
    4. blp    — bedload parameter                      [1e-5,  8e-3]
    5. facSK  — Ruessink skewness coupling strength    [0.10,  3.00]

Fitness = RMSTE (Bosboom & Reniers 2011 transport-equivalent error) on the
single FRF Duck survey pair. RMSTE integrates bed-change residuals from
offshore → shoreward, converting profile error to an implied transport error
that avoids the double-penalty of profile RMSE on bar mis-location.

Env vars:
  SEG_START=20200623   survey_n date (default: seg 5 start)
  SEG_END=20200721     survey_np1 date
  WINDOW=dunex2020
  GA_POP=20            GA population size
  GA_GEN=25            GA generations
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              run_simulation!
using Evolutionary
using Printf, Dates, Statistics
using DataFrames
using SpecialFunctions: erf
import CSV
const CM = CSHORE.CairoMakie

include(joinpath(@__DIR__, "frf_thredds.jl"))

# ── config ───────────────────────────────────────────────────────────────────
const WINDOW    = lowercase(get(ENV, "WINDOW",    "dunex2020"))
const SEG_START = get(ENV, "SEG_START", "20200623")
const SEG_END   = get(ENV, "SEG_END",   "20200721")
const GA_POP    = parse(Int, get(ENV, "GA_POP", "20"))
const GA_GEN    = parse(Int, get(ENV, "GA_GEN", "25"))

const DATE_START = Date(SEG_START, dateformat"yyyymmdd")
const DATE_END   = Date(SEG_END,   dateformat"yyyymmdd")

const Y_TARGET   = 960.0
const Y_TOL      = 10.0
const DX         = 2.0
const OFFSHORE_Z = -8.0
const POROSITY   = 0.4

const GRAIN_CLASSES_MM = [0.088, 0.125, 0.177, 0.250, 0.354, 0.500]
const SIGMA_PHI        = 0.5
const D50_BREAKPOINTS  = [(-8.0, 0.15), (1.0, 0.35), (5.0, 0.30)]

const WINDOW_BOUNDS = Dict(
    "sandyduck" => (DateTime(1996, 9, 1),  DateTime(2002,12,31, 23,59)),
    "dunex"     => (DateTime(2019, 1, 1),  DateTime(2021,12,31, 23,59)),
    "dunex2020" => (DateTime(2020, 4, 1),  DateTime(2021, 1,31, 23,59)),
    "test"      => (DateTime(1996, 8, 1),  DateTime(1996,12,31, 23,59)),
)
const T_WIN_START, T_WIN_END = WINDOW_BOUNDS[WINDOW]

const CACHE  = joinpath(@__DIR__, "data", "frf_duck")
const OUTDIR = joinpath(@__DIR__, "..", "output", "frf_duck_$(WINDOW)")
mkpath(OUTDIR)

# ── helpers ───────────────────────────────────────────────────────────────────
function linear_interp(xp, yp, xi)
    xi <= xp[1]   && return yp[1]
    xi >= xp[end] && return yp[end]
    i = clamp(searchsortedlast(xp, xi), 1, length(xp)-1)
    w = (xi - xp[i]) / (xp[i+1] - xp[i])
    return (1-w)*yp[i] + w*yp[i+1]
end

function build_profile_grid(s::Survey; dx=DX, offshore_z=OFFSHORE_Z)
    xs, zs = s.x_frf, s.z
    deep_mask = xs .>= (xs[end] - 30.0)
    slope = count(deep_mask) >= 3 ?
        (zs[deep_mask][end] - zs[deep_mask][1]) / (xs[deep_mask][end] - xs[deep_mask][1]) :
        -0.01
    slope >= 0 && (slope = -0.01)
    x_off  = max(xs[end] + (offshore_z - zs[end]) / slope, xs[end] + 5*dx)
    x_full = collect(xs[1] : dx : x_off)
    z_full = similar(x_full)
    @inbounds for i in eachindex(x_full)
        z_full[i] = x_full[i] <= xs[end] ?
            linear_interp(xs, zs, x_full[i]) :
            zs[end] + slope * (x_full[i] - xs[end])
    end
    xfrf_ref = x_full[end]
    return xfrf_ref .- reverse(x_full), reverse(z_full), xfrf_ref
end

function target_d50_mm(z)
    bp = D50_BREAKPOINTS
    z <= bp[1][1]   && return bp[1][2]
    z >= bp[end][1] && return bp[end][2]
    for k in 1:length(bp)-1
        z0, d0 = bp[k]; z1, d1 = bp[k+1]
        z <= z1 && return d0 + (z-z0)/(z1-z0) * (d1-d0)
    end
    return bp[end][2]
end

function build_spatial_fractions(z_nodes, classes_mm; sigma_phi=SIGMA_PHI)
    nf = length(classes_mm); np = length(z_nodes)
    phi = -log2.(classes_mm); order = sortperm(phi); phi_s = phi[order]
    edges = Vector{Float64}(undef, nf+1)
    edges[1]   = phi_s[1]   - 0.5*(phi_s[2]-phi_s[1])
    edges[end] = phi_s[end] + 0.5*(phi_s[end]-phi_s[end-1])
    for k in 2:nf; edges[k] = 0.5*(phi_s[k-1]+phi_s[k]); end
    Φ(x) = 0.5*(1 + erf(x/sqrt(2)))
    fracs = zeros(np, nf)
    for i in 1:np
        mu = -log2(target_d50_mm(z_nodes[i]))
        for ks in 1:nf
            fracs[i, order[ks]] = Φ((edges[ks+1]-mu)/sigma_phi) -
                                   Φ((edges[ks]  -mu)/sigma_phi)
        end
        s = sum(view(fracs,i,:)); s > 0 && (fracs[i,:] ./= s)
    end
    return fracs
end

function resample_hourly(t0, t1, df, value_cols)
    t_grid = collect(t0:Hour(1):t1)
    out = DataFrame(time=t_grid)
    if isempty(df)
        for c in value_cols; out[!,c] = fill(NaN, length(t_grid)); end
        return out
    end
    t_unix_src = datetime2unix.(df.time)
    t_unix_dst = datetime2unix.(t_grid)
    for c in value_cols
        v = [linear_interp(t_unix_src, Float64.(df[!,c]), t) for t in t_unix_dst]
        last_v = NaN
        for i in eachindex(v); isnan(v[i]) ? (v[i]=last_v) : (last_v=v[i]); end
        out[!,c] = v
    end
    return out
end

function rmste(z_init, z_obs, z_mod, dx; porosity=POROSITY)
    valid = .!(isnan.(z_obs) .| isnan.(z_mod) .| isnan.(z_init))
    !any(valid) && return NaN
    resid = (z_mod .- z_obs) .* valid
    q_err = (1 - porosity) .* cumsum(resid) .* dx
    return sqrt(mean(q_err[valid] .^ 2))
end

# ── 1. Load observations (once, at module level) ──────────────────────────────
println("=" ^ 70)
println("FRF Duck GA calibration  —  segment $DATE_START → $DATE_END")
@printf("Pop=%-3d  Gen=%-3d  (≤ %d evaluations)\n", GA_POP, GA_GEN, GA_POP*GA_GEN)
println("=" ^ 70)

println("\nLoading observations …")
const waves   = fetch_waves_8m(T_WIN_START, T_WIN_END; cache_dir=CACHE)
const wlts    = fetch_waterlevel(T_WIN_START, T_WIN_END; cache_dir=CACHE)
const surveys = fetch_surveys(T_WIN_START, T_WIN_END;
                               ytarget=Y_TARGET, ytol=Y_TOL, cache_dir=CACHE)

idx_n   = findfirst(s -> Date(s.date) == DATE_START, surveys)
idx_np1 = findfirst(s -> Date(s.date) == DATE_END,   surveys)
(idx_n   === nothing) && error("Survey $DATE_START not found")
(idx_np1 === nothing) && error("Survey $DATE_END not found")

const SV_N   = surveys[idx_n]
const SV_NP1 = surveys[idx_np1]
@printf("  N:   %s  (%d pts)\n", Date(SV_N.date),   length(SV_N.x_frf))
@printf("  N+1: %s  (%d pts)\n", Date(SV_NP1.date), length(SV_NP1.x_frf))

# Build grid once
const X_CSHORE, Z_INIT, XFRF_REF = build_profile_grid(SV_N)
const NP = length(X_CSHORE)
const FRACS = build_spatial_fractions(Z_INIT, GRAIN_CLASSES_MM)

# Build forcing arrays once
const T0 = SV_N.date
const T1 = SV_NP1.date
const SEG_HOURS = round(Int, Dates.value(T1 - T0) / (3600*1000))
const TIMEBC = collect(0.0 : 3600.0 : SEG_HOURS * 3600.0)
const NBC = length(TIMEBC)

let
    fwave_h = resample_hourly(T0, T1, waves, [:Hs, :Tp, :dir_landward])
    fwl_h   = resample_hourly(T0, T1, wlts,  [:swl_navd88])
    pad!(v) = while length(v) < NBC; push!(v, isempty(v) ? 0.0 : v[end]); end
    global const HRMS_BC = let v = Float64.(fwave_h.Hs[1:min(NBC,nrow(fwave_h))]) ./ sqrt(2.0)
        pad!(v); replace!(x->isnan(x) ? 0.05 : x, v); v
    end
    global const TP_BC = let v = Float64.(fwave_h.Tp[1:min(NBC,nrow(fwave_h))])
        pad!(v); replace!(x->isnan(x) ? 6.0  : x, v); v
    end
    global const ANG_BC = let v = Float64.(fwave_h.dir_landward[1:min(NBC,nrow(fwave_h))])
        pad!(v); replace!(x->isnan(x) ? 0.0  : x, v); v
    end
    global const SWL_BC = let v = Float64.(fwl_h.swl_navd88[1:min(NBC,nrow(fwl_h))])
        pad!(v); replace!(x->isnan(x) ? 0.0  : x, v); v
    end
end

# Pre-interpolate the observed final profile onto the model x-grid for RMSTE
const XFRF_MOD_NODES = XFRF_REF .- X_CSHORE
const Z_OBS_FINAL = [linear_interp(SV_NP1.x_frf, SV_NP1.z, x) for x in XFRF_MOD_NODES]
const IANGLE = maximum(abs, ANG_BC) > 1.0 ? 1 : 0

@printf("  Grid: %d nodes,  forcing: %d BC windows,  iangle=%d\n\n",
        NP, NBC-1, IANGLE)

# ── 2. Single-segment runner ──────────────────────────────────────────────────
function run_segment(effb, efff, slp, blp, facSK)
    grain_m = GRAIN_CLASSES_MM .* 1e-3
    mf = MultifractionConfig(
        grain_sizes = grain_m,
        nlayers = 3, layer_thickness = 0.3, porosity = POROSITY,
        initial_fractions = fill(1.0/length(grain_m), length(grain_m)),
        initial_fractions_spatial = FRACS,
    )
    sed = make_sediment(d50 = 0.00025, sporo = POROSITY,
                        effb = effb, efff = efff, slp = slp, blp = blp)
    cfg = build_config(
        dx            = DX,
        bathymetry_x  = X_CSHORE,
        bathymetry_z  = copy(Z_INIT),
        friction      = 0.003,
        timebc        = TIMEBC,
        hrmsbc        = copy(HRMS_BC),
        tpbc          = TP_BC,
        wangbc        = ANG_BC,
        swlbc         = SWL_BC,
        options       = OptionFlags(
            iprofl = 1,
            iangle = IANGLE,
            iover  = 1,
            iasym  = 1,
            iroll  = 1,
        ),
        sediment      = sed,
        multifraction = mf,
        rcrest        = maximum(Z_INIT),
        facSK         = facSK,
        max_dzb_per_step = 0.05,
    )
    state = run_simulation!(cfg)
    jm    = state.jmax[1]
    z_mod = state.zb[1:jm, 1]
    z_obs = Z_OBS_FINAL[1:jm]
    z_ini = Z_INIT[1:jm]
    # Overlap mask — only compare where both surveys had data
    x_overlap_lo = max(minimum(SV_N.x_frf),   minimum(SV_NP1.x_frf))
    x_overlap_hi = min(maximum(SV_N.x_frf),   maximum(SV_NP1.x_frf))
    xfrf = XFRF_MOD_NODES[1:jm]
    mask = (xfrf .>= x_overlap_lo) .& (xfrf .<= x_overlap_hi)
    z_mod_m = copy(z_mod); z_mod_m[.!mask] .= NaN
    z_obs_m = copy(z_obs); z_obs_m[.!mask] .= NaN
    z_ini_m = copy(z_ini); z_ini_m[.!mask] .= NaN
    r = rmste(z_ini_m, z_obs_m, z_mod_m, DX)
    profile_rmse = let v = mask
        sqrt(mean((z_mod[v] .- z_obs[v]).^2))
    end
    return r, profile_rmse, z_mod
end

# ── 3. Baseline run ───────────────────────────────────────────────────────────
println("Running baseline (default parameters) …")
t_base = @elapsed begin
    base_rmste, base_rmse, _ = run_segment(0.003, 0.003, 0.45, 0.001, 1.0)
end
@printf("  Baseline RMSTE = %.4f m²   RMSE = %.3f m   (%.1f s)\n\n",
        base_rmste, base_rmse, t_base)

# ── 4. GA fitness ─────────────────────────────────────────────────────────────
const EVAL_COUNT   = Ref(0)
const BEST_FITNESS = Ref(Inf)
const BEST_PARAMS  = Ref(zeros(5))

function fitness(p::Vector{Float64})
    EVAL_COUNT[] += 1; eid = EVAL_COUNT[]
    effb, efff, slp, blp, facSK = p
    local te, re
    try
        te, re, _ = run_segment(effb, efff, slp, blp, facSK)
    catch e
        @printf("  [%04d] CRASHED — %s\n", eid, sprint(showerror, e))
        flush(stdout)
        return 999.0
    end
    isnan(te) && return 999.0
    is_best = te < BEST_FITNESS[]
    if is_best
        BEST_FITNESS[] = te
        BEST_PARAMS[]  = copy(p)
    end
    @printf("  [%04d] effb=%7.5f efff=%7.5f slp=%5.3f blp=%8.6f facSK=%5.3f | RMSTE=%7.4f m²  RMSE=%6.3f m%s\n",
            eid, effb, efff, slp, blp, facSK, te, re, is_best ? "  ★" : "")
    flush(stdout)
    return te
end

# ── 5. Run GA ─────────────────────────────────────────────────────────────────
#        effb      efff      slp    blp      facSK
lower = [5e-4,    1e-5,    0.01,  1e-5,    0.10]
upper = [0.030,   0.060,   1.20,  8e-3,    3.00]
pnames = ["effb", "efff", "slp", "blp", "facSK"]

println("=" ^ 70)
println("  Starting GA optimisation")
for (n, lo, hi) in zip(pnames, lower, upper)
    @printf("    %-6s ∈ [%g, %g]\n", n, lo, hi)
end
println("=" ^ 70)
flush(stdout)

result = Evolutionary.optimize(
    fitness,
    BoxConstraints(lower, upper),
    GA(populationSize  = GA_POP,
       crossoverRate   = 0.8,
       mutationRate    = 0.20,
       selection       = tournament(3),
       crossover       = intermediate(0.5),
       mutation        = gaussian(0.3)),
    Evolutionary.Options(iterations=GA_GEN, show_trace=false, store_trace=false),
)

# ── 6. Results & comparison plot ──────────────────────────────────────────────
best     = Evolutionary.minimizer(result)
best_fit = Evolutionary.minimum(result)

println("\n" * "=" ^ 70)
println("  GA RESULTS")
println("=" ^ 70)
@printf("  Baseline RMSTE : %.4f m²\n", base_rmste)
@printf("  Best RMSTE     : %.4f m²   (improvement: %.1f%%)\n",
        best_fit, 100*(base_rmste - best_fit)/base_rmste)
for (n, v) in zip(pnames, best)
    @printf("    %-6s = %.6g\n", n, v)
end
@printf("  Total evaluations: %d\n", EVAL_COUNT[])

# Save best parameters
param_file = joinpath(OUTDIR, "ga_best_params_seg$(SEG_START)_$(SEG_END).txt")
open(param_file, "w") do io
    println(io, "# FRF Duck $(WINDOW) GA calibration — segment $DATE_START → $DATE_END")
    println(io, "# Fitness = RMSTE (Bosboom & Reniers 2011)")
    @printf(io, "baseline_rmste_m2 = %.6f\n", base_rmste)
    @printf(io, "best_rmste_m2     = %.6f\n", best_fit)
    for (n, v) in zip(pnames, best); println(io, "$n = $v"); end
end
println("Saved → $param_file")

# Re-run best to get z_mod for the final plot
_, best_rmse_final, z_mod_best = run_segment(best...)
_, _, z_mod_base = run_segment(0.003, 0.003, 0.45, 0.001, 1.0)

# Convert model coordinates to xFRF for plotting
jm_best = let
    cfg_tmp = build_config(
        dx=DX, bathymetry_x=X_CSHORE, bathymetry_z=copy(Z_INIT),
        friction=0.003, timebc=TIMEBC, hrmsbc=copy(HRMS_BC),
        tpbc=TP_BC, wangbc=ANG_BC, swlbc=SWL_BC,
        options=OptionFlags(iprofl=1,iangle=IANGLE,iover=1,iasym=1,iroll=1),
        sediment=make_sediment(d50=0.00025,sporo=POROSITY),
        multifraction=MultifractionConfig(
            grain_sizes=GRAIN_CLASSES_MM.*1e-3, nlayers=3,
            layer_thickness=0.3, porosity=POROSITY,
            initial_fractions=fill(1/6,6),
            initial_fractions_spatial=FRACS),
        rcrest=maximum(Z_INIT), facSK=1.0, max_dzb_per_step=0.05)
    state_tmp = run_simulation!(cfg_tmp)
    state_tmp.jmax[1]
end

xfrf_plot = XFRF_MOD_NODES[1:jm_best]

# Resample observed profiles to the same x-grid
z_init_plot = [linear_interp(SV_N.x_frf,   SV_N.z,   x) for x in xfrf_plot]
z_obs_plot  = [linear_interp(SV_NP1.x_frf, SV_NP1.z, x) for x in xfrf_plot]

z_mod_base_plot = z_mod_base[1:jm_best]
z_mod_best_plot = z_mod_best[1:jm_best]

# Compute RMSTE for plotting (on full overlap)
x_olo = max(minimum(SV_N.x_frf),   minimum(SV_NP1.x_frf))
x_ohi = min(maximum(SV_N.x_frf),   maximum(SV_NP1.x_frf))
mask = (xfrf_plot .>= x_olo) .& (xfrf_plot .<= x_ohi)
z_mb = copy(z_mod_base_plot); z_mb[.!mask] .= NaN
z_mo = copy(z_mod_best_plot); z_mo[.!mask] .= NaN
z_ob = copy(z_obs_plot);      z_ob[.!mask] .= NaN
z_in = copy(z_init_plot);     z_in[.!mask] .= NaN

rmste_base_plot = rmste(z_in, z_ob, z_mb, DX)
rmste_best_plot = rmste(z_in, z_ob, z_mo, DX)
rmse_base_plot  = sqrt(mean((z_mb[mask] .- z_ob[mask]).^2))
rmse_best_plot  = sqrt(mean((z_mo[mask] .- z_ob[mask]).^2))

println("\nPlotting …")
fig = CM.Figure(size=(1300, 900), backgroundcolor=:white)

# Panel A: profile comparison
ax1 = CM.Axis(fig[1, 1:2],
    xlabel="xFRF (m)", ylabel="Elevation (m NAVD88)",
    title=@sprintf("Profile comparison  —  %s → %s", DATE_START, DATE_END))
CM.lines!(ax1, xfrf_plot, z_init_plot; color=:steelblue, linewidth=2,
          linestyle=:dash, label="Obs start  $(DATE_START)")
CM.lines!(ax1, xfrf_plot, z_obs_plot;  color=:steelblue, linewidth=2.5,
          label="Obs end    $(DATE_END)")
CM.lines!(ax1, xfrf_plot, z_mod_base_plot; color=(:firebrick,0.6), linewidth=2,
          linestyle=:dash,
          label=@sprintf("Model baseline  RMSE=%.3f m  RMSTE=%.3f m²",
                         rmse_base_plot, rmste_base_plot))
CM.lines!(ax1, xfrf_plot, z_mod_best_plot; color=:firebrick, linewidth=2.5,
          label=@sprintf("Model GA best   RMSE=%.3f m  RMSTE=%.3f m²",
                         rmse_best_plot, rmste_best_plot))
CM.hlines!(ax1, [0.0]; color=(:black,0.3), linewidth=0.8)
CM.axislegend(ax1; position=:lt, labelsize=10)
CM.ylims!(ax1, -6.0, 4.0)

# Panel B: error profiles
ax2 = CM.Axis(fig[2, 1:2],
    xlabel="xFRF (m)", ylabel="Δz or error  (m)",
    title="Bed-change and model error")
CM.hlines!(ax2, [0.0]; color=(:black,0.4), linewidth=0.8)
CM.lines!(ax2, xfrf_plot, z_obs_plot  .- z_init_plot; color=:steelblue, linewidth=2,
          label="Obs Δz")
CM.lines!(ax2, xfrf_plot, z_mod_base_plot .- z_init_plot; color=(:firebrick,0.5),
          linewidth=1.8, linestyle=:dash, label="Baseline Δz")
CM.lines!(ax2, xfrf_plot, z_mod_best_plot .- z_init_plot; color=:firebrick,
          linewidth=2.0, label="GA best Δz")
CM.axislegend(ax2; position=:lt, labelsize=10)

# Panel C: transport error q(x)
valid_m = .!isnan.(z_ob)
q_err_base = cumsum((z_mb .- z_ob) .* valid_m) .* DX .* (1-POROSITY)
q_err_best = cumsum((z_mo .- z_ob) .* valid_m) .* DX .* (1-POROSITY)
ax3 = CM.Axis(fig[3, 1:2],
    xlabel="xFRF (m)", ylabel="Cumulative q-error  (m²)",
    title="Implied transport residual ε_q(x)")
CM.hlines!(ax3, [0.0]; color=(:black,0.4), linewidth=0.8)
CM.lines!(ax3, xfrf_plot, q_err_base; color=(:firebrick,0.5), linewidth=1.8,
          linestyle=:dash, label=@sprintf("Baseline RMSTE=%.3f m²", rmste_base_plot))
CM.lines!(ax3, xfrf_plot, q_err_best; color=:firebrick, linewidth=2.0,
          label=@sprintf("GA best  RMSTE=%.3f m²", rmste_best_plot))
CM.axislegend(ax3; position=:lt, labelsize=10)

CM.Label(fig[0, 1:2],
    @sprintf("FRF Duck — y≈960 m — dunex2020  seg %s→%s  GA calibration  (Pop=%d Gen=%d)",
             SEG_START, SEG_END, GA_POP, GA_GEN),
    fontsize=15, halign=:center)

outfile = joinpath(OUTDIR, "ga_calibration_seg$(SEG_START)_$(SEG_END).png")
CM.save(outfile, fig; px_per_unit=2)
println("wrote $outfile")
println("\nDone.")
