#!/usr/bin/env julia
#=============================================================================
sedex2_brute_force.jl — 100-run Monte Carlo sweep of CSHORE sediment-
transport parameters for SEDEX2 Line 17.

Fixed: gamma = 0.42 (constant, Ruessink OFF)

Random (log-uniform) parameter ranges centred on user-specified targets:
  effb  ~ 0.08    range [0.020, 0.250]   breaking-wave bedload efficiency
  efff  ~ 0.030   range [0.005, 0.120]   friction bedload efficiency
  slp   ~ 0.010   range [0.002, 0.060]   suspended-load slope bias
  blp   ~ 0.003   range [0.0005, 0.015]  bedload parameter

All four parameters drawn independently from a log-uniform distribution
(uniform in log10 space) so that each order-of-magnitude sub-interval is
equally represented.

Outputs (per run):
  <OUTDIR>/run_XXXX.mat   — x, z_init, z_mod, z_meas, params, skill metrics
  <OUTDIR>/summary.mat    — all 100 param sets + metrics stacked in arrays
  <OUTDIR>/brute_force.log — human-readable table of every run
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
using MAT, Printf, Statistics, Random

# ============================================================================
# 0. CONFIG
# ============================================================================
const SEDEX_DIR     = "/Users/ncohn/Documents/CSHORE/SEDEX2"
const OUTDIR        = joinpath(@__DIR__, "movie_output", "sedex2_brute_force")
mkpath(OUTDIR)

const DX            = 1.0
const SMOOTH_WIN_M  = 25.0
const SEAWARD_DEPTH = -9.0
const D_FINE, D_COARSE = 0.10e-3, 0.18e-3
const FIXED_GAMMA   = 0.42
const N_RUNS        = 100
const RNG_SEED      = 42

# Log-uniform sampling bounds  [lo, hi]  — centred on user targets
const BOUNDS = (
    effb = (0.020,  0.250),
    efff = (0.005,  0.120),
    slp  = (0.002,  0.060),
    blp  = (0.0005, 0.015),
)

# ============================================================================
# 1. PROFILE + FORCING LOADERS
# ============================================================================
function uniform_profile(xraw, zraw, dx; smooth_win_m, seaward_depth)
    xs = xraw[1] .- xraw
    zs = copy(zraw)
    iok = findall(!isnan, zs)
    isempty(iok) && error("all-NaN profile")
    xs = xs[iok]; zs = zs[iok]
    xg = collect(xs[1]:dx:xs[end])
    zg = [CSHORE.interp1(xs, zs, xi) for xi in xg]
    σ = max(smooth_win_m / dx / (2 * sqrt(2 * log(2))), 1e-3)
    half = round(Int, 3σ)
    kernel = [exp(-0.5 * (i/σ)^2) for i in -half:half]
    kernel ./= sum(kernel)
    n = length(zg); zsm = similar(zg)
    for i in 1:n
        s = 0.0; w = 0.0
        for k in -half:half
            j = clamp(i + k, 1, n)
            s += kernel[k + half + 1] * zg[j]; w += kernel[k + half + 1]
        end
        zsm[i] = s / w
    end
    idx_sea = findfirst(zi -> zi ≥ seaward_depth, zsm)
    idx_sea === nothing && (idx_sea = 1)
    xg = xg[idx_sea:end] .- xg[idx_sea]
    return xg, zsm[idx_sea:end]
end

function load_line17()
    f = joinpath(SEDEX_DIR, "SEDEX_Line17_bathytopo_time_interp.mat")
    m = MAT.matread(f)
    xraw = vec(Float64.(m["morph"]["xz_xdata"]))
    zall = Float64.(m["morph"]["xz_zdata_interp"])
    x_init, z_init = uniform_profile(xraw, zall[1,   :], DX;
        smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
    x_fin,  z_fin  = uniform_profile(xraw, zall[end, :], DX;
        smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
    z_final = [CSHORE.interp1(x_fin, z_fin, xi) for xi in x_init]
    return (x=x_init, z_init=z_init, z_final=z_final,
            dn0=m["morph"]["xzdates"][1], dn1=m["morph"]["xzdates"][end])
end

function load_forcing(dn_first, dn_last)
    ws  = MAT.matread(joinpath(SEDEX_DIR, "windsurf_sedex_10year_22march2017.mat"))
    t   = vec(Float64.(ws["Times"]))
    idx = findall(τ -> dn_first ≤ τ ≤ dn_last, t)
    Hs   = vec(Float64.(ws["Hs"]))[idx]
    Tp   = vec(Float64.(ws["Tp"]))[idx]
    Tide = vec(Float64.(ws["Tide"]))[idx]
    Hs   .= ifelse.(isnan.(Hs),   0.0, max.(Hs, 0.0))
    Tp   .= ifelse.((isnan.(Tp)) .| (Tp .≤ 0.0), 6.0, clamp.(Tp, 3.0, 18.0))
    Tide .= ifelse.(isnan.(Tide), 0.0, Tide)
    timebc = ((t[idx] .- t[idx][1]) .* 86400.0) .|> Float64
    return (timebc=timebc, hrmsbc=Hs ./ sqrt(2), tpbc=Tp, swlbc=Tide)
end

# ============================================================================
# 2. SKILL METRICS
# ============================================================================
function skill_metrics(z_init, z_obs, z_mod, dx; porosity=0.4)
    valid = .!isnan.(z_obs) .& .!isnan.(z_mod) .& .!isnan.(z_init)
    !any(valid) && return (rmse=NaN, bias=NaN, bss=NaN, rmste=NaN, n_valid=0)

    err   = z_mod[valid] .- z_obs[valid]
    rmse  = sqrt(mean(err .^ 2))
    bias  = mean(err)

    ss_res = sum((z_mod[valid]  .- z_obs[valid]) .^ 2)
    ss_ref = sum((z_init[valid] .- z_obs[valid]) .^ 2)
    bss    = ss_ref > 0 ? 1.0 - ss_res / ss_ref : NaN

    resid  = (z_mod .- z_obs) .* valid
    q_err  = (1 - porosity) .* cumsum(resid) .* dx
    rmste  = sqrt(mean(q_err[valid] .^ 2))

    return (rmse=rmse, bias=bias, bss=bss, rmste=rmste, n_valid=count(valid))
end

# ============================================================================
# 3. SINGLE RUN
# ============================================================================
function run_case(P, F, frac; effb, efff, slp, blp)
    d50_eff = D_FINE .* (1 .- frac[:, 2]) .+ D_COARSE .* frac[:, 2]
    sed = make_sediment(d50=mean(d50_eff), effb=effb, efff=efff,
                        slp=slp, blp=blp, tanphi=0.63)
    mf  = MultifractionConfig(
            grain_sizes=[D_FINE, D_COARSE],
            initial_fractions=[0.5, 0.5],
            initial_fractions_spatial=frac,
            nlayers=3, layer_thickness=0.2, porosity=0.4, n_pickup_smooth=15)
    cfg = build_config(
        dx=DX, bathymetry_x=P.x, bathymetry_z=copy(P.z_init),
        friction=0.015,
        timebc=F.timebc, tpbc=F.tpbc, hrmsbc=copy(F.hrmsbc), swlbc=F.swlbc,
        options=OptionFlags(iprofl=1),
        sediment=sed, multifraction=mf,
        gamma=FIXED_GAMMA, gamma_method=:constant)
    state = run_simulation!(cfg)
    jmax  = state.jmax[1]
    return state.zb[1:jmax, 1], jmax
end

# ============================================================================
# 4. LOAD DATA
# ============================================================================
println("Loading Line 17 profile & forcing …")
P  = load_line17()
F  = load_forcing(P.dn0, P.dn1)
np = length(P.x)
zmin, zmax = minimum(P.z_init), maximum(P.z_init)
w    = clamp.((P.z_init .- zmin) ./ (zmax - zmin), 0.0, 1.0)
FRAC = hcat(1.0 .- w, w)
@printf("  np=%d  forcing=%d hr\n\n", np, length(F.timebc))

# ============================================================================
# 5. GENERATE RANDOM PARAMETER SETS (log-uniform)
# ============================================================================
rng = Random.MersenneTwister(RNG_SEED)

function log_uniform(rng, lo, hi, n)
    exp.(log(lo) .+ rand(rng, n) .* (log(hi) - log(lo)))
end

effb_v = log_uniform(rng, BOUNDS.effb..., N_RUNS)
efff_v = log_uniform(rng, BOUNDS.efff..., N_RUNS)
slp_v  = log_uniform(rng, BOUNDS.slp...,  N_RUNS)
blp_v  = log_uniform(rng, BOUNDS.blp...,  N_RUNS)

println("Parameter ranges (log-uniform):")
@printf("  effb  ∈ [%.4g, %.4g]   centre target = 0.080\n", BOUNDS.effb...)
@printf("  efff  ∈ [%.4g, %.4g]   centre target = 0.030\n", BOUNDS.efff...)
@printf("  slp   ∈ [%.4g, %.4g]   centre target = 0.010\n", BOUNDS.slp...)
@printf("  blp   ∈ [%.4g, %.4g]   centre target = 0.003\n", BOUNDS.blp...)
@printf("  gamma = %.2f (fixed, constant)\n\n", FIXED_GAMMA)

# ============================================================================
# 6. RUN ALL CASES
# ============================================================================
# Pre-allocate summary arrays
all_effb  = zeros(N_RUNS); all_efff  = zeros(N_RUNS)
all_slp   = zeros(N_RUNS); all_blp   = zeros(N_RUNS)
all_rmse  = fill(NaN, N_RUNS); all_bias  = fill(NaN, N_RUNS)
all_bss   = fill(NaN, N_RUNS); all_rmste = fill(NaN, N_RUNS)
all_jmax  = zeros(Int, N_RUNS)
# Store full profiles (np × N_RUNS); pad with NaN beyond jmax
all_zmod  = fill(NaN, np, N_RUNS)

log_path = joinpath(OUTDIR, "brute_force.log")
log_io   = open(log_path, "w")
header   = @sprintf("%-6s  %-10s  %-10s  %-8s  %-10s  %6s  %7s  %7s  %6s  %8s\n",
    "run", "effb", "efff", "slp", "blp", "jmax", "RMSE", "bias", "BSS", "RMSTE")
print(log_io, header)
print(header)
flush(stdout); flush(log_io)

for i in 1:N_RUNS
    effb = effb_v[i]; efff = efff_v[i]
    slp  = slp_v[i];  blp  = blp_v[i]
    all_effb[i] = effb; all_efff[i] = efff
    all_slp[i]  = slp;  all_blp[i]  = blp

    @printf("[%03d/%d]  effb=%.5f  efff=%.5f  slp=%.4f  blp=%.6f … ",
            i, N_RUNS, effb, efff, slp, blp)
    flush(stdout)
    t0 = time()

    zb, jm = try
        run_case(P, F, FRAC; effb=effb, efff=efff, slp=slp, blp=blp)
    catch e
        println("CRASHED: $(sprint(showerror, e))")
        continue
    end

    dt = time() - t0
    all_jmax[i] = jm
    all_zmod[1:jm, i] = zb

    # Skill on the active grid
    z_obs_trim = P.z_final[1:jm]
    z_ini_trim = P.z_init[1:jm]
    sk = skill_metrics(z_ini_trim, z_obs_trim, zb, DX)
    all_rmse[i]  = sk.rmse;  all_bias[i]  = sk.bias
    all_bss[i]   = sk.bss;   all_rmste[i] = sk.rmste

    @printf("done (%.1fs)  RMSE=%.3f  BSS=%+.3f  RMSTE=%.2f\n",
            dt, sk.rmse, sk.bss, sk.rmste)
    flush(stdout)

    # Log line
    logline = @sprintf("%-6d  %-10.5g  %-10.5g  %-8.4f  %-10.6f  %6d  %7.3f  %+7.3f  %6.3f  %8.2f\n",
        i, effb, efff, slp, blp, jm, sk.rmse, sk.bias, sk.bss, sk.rmste)
    print(log_io, logline); flush(log_io)

    # Per-run .mat file
    # z_mod padded to full np length with NaN beyond jmax
    z_mod_full = fill(NaN, np)
    z_mod_full[1:jm] = zb
    run_mat = joinpath(OUTDIR, @sprintf("run_%04d.mat", i))
    MAT.matwrite(run_mat, Dict(
        "x"       => P.x,
        "z_init"  => P.z_init,
        "z_mod"   => z_mod_full,
        "z_meas"  => P.z_final,
        "dx"      => DX,
        "jmax"    => Float64(jm),
        "effb"    => effb,
        "efff"    => efff,
        "slp"     => slp,
        "blp"     => blp,
        "gamma"   => FIXED_GAMMA,
        "rmse"    => sk.rmse,
        "bias"    => sk.bias,
        "bss"     => sk.bss,
        "rmste"   => sk.rmste,
        "n_valid" => Float64(sk.n_valid),
    ))
end

close(log_io)

# ============================================================================
# 7. SUMMARY .mat — all runs in one file for easy MATLAB post-processing
# ============================================================================
# Sort by RMSTE for convenience (NaN-safe)
order = sortperm(all_rmste, rev=false, by=x -> isnan(x) ? Inf : x)

summary_path = joinpath(OUTDIR, "summary.mat")
MAT.matwrite(summary_path, Dict(
    # Parameter arrays  (N_RUNS × 1)
    "effb"      => all_effb,
    "efff"      => all_efff,
    "slp"       => all_slp,
    "blp"       => all_blp,
    "gamma"     => fill(FIXED_GAMMA, N_RUNS),
    # Skill metrics
    "rmse"      => all_rmse,
    "bias"      => all_bias,
    "bss"       => all_bss,
    "rmste"     => all_rmste,
    "jmax"      => Float64.(all_jmax),
    # Profiles  (np × N_RUNS)
    "x"         => P.x,
    "z_init"    => P.z_init,
    "z_meas"    => P.z_final,
    "z_mod_all" => all_zmod,
    # Sort index (1-based, best RMSTE first)
    "rank_by_rmste" => Float64.(order),
    # Metadata
    "fixed_gamma"   => FIXED_GAMMA,
    "dx"            => DX,
    "n_runs"        => Float64(N_RUNS),
    "rng_seed"      => Float64(RNG_SEED),
))
println("\nSummary saved → $summary_path")

# ============================================================================
# 8. PRINT TOP-10 BY RMSTE
# ============================================================================
valid_runs = filter(i -> !isnan(all_rmste[i]), 1:N_RUNS)
sort!(valid_runs, by=i -> all_rmste[i])

println("\n" * "="^80)
println("  TOP 10 RUNS BY RMSTE (m²)")
println("="^80)
@printf("  %-5s  %-10s  %-10s  %-8s  %-10s  %7s  %6s  %8s\n",
    "run", "effb", "efff", "slp", "blp", "RMSE", "BSS", "RMSTE")
for i in valid_runs[1:min(10, end)]
    @printf("  %-5d  %-10.5g  %-10.5g  %-8.4f  %-10.6f  %7.3f  %+6.3f  %8.2f\n",
        i, all_effb[i], all_efff[i], all_slp[i], all_blp[i],
        all_rmse[i], all_bss[i], all_rmste[i])
end

println("\nAll outputs in: $OUTDIR")
println("Done.")
