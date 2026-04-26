#!/usr/bin/env julia
#=============================================================================
sedex2_calibrate_ga.jl — joint GA calibration of CSHORE sediment-transport
parameters against the SEDEX2 Line 17 + Line 29 morphology surveys.

Optimises 4 parameters (Ruessink breaking γ stays on, d50 spatial 0.10→0.18mm
stays fixed):
    1. effb — breaking-wave bedload efficiency           [0.001, 0.020]
    2. efff — friction-driven bedload efficiency         [0.001, 0.050]
    3. slp  — suspended-load slope-bias parameter        [0.10,  1.00]
    4. blp  — bedload parameter                          [1e-4,  5e-3]

Fitness = mean of the two profile RMSEs (Line 17 + Line 29) over their active
(jmax) grids on 2016-09-08.  We calibrate jointly so the parameters generalise
across the two transects rather than overfit one.

Mirrors the structure of /Users/ncohn/Documents/Canada/Kugluktuk/PCB/Model_Inputs/
calibrate_thermal_ga.jl (Evolutionary.jl GA, pop × gen sweep, fitness logged
per evaluation).
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
using Evolutionary
using MAT, Printf, Statistics, Dates

# ============================================================================
# 0. CONFIG
# ============================================================================
const SEDEX_DIR  = "/Users/ncohn/Documents/CSHORE/SEDEX2"
const OUTDIR     = joinpath(@__DIR__, "movie_output", "sedex2_calibration")
mkpath(OUTDIR)

const DX           = 1.0
const SMOOTH_WIN_M = 25.0
const SEAWARD_DEPTH = -9.0
const D_FINE, D_COARSE = 0.10e-3, 0.18e-3

const POP = parse(Int, get(ENV, "GA_POP", "10"))
const GEN = parse(Int, get(ENV, "GA_GEN", "12"))

# ============================================================================
# 1. PROFILE LOADER (matches sedex2_hindcast.jl)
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
            s += kernel[k + half + 1] * zg[j]
            w += kernel[k + half + 1]
        end
        zsm[i] = s / w
    end
    idx_sea = findfirst(zi -> zi ≥ seaward_depth, zsm)
    idx_sea === nothing && (idx_sea = 1)
    xg = xg[idx_sea:end] .- xg[idx_sea]
    zsm = zsm[idx_sea:end]
    return xg, zsm
end

function load_profile(line)
    f = joinpath(SEDEX_DIR, "SEDEX_Line$(lpad(line,2,'0'))_bathytopo_time_interp.mat")
    m = MAT.matread(f)
    xraw = vec(Float64.(m["morph"]["xz_xdata"]))
    zall = Float64.(m["morph"]["xz_zdata_interp"])
    x_init, z_init = uniform_profile(xraw, zall[1, :], DX;
        smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
    x_fin, z_fin = uniform_profile(xraw, zall[end, :], DX;
        smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
    z_final_on_init = [CSHORE.interp1(x_fin, z_fin, xi) for xi in x_init]
    return (x=x_init, z_init=z_init, z_final=z_final_on_init,
            dn0=m["morph"]["xzdates"][1], dn1=m["morph"]["xzdates"][end])
end

# ============================================================================
# 2. FORCING (windsurf 10-yr file — explicit Hs/Tp/Tide labels)
# ============================================================================
function load_forcing(dn_first, dn_last)
    ws = MAT.matread(joinpath(SEDEX_DIR, "windsurf_sedex_10year_22march2017.mat"))
    t  = vec(Float64.(ws["Times"]))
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

println("Loading SEDEX2 profiles & forcing …")
const L17 = load_profile("17")
const L29 = load_profile("29")
const F17 = load_forcing(L17.dn0, L17.dn1)
const F29 = load_forcing(L29.dn0, L29.dn1)
@printf("Line 17: np=%d  forcing=%d hr\n", length(L17.x), length(F17.timebc))
@printf("Line 29: np=%d  forcing=%d hr\n", length(L29.x), length(F29.timebc))

# Pre-build per-line spatial-grain-fraction matrices (depend only on z_init)
function build_frac(z)
    zmin, zmax = minimum(z), maximum(z)
    w = clamp.((z .- zmin) ./ (zmax - zmin), 0.0, 1.0)
    return hcat(1.0 .- w, w)
end
const FRAC17 = build_frac(L17.z_init)
const FRAC29 = build_frac(L29.z_init)

# ============================================================================
# 2b. RMSTE — Bosboom & Reniers transport-equivalent error metric
#
# Avoids the "double-penalty" of profile RMSE (a small bar mislocation gets
# counted twice — once where the model places the bar and once where the
# observation has it).  Integrate the per-node bed-change residual outward
# from the offshore boundary (where q≈0 by mass-conservation) to get an
# implied cross-shore transport residual; RMSE that.
#
#   ε_q(x) = (1-p) · Σ_{x'≤x} [(z_mod(x') - z_init(x')) -
#                              (z_obs(x') - z_init(x'))] · Δx
#         = (1-p) · Σ_{x'≤x} [z_mod(x') - z_obs(x')] · Δx
#   RMSTE = sqrt( mean( ε_q² ) )                        [m² ; volumetric]
# ============================================================================
const POROSITY_RMSTE = 0.4
function rmste(z_init::AbstractVector, z_obs::AbstractVector,
               z_mod::AbstractVector, dx::Real; porosity::Real=POROSITY_RMSTE)
    valid = .!(isnan.(z_obs) .| isnan.(z_mod) .| isnan.(z_init))
    !any(valid) && return NaN
    resid = (z_mod .- z_obs) .* valid          # zero where invalid
    q_err = (1 - porosity) .* cumsum(resid) .* dx
    return sqrt(mean(q_err[valid] .^ 2))
end

# ============================================================================
# 3. PER-LINE RUN HELPER
# ============================================================================
function run_line(line; effb, efff, slp, blp)
    P, F, frac = if line == 17
        (L17, F17, FRAC17)
    else
        (L29, F29, FRAC29)
    end
    d50_eff = D_FINE .* (1 .- frac[:, 2]) .+ D_COARSE .* frac[:, 2]
    sed = make_sediment(d50=mean(d50_eff), effb=effb, efff=efff, slp=slp,
                        blp=blp, tanphi=0.63)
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
        gamma=0.78, gamma_method=:ruessink2003,
        gamma_a=0.76, gamma_b=0.29, gamma_min=0.35, gamma_max=0.90)
    state = run_simulation!(cfg)              # NO NetCDF output during GA
    jmax  = state.jmax[1]
    z_mod = state.zb[1:jmax, 1]
    z_obs = P.z_final[1:jmax]
    z_ini = P.z_init[1:jmax]
    valid = .!(isnan.(z_obs) .| isnan.(z_mod))
    !any(valid) && return (NaN, NaN)
    profile_rmse = sqrt(mean((z_mod[valid] .- z_obs[valid]) .^ 2))
    rmste_val    = rmste(z_ini, z_obs, z_mod, DX)
    return (profile_rmse, rmste_val)
end

# ============================================================================
# 4. FITNESS
# ============================================================================
const EVAL_COUNT   = Ref(0)
const BEST_FITNESS = Ref(Inf)

function fitness(p::Vector{Float64})
    EVAL_COUNT[] += 1; eid = EVAL_COUNT[]
    effb, efff, slp_v, blp_v = p
    local r17_rmse, r29_rmse, r17_te, r29_te
    try
        r17_rmse, r17_te = run_line(17; effb=effb, efff=efff, slp=slp_v, blp=blp_v)
        r29_rmse, r29_te = run_line(29; effb=effb, efff=efff, slp=slp_v, blp=blp_v)
    catch e
        @printf("  [%03d] CRASHED  effb=%.4g efff=%.4g slp=%.3f blp=%.4g  err=%s\n",
            eid, effb, efff, slp_v, blp_v, sprint(showerror, e))
        flush(stdout)
        return 999.0
    end
    # Fitness = mean RMSTE across both lines (Bosboom transport error, m²).
    f = (r17_te + r29_te) / 2
    is_best = f < BEST_FITNESS[]
    is_best && (BEST_FITNESS[] = f)
    star = is_best ? "  *BEST*" : ""
    @printf("  [%03d] effb=%.4f efff=%.4f slp=%.3f blp=%.5f | RMSE L17=%.3f L29=%.3f | RMSTE L17=%.2f L29=%.2f m² | fit=%.3f%s\n",
        eid, effb, efff, slp_v, blp_v,
        r17_rmse, r29_rmse, r17_te, r29_te, f, star)
    flush(stdout)
    return f
end

# ============================================================================
# 5. RUN GA
# ============================================================================
#       [effb,   efff,    slp,    blp]
lower = [0.0005, 1e-5,    0.01,   1e-5]
upper = [0.030,  0.060,   1.20,   8e-3]
pnames = ["effb", "efff", "slp", "blp"]

println("\n" * "=" ^ 60)
println("  SEDEX2 GA CALIBRATION — joint Line 17 + Line 29")
for (n, lo, hi) in zip(pnames, lower, upper)
    @printf("    %-5s ∈ [%g, %g]\n", n, lo, hi)
end
println("  Pop=$POP  Gen=$GEN  → up to ~$(POP*GEN) evaluations")
println("=" ^ 60)
flush(stdout)

result = Evolutionary.optimize(
    fitness,
    BoxConstraints(lower, upper),
    GA(populationSize=POP, crossoverRate=0.8, mutationRate=0.20,
       selection=tournament(3), crossover=intermediate(0.5),
       mutation=gaussian(0.3)),
    Evolutionary.Options(iterations=GEN, show_trace=true, store_trace=true),
)

# ============================================================================
# 6. RESULTS
# ============================================================================
best     = Evolutionary.minimizer(result)
best_fit = Evolutionary.minimum(result)
println("\n" * "=" ^ 60)
println("  GA RESULTS")
println("=" ^ 60)
@printf("  Best joint RMSTE    : %.4f m² (Bosboom transport error)\n", best_fit)
@printf("    effb              : %.5f\n", best[1])
@printf("    efff              : %.5f\n", best[2])
@printf("    slp               : %.4f\n", best[3])
@printf("    blp               : %.6f\n", best[4])
println("  Total evaluations    : $(EVAL_COUNT[])")

open(joinpath(OUTDIR, "ga_best_params.txt"), "w") do io
    println(io, "# SEDEX2 joint GA calibration (Line 17 + Line 29)")
    println(io, "# Ruessink γ on; d50 graded 0.10→0.18 mm")
    println(io, "fitness_joint_rmste_m2 = $best_fit")
    for (n, v) in zip(pnames, best); println(io, "$n = $v"); end
end
println("\nSaved best params → $(joinpath(OUTDIR, "ga_best_params.txt"))")
