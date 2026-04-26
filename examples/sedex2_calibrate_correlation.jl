#!/usr/bin/env julia
#=============================================================================
sedex2_calibrate_correlation.jl — GA calibration of CSHORE sediment-transport
parameters using bed-change pattern correlation as the loss function.

Loss = 1 − mean(r_L17, r_L29)
where r = Pearson correlation of (z_mod − z_init) vs (z_obs − z_init)
computed over the surf zone (nodes where z_init ≥ SURF_DEPTH_CUTOFF).

Rationale: correlation rewards getting erosion/deposition patterns and bar
positions right, irrespective of overall volume bias.  A model that places a
bar 5 m too far offshore still scores well; RMSE/RMSTE would penalise it
twice (wrong-sign residual on both flanks of the bar).

Fixed:  gamma = 0.42 (constant, Ruessink OFF)

Optimises 4 parameters:
  effb  [0.010, 0.300]  breaking-wave bedload efficiency
  efff  [0.002, 0.150]  friction bedload efficiency
  slp   [0.002, 0.080]  suspended-load slope bias
  blp   [0.0002, 0.020] bedload parameter

Surf-zone cutoff: z_init ≥ -6.0 m  (inner shelf + bar region at Bayocean)
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
using Evolutionary
using MAT, Printf, Statistics, Dates

# ============================================================================
# 0. CONFIG
# ============================================================================
const SEDEX_DIR    = "/Users/ncohn/Documents/CSHORE/SEDEX2"
const OUTDIR       = joinpath(@__DIR__, "movie_output", "sedex2_calibration_corr")
mkpath(OUTDIR)

const DX            = 1.0
const SMOOTH_WIN_M  = 25.0
const SEAWARD_DEPTH = -9.0
const D_FINE, D_COARSE = 0.10e-3, 0.18e-3
const FIXED_GAMMA   = 0.42

# Surf-zone depth threshold: only correlate over nodes shallower than this.
# -6 m captures the shoaling zone and both bar troughs at Bayocean.
const SURF_DEPTH_CUTOFF = -6.0

const POP = parse(Int, get(ENV, "GA_POP", "12"))
const GEN = parse(Int, get(ENV, "GA_GEN", "15"))

# ============================================================================
# 1. PROFILE LOADER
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

function load_profile(line)
    f = joinpath(SEDEX_DIR, "SEDEX_Line$(lpad(line,2,'0'))_bathytopo_time_interp.mat")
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

# ============================================================================
# 2. FORCING
# ============================================================================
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

println("Loading SEDEX2 profiles & forcing …")
const L17 = load_profile("17")
const L29 = load_profile("29")
const F17 = load_forcing(L17.dn0, L17.dn1)
const F29 = load_forcing(L29.dn0, L29.dn1)
@printf("Line 17: np=%d  forcing=%d hr\n", length(L17.x), length(F17.timebc))
@printf("Line 29: np=%d  forcing=%d hr\n", length(L29.x), length(F29.timebc))

function build_frac(z)
    zmin, zmax = minimum(z), maximum(z)
    w = clamp.((z .- zmin) ./ (zmax - zmin), 0.0, 1.0)
    return hcat(1.0 .- w, w)
end
const FRAC17 = build_frac(L17.z_init)
const FRAC29 = build_frac(L29.z_init)

# ============================================================================
# 3. LOSS — bed-change correlation over surf zone
# ============================================================================
"""
    corr_loss(z_init, z_obs, z_mod, surf_mask) -> (loss, r, rmse)

Pearson correlation of modelled vs observed bed change over `surf_mask` nodes.
Returns `loss = 1 − r` (minimise → r → 1).

Falls back to `loss = 1.0` (neutral) when the observed bed change has
negligible variance (flat bottom, no usable signal).
"""
function corr_loss(z_init::AbstractVector, z_obs::AbstractVector,
                   z_mod::AbstractVector, surf_mask::BitVector)
    valid = surf_mask .& .!isnan.(z_obs) .& .!isnan.(z_mod)
    count(valid) < 10 && return (1.0, NaN, NaN)

    dz_obs = (z_obs .- z_init)[valid]
    dz_mod = (z_mod .- z_init)[valid]

    # Guard: if observed bed change is essentially flat, correlation is meaningless
    if std(dz_obs) < 0.01
        return (1.0, NaN, NaN)
    end

    r    = cor(dz_mod, dz_obs)
    # clamp: NaN-safe, keep in [-1, 1]
    r    = isnan(r) ? -1.0 : clamp(r, -1.0, 1.0)
    rmse = sqrt(mean((z_mod[valid] .- z_obs[valid]) .^ 2))
    return (1.0 - r, r, rmse)
end

# Pre-compute surf-zone masks (nodes where z_init ≥ SURF_DEPTH_CUTOFF)
const SURF17 = BitVector(L17.z_init .≥ SURF_DEPTH_CUTOFF)
const SURF29 = BitVector(L29.z_init .≥ SURF_DEPTH_CUTOFF)
@printf("Surf-zone nodes: L17=%d / %d  L29=%d / %d  (z ≥ %.1f m)\n",
    count(SURF17), length(L17.z_init),
    count(SURF29), length(L29.z_init), SURF_DEPTH_CUTOFF)

# ============================================================================
# 4. PER-LINE RUN HELPER
# ============================================================================
function run_line(line; effb, efff, slp, blp)
    P, F, frac, surf = if line == 17
        (L17, F17, FRAC17, SURF17)
    else
        (L29, F29, FRAC29, SURF29)
    end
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
    z_mod = state.zb[1:jmax, 1]
    z_obs = P.z_final[1:jmax]
    z_ini = P.z_init[1:jmax]

    # Surf mask clipped to jmax
    surf_j = surf[1:jmax]

    loss, r, rmse = corr_loss(z_ini, z_obs, z_mod, surf_j)
    return (loss=loss, r=r, rmse=rmse)
end

# ============================================================================
# 5. FITNESS
# ============================================================================
const EVAL_COUNT   = Ref(0)
const BEST_FITNESS = Ref(Inf)

function fitness(p::Vector{Float64})
    EVAL_COUNT[] += 1; eid = EVAL_COUNT[]
    effb, efff, slp_v, blp_v = p
    local res17, res29
    try
        res17 = run_line(17; effb=effb, efff=efff, slp=slp_v, blp=blp_v)
        res29 = run_line(29; effb=effb, efff=efff, slp=slp_v, blp=blp_v)
    catch e
        @printf("  [%03d] CRASHED  effb=%.4g efff=%.4g slp=%.4g blp=%.4g  err=%s\n",
            eid, effb, efff, slp_v, blp_v, sprint(showerror, e))
        flush(stdout)
        return 2.0   # worst possible: r = -1 on both lines
    end

    # Joint fitness: mean correlation loss across both lines
    f = (res17.loss + res29.loss) / 2.0
    is_best = f < BEST_FITNESS[]
    is_best && (BEST_FITNESS[] = f)
    star = is_best ? "  *BEST*" : ""

    r17 = isnan(res17.r) ? NaN : res17.r
    r29 = isnan(res29.r) ? NaN : res29.r
    @printf("  [%03d] effb=%.4f efff=%.4f slp=%.4f blp=%.5f | r L17=%+.3f L29=%+.3f | RMSE L17=%.3f L29=%.3f | fit=%.4f%s\n",
        eid, effb, efff, slp_v, blp_v,
        coalesce(r17, NaN), coalesce(r29, NaN),
        coalesce(res17.rmse, NaN), coalesce(res29.rmse, NaN),
        f, star)
    flush(stdout)
    return f
end

# ============================================================================
# 6. RUN GA
# ============================================================================
#       [effb,   efff,   slp,    blp  ]
lower = [0.010,  0.002,  0.002,  0.0002]
upper = [0.300,  0.150,  0.080,  0.020 ]
pnames = ["effb", "efff", "slp", "blp"]

println("\n" * "=" ^ 70)
println("  SEDEX2 CORRELATION GA — joint Line 17 + Line 29")
println("  Loss: 1 − r(Δz_mod, Δz_obs)  over surf zone (z ≥ $(SURF_DEPTH_CUTOFF) m)")
println("  Fixed: gamma = $FIXED_GAMMA (constant)")
for (n, lo, hi) in zip(pnames, lower, upper)
    @printf("    %-5s ∈ [%g, %g]\n", n, lo, hi)
end
@printf("  Pop=%d  Gen=%d  → up to ~%d evaluations\n", POP, GEN, POP*GEN)
println("=" ^ 70)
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
# 7. RESULTS
# ============================================================================
best     = Evolutionary.minimizer(result)
best_fit = Evolutionary.minimum(result)

println("\n" * "=" ^ 70)
println("  GA RESULTS  (correlation loss = 1 − r)")
println("=" ^ 70)
@printf("  Best joint loss (1−r)  : %.4f  →  mean r = %+.4f\n",
    best_fit, 1.0 - best_fit)
for (n, v) in zip(pnames, best)
    @printf("    %-5s : %.6f\n", n, v)
end
println("  Total evaluations : $(EVAL_COUNT[])")

# Quick RMSTE cross-check on best params for comparison with prior runs
println("\n  Cross-checking best params against RMSTE …")
function rmste(z_init, z_obs, z_mod, dx; porosity=0.4)
    valid = .!(isnan.(z_obs) .| isnan.(z_mod) .| isnan.(z_init))
    !any(valid) && return NaN
    resid = (z_mod .- z_obs) .* valid
    q_err = (1 - porosity) .* cumsum(resid) .* dx
    return sqrt(mean(q_err[valid] .^ 2))
end

for (line, P, F, frac) in [(17, L17, F17, FRAC17), (29, L29, F29, FRAC29)]
    d50_eff = D_FINE .* (1 .- frac[:, 2]) .+ D_COARSE .* frac[:, 2]
    sed = make_sediment(d50=mean(d50_eff),
        effb=best[1], efff=best[2], slp=best[3], blp=best[4], tanphi=0.63)
    mf  = MultifractionConfig(grain_sizes=[D_FINE, D_COARSE],
            initial_fractions=[0.5, 0.5], initial_fractions_spatial=frac,
            nlayers=3, layer_thickness=0.2, porosity=0.4, n_pickup_smooth=15)
    cfg = build_config(dx=DX, bathymetry_x=P.x, bathymetry_z=copy(P.z_init),
        friction=0.015, timebc=F.timebc, tpbc=F.tpbc,
        hrmsbc=copy(F.hrmsbc), swlbc=F.swlbc,
        options=OptionFlags(iprofl=1), sediment=sed, multifraction=mf,
        gamma=FIXED_GAMMA, gamma_method=:constant)
    st   = run_simulation!(cfg)
    jm   = st.jmax[1]
    zb   = st.zb[1:jm, 1]
    zobs = P.z_final[1:jm]; zini = P.z_init[1:jm]
    valid = .!isnan.(zobs) .& .!isnan.(zb)
    rmse_v = sqrt(mean((zb[valid] .- zobs[valid]) .^ 2))
    bss_v  = 1 - sum((zb[valid] .- zobs[valid]).^2) / sum((zini[valid] .- zobs[valid]).^2)
    te_v   = rmste(zini, zobs, zb, DX)
    r_v    = cor((zb .- zini)[valid], (zobs .- zini)[valid])
    @printf("  Line %d: RMSE=%.3f m  BSS=%+.3f  RMSTE=%.2f m²  r=%+.3f\n",
        line, rmse_v, bss_v, te_v, r_v)
end

open(joinpath(OUTDIR, "ga_corr_best_params.txt"), "w") do io
    println(io, "# SEDEX2 correlation-loss GA (Line 17 + Line 29)")
    println(io, "# Loss: 1 - r(dz_mod, dz_obs) over surf zone z >= $(SURF_DEPTH_CUTOFF) m")
    println(io, "# Fixed: gamma = $FIXED_GAMMA (constant)")
    @printf(io, "best_joint_loss = %.6f\n", best_fit)
    @printf(io, "mean_r          = %.6f\n", 1.0 - best_fit)
    for (n, v) in zip(pnames, best); println(io, "$n = $v"); end
end
println("\nSaved → $(joinpath(OUTDIR, "ga_corr_best_params.txt"))")
