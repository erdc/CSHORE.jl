#!/usr/bin/env julia
#=============================================================================
sedex2_wave_nonlinearity_test.jl

Validation test for three wave-nonlinearity improvements on SEDEX2 Line 17:
  1. Kirby & Dalrymple (1986) nonlinear dispersion  (inl_dispersion=1)
  2. Crest-height breaking correction               (alpha_sk=0.3)
  3. Biphase relaxation along-profile               (biphase_relax_L=100.0)

Runs 6 configurations with the calibrated best parameter set from the
500-member ensemble (best BSS ~0.592):
  A: Baseline (no new physics, iasym=1, steepness_sr)  ← reference
  B: +K&D dispersion only
  C: +crest correction only
  D: +biphase relaxation only
  E: +K&D + crest
  F: all three

Prints Murphy/Sutherland BSS, σ_ratio, r, nbias for each; saves profiles.mat.
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
import CairoMakie as CM
using MAT, Printf, Statistics

const SEDEX_DIR  = "/Users/ncohn/Documents/CSHORE/SEDEX2"
const AWAC_FILE  = "/Users/ncohn/Documents/CSHORE/SEDEX2/Raw Data/sedex_awac_out.mat"
const OUTDIR     = joinpath(@__DIR__, "movie_output", "wave_nonlin_test")
mkpath(OUTDIR)

const DX            = 1.0
const SMOOTH_WIN_M  = 25.0
const SEAWARD_DEPTH = -9.0
const D_FINE, D_COARSE = 0.10e-3, 0.18e-3
const SHORE_NORMAL  = 270.0

# Best parameter set from 500-member ensemble (BSS ≈ 0.59)
# These are approximate — taken from the ensemble exploration with iasym=1
const P_EFFB          = 0.0085
const P_EFFF          = 0.045
const P_BLP           = 0.005
const P_SLP           = 0.018
const P_TANPHI        = 0.30
const P_FACSK         = 1.2
const P_FACAS         = 0.8
const P_GAMMA_SR_SLOPE = 3.5

# ── Helpers ───────────────────────────────────────────────────────────────────
function loguniform(rng, lo, hi)
    exp(log(lo) + rand(rng) * (log(hi) - log(lo)))
end

function uniform_profile(xraw, zraw, dx; smooth_win_m, seaward_depth)
    xs = xraw[1] .- xraw; zs = copy(zraw)
    iok = findall(!isnan, zs); isempty(iok) && error("all-NaN")
    xs = xs[iok]; zs = zs[iok]
    xg = collect(xs[1]:dx:xs[end])
    zg = [CSHORE.interp1(xs, zs, xi) for xi in xg]
    σ = max(smooth_win_m/dx/(2*sqrt(2*log(2))), 1e-3)
    half = round(Int, 3σ)
    kernel = [exp(-0.5*(i/σ)^2) for i in -half:half]; kernel ./= sum(kernel)
    n = length(zg); zsm = similar(zg)
    for i in 1:n
        s = 0.0; w = 0.0
        for k in -half:half
            j = clamp(i+k, 1, n)
            s += kernel[k+half+1]*zg[j]; w += kernel[k+half+1]
        end
        zsm[i] = s/w
    end
    idx = findfirst(zi -> zi >= seaward_depth, zsm); idx === nothing && (idx=1)
    return xg[idx:end] .- xg[idx], zsm[idx:end]
end

# ── Load bathymetry ───────────────────────────────────────────────────────────
println("Loading Line 17 …")
const FORCING = joinpath(SEDEX_DIR, "windsurf_sedex_10year_22march2017.mat")
let
    m    = MAT.matread(joinpath(SEDEX_DIR, "SEDEX_Line17_bathytopo_time_interp.mat"))
    xraw = vec(Float64.(m["morph"]["xz_xdata"]))
    zall = Float64.(m["morph"]["xz_zdata_interp"])
    xi, zi = uniform_profile(xraw, zall[1,:], DX;
                              smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
    xf, zf = uniform_profile(xraw, zall[end,:], DX;
                              smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
    global P_x  = xi
    global P_zi = zi
    global P_zf = [CSHORE.interp1(xf, zf, x) for x in xi]
    global P_dn0 = m["morph"]["xzdates"][1]
    global P_dn1 = m["morph"]["xzdates"][end]
end

ws  = MAT.matread(FORCING)
t   = vec(Float64.(ws["Times"]))
idx = findall(τ -> P_dn0 ≤ τ ≤ P_dn1, t)
Hs  = vec(Float64.(ws["Hs"]))[idx]
Tp  = vec(Float64.(ws["Tp"]))[idx]
Tide= vec(Float64.(ws["Tide"]))[idx]
WD  = vec(Float64.(ws["WD"]))[idx]
Hs  .= ifelse.(isnan.(Hs),  0.0, max.(Hs,  0.0))
Tp  .= ifelse.((isnan.(Tp)) .| (Tp .≤ 0.0), 6.0, clamp.(Tp, 3.0, 18.0))
Tide.= ifelse.(isnan.(Tide), 0.0, Tide)
ang  = clamp.(WD .- SHORE_NORMAL, -80.0, 80.0)
ang  = [a>180 ? a-360 : a<-180 ? a+360 : a for a in ang]

const F_t    = ((t[idx] .- t[idx][1]) .* 86400.0) .|> Float64
const F_hrms = Hs ./ sqrt(2)
const F_tp   = Tp
const F_swl  = Tide
const F_ang  = ang
const W      = clamp.((P_zi .- minimum(P_zi)) ./ (maximum(P_zi) .- minimum(P_zi)), 0.0, 1.0)
const FRAC   = hcat(1.0 .- W, W)
const NP     = length(P_x)
const SURF   = P_zi .>= -8.0

println("Loading AWAC …")
let
    m     = MAT.matread(AWAC_FILE)
    t_dn  = vec(Float64.(m["datetime"]))
    spd   = Float64.(m["speed"]); dir = Float64.(m["dir"])
    V_along = spd .* cos.(dir .* (π/180.0))
    rnm(M) = [let r=M[i,:]; v=r[.!isnan.(r)]; isempty(v) ? 0.0 : mean(v) end
               for i in 1:size(M,1)]
    v_da  = abs.(rnm(V_along))
    cidx  = findall(τ -> P_dn0 ≤ τ ≤ P_dn1, t_dn)
    tc = (t_dn[cidx] .- P_dn0) .* 86400.0; vc = v_da[cidx]
    ok = isfinite.(vc); tc = tc[ok]; vc = vc[ok]
    tc[1]   > 0        && (pushfirst!(tc, 0.0); pushfirst!(vc, vc[1]))
    tc[end] < F_t[end] && (push!(tc, F_t[end]); push!(vc, vc[end]))
    global AWAC_t = tc; global AWAC_v = vc
    @printf("  %d records  mean=%.3f m/s\n", length(tc), mean(vc))
end

# ── Runner ────────────────────────────────────────────────────────────────────
function run_case(;
    inl_dispersion=0, alpha_sk=0.0, biphase_relax_L=0.0,
    effb=P_EFFB, efff=P_EFFF, blp=P_BLP, slp=P_SLP,
    tanphi=P_TANPHI, facSK=P_FACSK, facAS=P_FACAS,
    gamma_sr_slope=P_GAMMA_SR_SLOPE)

    d50 = mean(D_FINE .* (1 .- FRAC[:,2]) .+ D_COARSE .* FRAC[:,2])
    sed = make_sediment(d50=d50, effb=effb, efff=efff, slp=slp, blp=blp, tanphi=tanphi)
    mf  = MultifractionConfig(grain_sizes=[D_FINE, D_COARSE],
            initial_fractions=[0.5, 0.5], initial_fractions_spatial=FRAC,
            nlayers=3, layer_thickness=0.2, porosity=0.4, n_pickup_smooth=15,
            transport_formula=:original)
    cfg = build_config(
        dx=DX, bathymetry_x=P_x, bathymetry_z=copy(P_zi), friction=0.015,
        timebc=F_t, tpbc=F_tp, hrmsbc=copy(F_hrms), swlbc=F_swl, wangbc=copy(F_ang),
        options=OptionFlags(iprofl=1, iangle=1, iroll=1, iover=1, icurrent=1,
                            iv_transport=1, iasym=1, inl_dispersion=inl_dispersion),
        sediment=sed, multifraction=mf,
        gamma_method=:steepness_sr, gamma_sr_slope=gamma_sr_slope,
        breaker_delay=0.0,
        facSK=facSK, facAS=facAS,
        alpha_sk=alpha_sk, biphase_relax_L=biphase_relax_L,
        current=CurrentInput(time=AWAC_t, vbc=AWAC_v))
    st = run_simulation!(cfg)
    jm = st.jmax[1]
    zb = fill(NaN, NP)
    zb[1:jm] .= st.zb[1:jm, 1]
    return zb
end

# ── Murphy / Sutherland scoring ───────────────────────────────────────────────
function murphy_score(z_pre, z_obs, z_pred, surf)
    zp = z_pre[surf]; zo = z_obs[surf]; zm = z_pred[surf]
    valid = .!isnan.(zm)
    zp = zp[valid]; zo = zo[valid]; zm = zm[valid]
    length(zm) < 10 && return (bss=NaN, sigma_ratio=NaN, corr=NaN, nbias=NaN, rmse_z=NaN)
    dz_obs  = zo .- zp
    dz_pred = zm .- zp
    mse_pred = mean((zm .- zo).^2)
    mse_pre  = mean((zp .- zo).^2)
    bss  = mse_pre > 0 ? 1.0 - mse_pred/mse_pre : NaN
    σo   = std(dz_obs);  σp = std(dz_pred)
    sr   = σo > 0 ? σp/σo : NaN
    r    = (σo > 0 && σp > 0) ? cor(dz_pred, dz_obs) : NaN
    bias = σo > 0 ? (mean(dz_pred) - mean(dz_obs))/σo : NaN
    rmse_z = sqrt(mse_pred)
    return (bss=bss, sigma_ratio=sr, corr=r, nbias=bias, rmse_z=rmse_z)
end

# ── Define configurations ─────────────────────────────────────────────────────
configs = [
    (label="A: Baseline (iasym=1, steepness_sr)",
     inl_dispersion=0, alpha_sk=0.0, biphase_relax_L=0.0),
    (label="B: +K&D nonlinear dispersion",
     inl_dispersion=1, alpha_sk=0.0, biphase_relax_L=0.0),
    (label="C: +crest-height correction (α_sk=0.3)",
     inl_dispersion=0, alpha_sk=0.3, biphase_relax_L=0.0),
    (label="D: +biphase relaxation (L=100 m)",
     inl_dispersion=0, alpha_sk=0.0, biphase_relax_L=100.0),
    (label="E: +K&D + crest correction",
     inl_dispersion=1, alpha_sk=0.3, biphase_relax_L=0.0),
    (label="F: All three combined",
     inl_dispersion=1, alpha_sk=0.3, biphase_relax_L=100.0),
]

# ── Run all configs ───────────────────────────────────────────────────────────
println("\n── Running 6 configurations ─────────────────────────────────────────")
println("  Using params: effb=$(P_EFFB) efff=$(P_EFFF) blp=$(P_BLP) slp=$(P_SLP)")
println("                tanphi=$(P_TANPHI) facSK=$(P_FACSK) facAS=$(P_FACAS)")
println("                gamma_sr_slope=$(P_GAMMA_SR_SLOPE)")
println()

all_profiles = fill(NaN, NP, length(configs))
all_scores   = Vector{NamedTuple}(undef, length(configs))

for (i, c) in enumerate(configs)
    t0 = time()
    print("  [$(i)/$(length(configs))] $(c.label) … ")
    flush(stdout)
    zb = try
        run_case(inl_dispersion=c.inl_dispersion,
                 alpha_sk=c.alpha_sk,
                 biphase_relax_L=c.biphase_relax_L)
    catch e
        @warn "Config $i failed: $e"
        fill(NaN, NP)
    end
    all_profiles[:,i] = zb
    sk = murphy_score(P_zi, P_zf, zb, SURF)
    all_scores[i] = sk
    @printf("BSS=%+.3f  σ_r=%.2f  r=%.2f  nbias=%+.2f  (%.0fs)\n",
        sk.bss, sk.sigma_ratio, sk.corr, sk.nbias, time()-t0)
    flush(stdout)
end

# ── Results table ─────────────────────────────────────────────────────────────
println("\n── Results summary ──────────────────────────────────────────────────")
@printf("  %-42s  %6s  %6s  %5s  %6s\n", "Config", "BSS", "σ_r", "r", "nbias")
println("  " * "-"^70)
for (i, c) in enumerate(configs)
    s = all_scores[i]
    @printf("  %-42s  %+.3f  %.3f  %.3f  %+.3f\n",
        c.label, s.bss, s.sigma_ratio, s.corr, s.nbias)
end

bss_base = all_scores[1].bss
println()
println("  BSS improvements over baseline:")
for (i, c) in enumerate(configs[2:end])
    delta = all_scores[i+1].bss - bss_base
    @printf("  %-42s  Δ BSS = %+.3f\n", c.label, delta)
end

# ── Save results ──────────────────────────────────────────────────────────────
MAT.matwrite(joinpath(OUTDIR, "nonlin_test.mat"), Dict(
    "x"         => P_x,
    "z_initial" => P_zi,
    "z_observed"=> P_zf,
    "z_model"   => all_profiles,
    "labels"    => [c.label for c in configs],
    "BSS"       => [s.bss          for s in all_scores],
    "sigma_r"   => [s.sigma_ratio  for s in all_scores],
    "r"         => [s.corr         for s in all_scores],
    "nbias"     => [s.nbias        for s in all_scores],
    "rmse_z"    => [s.rmse_z       for s in all_scores],
))
println("\nSaved → $(joinpath(OUTDIR, "nonlin_test.mat"))")

# ── Plot: profile comparison ──────────────────────────────────────────────────
println("Plotting …")
fig = CM.Figure(size=(1400, 900))
colors = CM.Makie.wong_colors()
labels = [c.label for c in configs]

# Panel 1: Murphy diagram (σ_r vs r, coloured by BSS)
ax1 = CM.Axis(fig[1,1], xlabel="Pattern correlation r", ylabel="Amplitude ratio σ_r",
              title="Murphy diagram")
for (i, s) in enumerate(all_scores)
    isnan(s.bss) && continue
    CM.scatter!(ax1, s.corr, s.sigma_ratio, color=colors[i], markersize=18,
                label="$(labels[i][1]) BSS=$(round(s.bss,digits=3))")
end
CM.axislegend(ax1, position=:lt, labelsize=10)
CM.hlines!(ax1, [1.0], color=:gray, linestyle=:dash, linewidth=1)
CM.vlines!(ax1, [1.0], color=:gray, linestyle=:dash, linewidth=1)

# Panels 2-7: profile for each config
for (i, c) in enumerate(configs)
    row = div(i-1, 3) + 2
    col = mod(i-1, 3) + 1
    s   = all_scores[i]
    ax  = CM.Axis(fig[row, col],
                  title="$(c.label[1]): BSS=$(isnan(s.bss) ? "NaN" : round(s.bss,digits=3))",
                  xlabel="Cross-shore distance (m)", ylabel="z (m)")
    CM.lines!(ax, P_x, P_zi, color=:gray,    linewidth=1.5, label="Initial")
    CM.lines!(ax, P_x, P_zf, color=:black,   linewidth=2.0, label="Observed")
    zb = all_profiles[:,i]
    valid = .!isnan.(zb)
    CM.lines!(ax, P_x[valid], zb[valid], color=colors[i], linewidth=2.0, label="Model")
    CM.ylims!(ax, -10, 3)
    i == 1 && CM.axislegend(ax, position=:lt, labelsize=9)
end

CM.rowgap!(fig.layout, 10)
CM.colgap!(fig.layout, 10)
CM.save(joinpath(OUTDIR, "nonlin_comparison.png"), fig, px_per_unit=2)
println("Saved → $(joinpath(OUTDIR, "nonlin_comparison.png"))")

# ── Plot: delta-z comparison ──────────────────────────────────────────────────
fig2 = CM.Figure(size=(1400, 500))
ax2  = CM.Axis(fig2[1,1], xlabel="Cross-shore distance (m)", ylabel="Δz (m)",
               title="Bed-level change: model vs observed")
dz_obs = P_zf .- P_zi
CM.lines!(ax2, P_x, dz_obs, color=:black, linewidth=2.5, label="Observed")
for (i, c) in enumerate(configs)
    zb = all_profiles[:,i]
    dz = zb .- P_zi
    valid = .!isnan.(dz)
    s = all_scores[i]
    CM.lines!(ax2, P_x[valid], dz[valid], color=colors[i], linewidth=1.8,
              label="$(c.label[1]) (BSS=$(round(s.bss,digits=3)))")
end
CM.hlines!(ax2, [0.0], color=:gray, linestyle=:dash, linewidth=1)
CM.ylims!(ax2, -2.5, 2.5)
CM.axislegend(ax2, position=:rt, labelsize=10)
CM.save(joinpath(OUTDIR, "nonlin_deltaz.png"), fig2, px_per_unit=2)
println("Saved → $(joinpath(OUTDIR, "nonlin_deltaz.png"))")

println("\n✓ Done")
