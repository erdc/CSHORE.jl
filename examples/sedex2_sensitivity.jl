#!/usr/bin/env julia
#=============================================================================
sedex2_sensitivity.jl — One-at-a-time parameter sensitivity sweep for SEDEX2.

For each of 5 parameters {effb, efff, slp, blp, gamma} runs 10–12 cases on
Line 17, holding the other 4 at the RMSTE-optimal defaults below.  Produces
one multi-panel figure per parameter showing all final bed profiles overlaid on
the initial and measured profiles.

RMSTE-optimal defaults (131-eval GA, joint RMSTE = 36.66 m²):
  effb = 0.00309   breaking-wave bedload efficiency
  efff = 0.01681   friction bedload efficiency
  slp  = 0.1856    suspended-load slope bias
  blp  = 0.006409  bedload parameter
  gamma: Ruessink-Walstra-Southgate (2003) kh-dependent, a=0.76 b=0.29

The `gamma` sweep uses constant-γ (Ruessink OFF) so a single scalar controls
the break height directly.
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
import CairoMakie
using MAT, Printf, Statistics

# ============================================================================
# 0. SHARED CONFIG
# ============================================================================
const SEDEX_DIR    = "/Users/ncohn/Documents/CSHORE/SEDEX2"
const OUTDIR       = joinpath(@__DIR__, "movie_output", "sedex2_sensitivity")
mkpath(OUTDIR)

const DX           = 1.0
const SMOOTH_WIN_M = 25.0
const SEAWARD_DEPTH = -9.0
const D_FINE, D_COARSE = 0.10e-3, 0.18e-3

# RMSTE-optimal anchor
const DEF_EFFB  = 0.00309
const DEF_EFFF  = 0.01681
const DEF_SLP   = 0.1856
const DEF_BLP   = 0.006409
# Ruessink γ anchor values
const DEF_GA, DEF_GB = 0.76, 0.29
const DEF_GMIN, DEF_GMAX = 0.35, 0.90

# ============================================================================
# 1. PROFILE + FORCING LOADERS (same as calibrate_ga.jl)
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

function load_line17()
    f = joinpath(SEDEX_DIR, "SEDEX_Line17_bathytopo_time_interp.mat")
    m = MAT.matread(f)
    xraw = vec(Float64.(m["morph"]["xz_xdata"]))
    zall = Float64.(m["morph"]["xz_zdata_interp"])
    x_init, z_init = uniform_profile(xraw, zall[1,   :], DX; smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
    x_fin,  z_fin  = uniform_profile(xraw, zall[end, :], DX; smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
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
    Hs   .= ifelse.(isnan.(Hs),   0.0,  max.(Hs, 0.0))
    Tp   .= ifelse.((isnan.(Tp)) .| (Tp .≤ 0.0), 6.0, clamp.(Tp, 3.0, 18.0))
    Tide .= ifelse.(isnan.(Tide), 0.0,  Tide)
    timebc = ((t[idx] .- t[idx][1]) .* 86400.0) .|> Float64
    return (timebc=timebc, hrmsbc=Hs ./ sqrt(2), tpbc=Tp, swlbc=Tide)
end

# ============================================================================
# 2. SINGLE-RUN HELPER
# ============================================================================
function run_case(P, F, frac;
                  effb, efff, slp, blp,
                  use_ruessink=true, gamma=0.78,
                  gamma_a=DEF_GA, gamma_b=DEF_GB,
                  gamma_min=DEF_GMIN, gamma_max=DEF_GMAX)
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
        gamma=gamma,
        gamma_method = use_ruessink ? :ruessink2003 : :constant,
        gamma_a=gamma_a, gamma_b=gamma_b,
        gamma_min=gamma_min, gamma_max=gamma_max)
    state = run_simulation!(cfg)
    jmax  = state.jmax[1]
    return state.zb[1:jmax, 1], jmax
end

function rmse_val(z_mod, z_obs)
    valid = .!isnan.(z_obs) .& .!isnan.(z_mod)
    any(valid) || return NaN
    sqrt(mean((z_mod[valid] .- z_obs[valid]).^2))
end

# ============================================================================
# 3. PLOT HELPER
# ============================================================================
"""
    sweep_figure(param_name, param_vals, z_init, z_final, x, profiles, jmaxs)

Build a single CairoMakie figure showing all sweep profiles overlaid on
initial (black dashed) and measured final (red dotted).  Colour-codes by
parameter value using a blue→red colourmap.
"""
function sweep_figure(param_name, param_vals, z_init, z_final, x, profiles, jmaxs;
                      is_logscale=false)
    fig = CairoMakie.Figure(size=(1100, 560))
    ax  = CairoMakie.Axis(fig[1, 1],
        xlabel="Cross-shore distance (m, offshore→shore)",
        ylabel="Elevation (m)",
        title="SEDEX2 Line 17 — $(param_name) sensitivity")

    # Reference profiles
    CairoMakie.lines!(ax, x, z_init,  color=:black, linestyle=:dash,  linewidth=1.4, label="Initial (Aug 2)")
    CairoMakie.lines!(ax, x, z_final, color=:red,   linestyle=:dot,   linewidth=1.4, label="Measured (Sep 8)")

    # Sweep members: blue (low) → red (high)
    n = length(param_vals)
    cmap = CairoMakie.cgrad([:royalblue, :gold, :firebrick])
    for (i, (pv, zb, jm)) in enumerate(zip(param_vals, profiles, jmaxs))
        t = n == 1 ? 0.5 : (i - 1) / (n - 1)
        CairoMakie.lines!(ax, x[1:jm], zb,
                          color=cmap[t], linewidth=1.1,
                          label=@sprintf("%s=%.4g", param_name, pv))
    end

    CairoMakie.axislegend(ax, position=:lt, framevisible=true,
        labelsize=10, nbanks=2)

    # Colourbar
    CairoMakie.Colorbar(fig[1, 2],
        colormap = cmap,
        limits   = is_logscale ? (log10(param_vals[1]), log10(param_vals[end]))
                               : (param_vals[1], param_vals[end]),
        label    = is_logscale ? param_name * " (log₁₀ scale)" : param_name)

    CairoMakie.resize_to_layout!(fig)
    return fig
end

# ============================================================================
# 4. LOAD DATA ONCE
# ============================================================================
println("Loading Line 17 profile & forcing …")
P  = load_line17()
F  = load_forcing(P.dn0, P.dn1)
np = length(P.x)
zmin, zmax = minimum(P.z_init), maximum(P.z_init)
w  = clamp.((P.z_init .- zmin) ./ (zmax - zmin), 0.0, 1.0)
FRAC = hcat(1.0 .- w, w)
@printf("  np=%d  forcing=%d hr\n", np, length(F.timebc))

# ============================================================================
# 5. SWEEP DEFINITIONS
# ============================================================================
# Each entry: (param_name, values_vector, kwargs_override_func, is_logscale)
#   kwargs_override_func(v) returns a NamedTuple of keyword overrides for run_case.

const N_SWEEP = 11

sweeps = [
    (
        name   = "effb",
        vals   = exp.(range(log(0.0005), log(0.030), length=N_SWEEP)),
        kwargs = v -> (effb=v, efff=DEF_EFFF, slp=DEF_SLP, blp=DEF_BLP,
                       use_ruessink=true),
        logsc  = true,
    ),
    (
        name   = "efff",
        vals   = exp.(range(log(0.0002), log(0.060), length=N_SWEEP)),
        kwargs = v -> (effb=DEF_EFFB, efff=v, slp=DEF_SLP, blp=DEF_BLP,
                       use_ruessink=true),
        logsc  = true,
    ),
    (
        name   = "slp",
        vals   = range(0.01, 1.20, length=N_SWEEP) |> collect,
        kwargs = v -> (effb=DEF_EFFB, efff=DEF_EFFF, slp=v, blp=DEF_BLP,
                       use_ruessink=true),
        logsc  = false,
    ),
    (
        name   = "blp",
        vals   = exp.(range(log(0.0001), log(0.010), length=N_SWEEP)),
        kwargs = v -> (effb=DEF_EFFB, efff=DEF_EFFF, slp=DEF_SLP, blp=v,
                       use_ruessink=true),
        logsc  = true,
    ),
    (
        name   = "gamma",
        vals   = range(0.35, 0.90, length=N_SWEEP) |> collect,
        kwargs = v -> (effb=DEF_EFFB, efff=DEF_EFFF, slp=DEF_SLP, blp=DEF_BLP,
                       use_ruessink=false, gamma=v),
        logsc  = false,
    ),
]

# ============================================================================
# 6. RUN ALL SWEEPS
# ============================================================================
for sw in sweeps
    println("\n" * "="^60)
    @printf("  Sweep: %s  (%d cases)\n", sw.name, length(sw.vals))
    println("="^60)

    profiles = Vector{Vector{Float64}}()
    jmaxs    = Vector{Int}()
    rmses    = Vector{Float64}()

    for (i, v) in enumerate(sw.vals)
        kw = sw.kwargs(v)
        @printf("  [%2d/%d] %s = %.5g … ", i, length(sw.vals), sw.name, v)
        flush(stdout)
        t0 = time()
        zb, jm = try
            run_case(P, F, FRAC; kw...)
        catch e
            @printf("CRASHED (%s)\n", sprint(showerror, e))
            push!(profiles, fill(NaN, np)); push!(jmaxs, np); push!(rmses, NaN)
            continue
        end
        dt = time() - t0
        r  = rmse_val(zb, P.z_final[1:jm])
        @printf("done (%.1f s)  jmax=%d  RMSE=%.3f m\n", dt, jm, r)
        flush(stdout)
        push!(profiles, zb)
        push!(jmaxs,    jm)
        push!(rmses,    r)
    end

    # --- Summary table ---
    println("\n  $(sw.name) sweep results:")
    @printf("  %-12s  %6s  %7s\n", sw.name, "jmax", "RMSE(m)")
    for (v, jm, r) in zip(sw.vals, jmaxs, rmses)
        @printf("  %-12.5g  %6d  %7.3f\n", v, jm, r)
    end

    # --- Save results to text ---
    open(joinpath(OUTDIR, "sweep_$(sw.name).csv"), "w") do io
        println(io, "$(sw.name),jmax,rmse_m")
        for (v, jm, r) in zip(sw.vals, jmaxs, rmses)
            @printf(io, "%.6g,%d,%.4f\n", v, jm, r)
        end
    end

    # --- Figure ---
    fig = sweep_figure(sw.name, sw.vals, P.z_init, P.z_final, P.x,
                       profiles, jmaxs; is_logscale=sw.logsc)
    fpath = joinpath(OUTDIR, "sensitivity_$(sw.name).png")
    CairoMakie.save(fpath, fig; px_per_unit=2)
    println("  Saved: $fpath")
end

# ============================================================================
# 7. RMSE SUMMARY FIGURE — all 5 parameters on one axes
# ============================================================================
println("\nGenerating RMSE summary figure …")
fig_sum = CairoMakie.Figure(size=(950, 480))
ax_sum  = CairoMakie.Axis(fig_sum[1,1],
    xlabel="Normalised parameter value  (0=min, 1=max)",
    ylabel="Profile RMSE (m)",
    title="SEDEX2 Line 17 — Parameter sensitivity: RMSE")

colours = [:steelblue, :darkorange, :forestgreen, :purple, :crimson]
markers = [:circle, :rect, :diamond, :utriangle, :star5]

for (sw, col, mk) in zip(sweeps, colours, markers)
    # Re-read CSV
    lines_csv = readlines(joinpath(OUTDIR, "sweep_$(sw.name).csv"))[2:end]
    vals = [parse(Float64, split(l,",")[1]) for l in lines_csv]
    rmse = [parse(Float64, split(l,",")[3]) for l in lines_csv]
    # normalise to [0,1]
    vmin, vmax = extrema(vals)
    vnorm = (vals .- vmin) ./ (vmax - vmin)
    CairoMakie.scatterlines!(ax_sum, vnorm, rmse;
        color=col, marker=mk, markersize=10, linewidth=1.5, label=sw.name)
end
CairoMakie.axislegend(ax_sum, position=:rt)
fpath_sum = joinpath(OUTDIR, "sensitivity_rmse_summary.png")
CairoMakie.save(fpath_sum, fig_sum; px_per_unit=2)
println("Saved: $fpath_sum")

println("\nAll sensitivity outputs in: $OUTDIR")
println("Done.")
