#!/usr/bin/env julia
#=============================================================================
sedex2_plot_best.jl — Plot best-fit results for both calibration runs.

Runs both lines with the correlation-GA best params and the RMSTE-GA best
params, then produces side-by-side comparison figures.
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
import CairoMakie
using MAT, Printf, Statistics

const SEDEX_DIR    = "/Users/ncohn/Documents/CSHORE/SEDEX2"
const OUTDIR       = joinpath(@__DIR__, "movie_output", "sedex2_best_fit")
mkpath(OUTDIR)

const DX            = 1.0
const SMOOTH_WIN_M  = 25.0
const SEAWARD_DEPTH = -9.0
const D_FINE, D_COARSE = 0.10e-3, 0.18e-3

# ── Parameter sets ──────────────────────────────────────────────────────────
configs = [
    (label="RMSTE-GA\n(γ=Ruessink)",
     effb=0.00309, efff=0.01681, slp=0.1856, blp=0.006409,
     gamma=0.78, gamma_method=:ruessink2003,
     gamma_a=0.76, gamma_b=0.29, gamma_min=0.35, gamma_max=0.90,
     color=:steelblue),
    (label="Corr-GA\n(γ=0.42 fixed)",
     effb=0.010, efff=0.150, slp=0.01698, blp=0.004017,
     gamma=0.42, gamma_method=:constant,
     gamma_a=0.76, gamma_b=0.29, gamma_min=0.35, gamma_max=0.90,
     color=:darkorange),
]

# ── Loaders ─────────────────────────────────────────────────────────────────
function uniform_profile(xraw, zraw, dx; smooth_win_m, seaward_depth)
    xs = xraw[1] .- xraw; zs = copy(zraw)
    iok = findall(!isnan, zs); isempty(iok) && error("all-NaN")
    xs = xs[iok]; zs = zs[iok]
    xg = collect(xs[1]:dx:xs[end])
    zg = [CSHORE.interp1(xs, zs, xi) for xi in xg]
    σ = max(smooth_win_m / dx / (2*sqrt(2*log(2))), 1e-3)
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
    idx = findfirst(zi -> zi ≥ seaward_depth, zsm); idx === nothing && (idx=1)
    xg = xg[idx:end] .- xg[idx]
    return xg, zsm[idx:end]
end

function load_line(line)
    f = joinpath(SEDEX_DIR, "SEDEX_Line$(lpad(line,2,'0'))_bathytopo_time_interp.mat")
    m = MAT.matread(f)
    xraw = vec(Float64.(m["morph"]["xz_xdata"]))
    zall = Float64.(m["morph"]["xz_zdata_interp"])
    xi, zi = uniform_profile(xraw, zall[1,:],   DX; smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
    xf, zf = uniform_profile(xraw, zall[end,:], DX; smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
    zfinal = [CSHORE.interp1(xf, zf, x) for x in xi]
    return (x=xi, z_init=zi, z_final=zfinal,
            dn0=m["morph"]["xzdates"][1], dn1=m["morph"]["xzdates"][end])
end

function load_forcing(dn0, dn1)
    ws  = MAT.matread(joinpath(SEDEX_DIR, "windsurf_sedex_10year_22march2017.mat"))
    t   = vec(Float64.(ws["Times"]))
    idx = findall(τ -> dn0 ≤ τ ≤ dn1, t)
    Hs   = vec(Float64.(ws["Hs"]))[idx]
    Tp   = vec(Float64.(ws["Tp"]))[idx]
    Tide = vec(Float64.(ws["Tide"]))[idx]
    Hs   .= ifelse.(isnan.(Hs),  0.0, max.(Hs, 0.0))
    Tp   .= ifelse.((isnan.(Tp)).|(Tp.≤0.0), 6.0, clamp.(Tp, 3.0, 18.0))
    Tide .= ifelse.(isnan.(Tide), 0.0, Tide)
    return (timebc=((t[idx].-t[idx][1]).*86400.0).|>Float64,
            hrmsbc=Hs./sqrt(2), tpbc=Tp, swlbc=Tide)
end

function run_config(P, F, frac, cfg)
    d50_eff = D_FINE.*(1 .-frac[:,2]) .+ D_COARSE.*frac[:,2]
    sed = make_sediment(d50=mean(d50_eff), effb=cfg.effb, efff=cfg.efff,
                        slp=cfg.slp, blp=cfg.blp, tanphi=0.63)
    mf  = MultifractionConfig(grain_sizes=[D_FINE, D_COARSE],
            initial_fractions=[0.5,0.5], initial_fractions_spatial=frac,
            nlayers=3, layer_thickness=0.2, porosity=0.4, n_pickup_smooth=15)
    c = build_config(dx=DX, bathymetry_x=P.x, bathymetry_z=copy(P.z_init),
        friction=0.015, timebc=F.timebc, tpbc=F.tpbc,
        hrmsbc=copy(F.hrmsbc), swlbc=F.swlbc,
        options=OptionFlags(iprofl=1), sediment=sed, multifraction=mf,
        gamma=cfg.gamma, gamma_method=cfg.gamma_method,
        gamma_a=cfg.gamma_a, gamma_b=cfg.gamma_b,
        gamma_min=cfg.gamma_min, gamma_max=cfg.gamma_max)
    st = run_simulation!(c)
    return st.zb[1:st.jmax[1], 1], st.jmax[1]
end

function skill(z_ini, z_obs, z_mod, dx)
    valid = .!isnan.(z_obs) .& .!isnan.(z_mod)
    err   = z_mod[valid] .- z_obs[valid]
    rmse  = sqrt(mean(err.^2))
    bss   = 1 - sum(err.^2) / sum((z_ini[valid].-z_obs[valid]).^2)
    r     = cor((z_mod.-z_ini)[valid], (z_obs.-z_ini)[valid])
    resid = (z_mod.-z_obs) .* valid
    rmste = sqrt(mean(((1-0.4).*cumsum(resid).*dx)[valid].^2))
    return (rmse=rmse, bss=bss, r=r, rmste=rmste)
end

# ── Load data ────────────────────────────────────────────────────────────────
println("Loading profiles & forcing …")
lines_data = Dict(l => load_line(l) for l in [17, 29])
lines_forc = Dict(l => load_forcing(lines_data[l].dn0, lines_data[l].dn1) for l in [17, 29])
lines_frac = Dict(l => begin
    z = lines_data[l].z_init
    w = clamp.((z.-minimum(z))./(maximum(z)-minimum(z)), 0.0, 1.0)
    hcat(1.0.-w, w)
end for l in [17, 29])

# ── Run all configs × both lines ─────────────────────────────────────────────
results = Dict()   # (line, cfg_label) => (zb, jmax, skill_nt)
for cfg in configs, line in [17, 29]
    P = lines_data[line]; F = lines_forc[line]; frac = lines_frac[line]
    @printf("Running Line %d  [%s] … ", line, split(cfg.label,"\n")[1])
    flush(stdout)
    t0 = time()
    zb, jm = run_config(P, F, frac, cfg)
    sk = skill(P.z_init[1:jm], P.z_final[1:jm], zb, DX)
    @printf("done (%.1fs)  RMSE=%.3f  BSS=%+.3f  r=%+.3f  RMSTE=%.1f\n",
            time()-t0, sk.rmse, sk.bss, sk.r, sk.rmste)
    results[(line, cfg.label)] = (zb=zb, jmax=jm, sk=sk)
end

# ── Figure 1: profile comparison, one row per line ───────────────────────────
fig1 = CairoMakie.Figure(size=(1300, 700))
for (row, line) in enumerate([17, 29])
    P = lines_data[line]
    ax = CairoMakie.Axis(fig1[row, 1],
        xlabel = row==2 ? "Cross-shore distance (m, offshore→shore)" : "",
        ylabel = "Elevation (m, NAVD88)",
        title  = "SEDEX2 Line $line  (2016-08-02 → 2016-09-08)")

    # Measured bounding profiles
    CairoMakie.lines!(ax, P.x, P.z_init,  color=:black,  linestyle=:dash,
                      linewidth=1.5, label="Measured Aug 2 (initial)")
    CairoMakie.lines!(ax, P.x, P.z_final, color=:black,  linestyle=:solid,
                      linewidth=2.0, label="Measured Sep 8 (final)")

    for cfg in configs
        r = results[(line, cfg.label)]
        sk = r.sk
        lbl = @sprintf("%s  RMSE=%.3fm  BSS=%+.3f  r=%+.3f",
                       split(cfg.label,"\n")[1], sk.rmse, sk.bss, sk.r)
        CairoMakie.lines!(ax, P.x[1:r.jmax], r.zb,
                          color=cfg.color, linewidth=2.0, label=lbl)
    end

    CairoMakie.hlines!(ax, [0.0], color=(:grey, 0.4), linestyle=:dot, linewidth=1)
    CairoMakie.ylims!(ax, -10, 8)
    CairoMakie.axislegend(ax, position=:lt, framevisible=true, labelsize=11)
end
CairoMakie.save(joinpath(OUTDIR, "01_profile_comparison.png"), fig1; px_per_unit=2)
println("Saved: 01_profile_comparison.png")

# ── Figure 2: bed-change comparison (Δz = z_mod - z_init vs z_obs - z_init) ──
fig2 = CairoMakie.Figure(size=(1300, 700))
for (row, line) in enumerate([17, 29])
    P = lines_data[line]
    ax = CairoMakie.Axis(fig2[row, 1],
        xlabel = row==2 ? "Cross-shore distance (m, offshore→shore)" : "",
        ylabel = "Bed change Δz (m)",
        title  = "SEDEX2 Line $line — Bed change 2016-08-02→09-08")

    dz_obs = P.z_final .- P.z_init
    CairoMakie.lines!(ax, P.x, dz_obs, color=:black, linewidth=2.0,
                      label="Observed Δz")
    CairoMakie.hlines!(ax, [0.0], color=(:grey, 0.4), linestyle=:dot, linewidth=1)
    CairoMakie.band!(ax, P.x, fill(0.0, length(P.x)), dz_obs,
                     color=(:black, 0.10))

    for cfg in configs
        r = results[(line, cfg.label)]
        dz_mod = r.zb .- P.z_init[1:r.jmax]
        sk = r.sk
        lbl = @sprintf("%s  r=%+.3f", split(cfg.label,"\n")[1], sk.r)
        CairoMakie.lines!(ax, P.x[1:r.jmax], dz_mod,
                          color=cfg.color, linewidth=1.8, label=lbl)
    end

    CairoMakie.ylims!(ax, -1.5, 1.5)
    CairoMakie.axislegend(ax, position=:lt, framevisible=true, labelsize=11)
end
CairoMakie.save(joinpath(OUTDIR, "02_bedchange_comparison.png"), fig2; px_per_unit=2)
println("Saved: 02_bedchange_comparison.png")

# ── Figure 3: scatter  Δz_mod vs Δz_obs (surf zone only, z ≥ -6 m) ──────────
fig3 = CairoMakie.Figure(size=(900, 450))
for (col, line) in enumerate([17, 29])
    P = lines_data[line]
    surf = P.z_init .≥ -6.0
    ax = CairoMakie.Axis(fig3[1, col],
        xlabel="Observed Δz (m)",
        ylabel= col==1 ? "Modelled Δz (m)" : "",
        title="Line $line  (surf zone z ≥ −6 m)",
        aspect=CairoMakie.DataAspect())

    dz_obs_surf = (P.z_final .- P.z_init)[surf]
    lim = 1.2
    CairoMakie.lines!(ax, [-lim, lim], [-lim, lim],
                      color=:black, linestyle=:dash, linewidth=1)
    CairoMakie.hlines!(ax, [0.0], color=(:grey,0.3), linewidth=0.8)
    CairoMakie.vlines!(ax, [0.0], color=(:grey,0.3), linewidth=0.8)

    for cfg in configs
        r   = results[(line, cfg.label)]
        jm  = r.jmax
        s   = surf[1:jm]
        dz_mod_surf = (r.zb .- P.z_init[1:jm])[s]
        dz_obs_trim = (P.z_final[1:jm] .- P.z_init[1:jm])[s]
        CairoMakie.scatter!(ax, dz_obs_trim, dz_mod_surf,
            color=(cfg.color, 0.35), markersize=4,
            label="$(split(cfg.label,"\n")[1])  r=$(round(r.sk.r,digits=3))")
    end
    CairoMakie.xlims!(ax, -lim, lim); CairoMakie.ylims!(ax, -lim, lim)
    CairoMakie.axislegend(ax, position=:lt, labelsize=10)
end
CairoMakie.save(joinpath(OUTDIR, "03_scatter_dz.png"), fig3; px_per_unit=2)
println("Saved: 03_scatter_dz.png")

# ── Print summary table ───────────────────────────────────────────────────────
println("\n" * "="^75)
println("  SKILL SUMMARY")
println("="^75)
@printf("  %-25s  %4s  %6s  %6s  %6s  %8s\n",
        "Config", "Line", "RMSE", "BSS", "r(Δz)", "RMSTE")
println("  " * "-"^73)
for cfg in configs, line in [17, 29]
    sk = results[(line, cfg.label)].sk
    @printf("  %-25s  L%d   %.3f  %+.3f  %+.3f  %7.2f\n",
            split(cfg.label,"\n")[1], line,
            sk.rmse, sk.bss, sk.r, sk.rmste)
end
println("="^75)
println("\nAll figures saved to: $OUTDIR")
