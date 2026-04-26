#!/usr/bin/env julia
#=============================================================================
sedex2_hindcast.jl — SEDEX2 (Bayocean Spit, OR) ~5-week hindcast.

Runs CSHORE.jl from the first measured cross-shore profile through the SWAN-
propagated nearshore wave/tide forcing, then compares the final modeled bed
with the last measured profile. Configurable for either Line 17 or Line 29.

Inputs (loaded from /Users/ncohn/Documents/CSHORE/SEDEX2/):
  - SEDEX_Line{17,29}_bathytopo_time_interp.mat — 38 daily profiles
    (2016-08-02 to 2016-09-08), `morph.xz_xdata` (m, dune→offshore),
    `morph.xz_zdata_interp` (m, NAVD-ish).
  - windsurf_sedex_10year_22march2017.mat — explicit hourly `Hs`, `Tp`, `Tide`
    fields covering 2009-12 → 2017-03 (78 673 hourly samples).  Used as the
    primary forcing because every channel is named (no column-order guessing).
  - all_swan_sedex_output.mat — SWAN-propagated nearshore Hs/Tp/Dir/Tide at the
    AWAC; loaded only as a cross-check.  Verified that its `wavematrix` cols
    1 (Hs) and 4 (Tide) are bit-identical to the windsurf labelled fields over
    the SEDEX2 window.
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
import CairoMakie, NCDatasets, MAT
using Printf, Statistics, Dates

# ============================================================================
# 0. CONFIG
# ============================================================================
LINE = get(ENV, "SEDEX_LINE", "17")          # "17" or "29"
SEDEX_DIR = "/Users/ncohn/Documents/CSHORE/SEDEX2"
OUTDIR = joinpath(@__DIR__, "movie_output", "sedex2_line$(LINE)")
mkpath(OUTDIR)

# Smoothing window (gaussian σ in grid cells, after dx-uniform interp).
# Matches MATLAB driver: smoothdata(z,'gaussian',50) on 0.5-m grid → 25 m.
SMOOTH_WIN_M = 25.0

# Grid
DX = 1.0

# Trim the seaward boundary to a fixed depth so wave BC is in deeper water
# (boundary depth must exceed Hrms*gamma).  -8 m gives ~6 m of headroom for
# the campaign maximum Hs ≈ 8 m → Hrms ≈ 5.7 m at the deep boundary.
SEAWARD_DEPTH = -9.0

# ============================================================================
# 1. LOAD MORPHOLOGY (Line 17 or 29)
# ============================================================================
mat_path = joinpath(SEDEX_DIR, "SEDEX_Line$(lpad(LINE,2,'0'))_bathytopo_time_interp.mat")
println("Loading profile: $mat_path")
mfile = MAT.matread(mat_path)
morph = mfile["morph"]
xz_x   = vec(Float64.(morph["xz_xdata"]))           # m, dune→offshore (~0…2600)
xz_z   = Float64.(morph["xz_zdata_interp"])         # 38 × Nx
datelist = String.(vec(mfile["datelist"]))          # "20160802" … "20160908"
n_prof = size(xz_z, 1)
println("  $(n_prof) profiles from $(datelist[1]) to $(datelist[end])")
println("  raw x: $(round(xz_x[1],digits=2))…$(round(xz_x[end],digits=2)) m, npts=$(length(xz_x))")

# ----------------------------------------------------------------------------
# CSHORE convention: x[1] offshore (deepest), x[end] shoreward, monotonically
# increasing.  Source xz_xdata is monotonically *decreasing* from ~2600 m at
# the offshore end to 0 at the dune crest, so we convert with `xraw[1] - xraw`
# (gives 0 at offshore, max at dune).  z stays in source order (z[1] offshore,
# z[end] dune).  Both endpoints are typically NaN — trim those out before
# uniform-grid interpolation.
# ----------------------------------------------------------------------------
function to_cshore(xraw::Vector{Float64}, zraw::Vector{Float64})
    xs = xraw[1] .- xraw
    zs = copy(zraw)
    return xs, zs
end

# Build a uniform CSHORE grid using the first profile's NaN-free segment as
# the master extent.  Each profile is interp'd onto the same x grid.
function uniform_profile(xraw, zraw, dx; smooth_win_m, seaward_depth)
    xs, zs = to_cshore(xraw, zraw)
    iok = findall(!isnan, zs)
    isempty(iok) && error("all-NaN profile")
    # Drop NaN samples entirely (NaN segments in the middle would taint interp)
    xs = xs[iok]; zs = zs[iok]
    # build uniform grid spanning the valid range
    xg = collect(xs[1]:dx:xs[end])
    zg = [CSHORE.interp1(xs, zs, xi) for xi in xg]
    # gaussian smoothing — 1D Gaussian kernel with σ = win/(2 √(2 log 2)) (FWHM=win)
    σ = max(smooth_win_m / dx / (2 * sqrt(2 * log(2))), 1e-3)
    half = round(Int, 3σ)
    kernel = [exp(-0.5 * (i/σ)^2) for i in -half:half]
    kernel ./= sum(kernel)
    # convolution with reflection boundaries
    n = length(zg); zsm = similar(zg)
    for i in 1:n
        s = 0.0; w = 0.0
        for k in -half:half
            j = i + k
            j < 1 && (j = 2 - j)
            j > n && (j = 2n - j)
            (1 ≤ j ≤ n) || continue
            s += kernel[k + half + 1] * zg[j]; w += kernel[k + half + 1]
        end
        zsm[i] = s / w
    end
    # crop to seaward depth: find first node where smoothed z ≤ seaward_depth.
    # zsm is monotone-ish increasing from offshore to shore, so anything before
    # that index is too deep (cut it).
    idx_sea = findfirst(zi -> zi ≥ seaward_depth, zsm)
    idx_sea === nothing && (idx_sea = 1)
    xg = xg[idx_sea:end]; zsm = zsm[idx_sea:end]
    xg = xg .- xg[1]   # rebase to x=0 at offshore boundary
    return xg, zsm
end

# Initial profile = idx 1 (Aug 2), final = idx end (Sep 8).
x_init, z_init = uniform_profile(xz_x, xz_z[1, :], DX;
    smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
x_final_raw, z_final_raw = uniform_profile(xz_x, xz_z[end, :], DX;
    smooth_win_m=SMOOTH_WIN_M, seaward_depth=SEAWARD_DEPTH)
np = length(x_init)
println("  CSHORE grid: dx=$DX m, np=$np, x ∈ [$(round(x_init[1],digits=1)), $(round(x_init[end],digits=1))]")
println("  z_init  range: [$(round(minimum(z_init),digits=2)), $(round(maximum(z_init),digits=2))] m")
println("  z_final range: [$(round(minimum(z_final_raw),digits=2)), $(round(maximum(z_final_raw),digits=2))] m")

# Re-interpolate the final profile onto the *initial* x-grid for fair comparison.
z_final = [CSHORE.interp1(x_final_raw, z_final_raw, xi) for xi in x_init]

# ============================================================================
# 2. LOAD FORCING — labelled Hs / Tp / Tide from windsurf_sedex_10year file
#    (cross-checked against SWAN-propagated AWAC waves)
# ============================================================================
dn_morph_first = morph["xzdates"][1]
dn_morph_last  = morph["xzdates"][end]
println("\nMorph datenum range: [$dn_morph_first, $dn_morph_last] (Aug 2 – Sep 8 2016)")

println("\nLoading forcing from windsurf_sedex_10year_22march2017.mat …")
ws = MAT.matread(joinpath(SEDEX_DIR, "windsurf_sedex_10year_22march2017.mat"))
ws_t    = vec(Float64.(ws["Times"]))          # hourly MATLAB datenums
ws_Hs   = vec(Float64.(ws["Hs"]))             # significant wave height (m)
ws_Tp   = vec(Float64.(ws["Tp"]))             # peak period (s)
ws_Tide = vec(Float64.(ws["Tide"]))           # tidal water level (m, NAVD-ish)
@assert length(ws_t) == length(ws_Hs) == length(ws_Tp) == length(ws_Tide)
println("  windsurf: $(length(ws_t)) hourly samples, $(round((ws_t[end]-ws_t[1])/365.25,digits=1)) yr coverage")

# Slice to the campaign window
idx_force = findall(t -> dn_morph_first ≤ t ≤ dn_morph_last, ws_t)
isempty(idx_force) && error("No windsurf samples in campaign window")
println("  selected $(length(idx_force)) hourly windsurf samples in [Aug 2, Sep 8]")

ws_dn_sub = ws_t[idx_force]
Hs_raw   = ws_Hs[idx_force]
Tp_raw   = ws_Tp[idx_force]
Tide_raw = ws_Tide[idx_force]

# Clean: replace NaNs, clamp.
Hs   = [isnan(h)   ? 0.0  : max(h, 0.0)         for h  in Hs_raw]
Tp   = [(isnan(tp) || tp ≤ 0.0) ? 6.0 : clamp(tp, 3.0, 18.0) for tp in Tp_raw]
Tide = [isnan(t)   ? 0.0  : t                    for t  in Tide_raw]

# Cross-check against SWAN's bundled wave-matrix (cols: Hs, Tp, Dir, Tide).
# Should match bit-for-bit on the overlapping hourly grid; report and warn.
println("\nCross-checking forcing vs all_swan_sedex_output.waves …")
swan = MAT.matread(joinpath(SEDEX_DIR, "all_swan_sedex_output.mat"))["waves"]
swan_dn = vec(Float64.(swan["dates"]));  swan_wm = Float64.(swan["wavematrix"])
common = intersect(ws_dn_sub, swan_dn)
if !isempty(common)
    j_ws = [findfirst(==(d), ws_dn_sub) for d in common]
    j_sw = [findfirst(==(d), swan_dn)   for d in common]
    Δtide = maximum(abs.(Tide[j_ws] .- swan_wm[j_sw, 4]))
    ΔHs   = maximum(abs.(Hs[j_ws]   .- swan_wm[j_sw, 1]))
    @printf("  %d common samples  max|ΔTide|=%.4g m  max|ΔHs|=%.4g m\n",
            length(common), Δtide, ΔHs)
    (Δtide > 0.05 || ΔHs > 0.05) &&
        @warn "Forcing channels disagree between windsurf and SWAN files — investigate"
else
    @warn "No SWAN cross-check overlap"
end

# Build the time vector (seconds since first sample) and BC arrays.
sec_per_day = 86400.0
timebc = Float64.((ws_dn_sub .- ws_dn_sub[1]) .* sec_per_day)
hrmsbc = Hs ./ sqrt(2)        # Hs → Hrms
tpbc   = Tp
swlbc  = Tide
n_steps = length(timebc)
camp_days = (ws_dn_sub[end] - ws_dn_sub[1])
println("  Forcing: $(n_steps) BC steps over $(round(camp_days,digits=2)) days")
@printf("    Hs:   mean=%.2f  max=%.2f m\n",   mean(Hs),       maximum(Hs))
@printf("    Hrms: max=%.2f m\n",              maximum(hrmsbc))
@printf("    Tp:   mean=%.2f  max=%.2f s\n",   mean(Tp),       maximum(Tp))
@printf("    Tide: min=%.2f  max=%.2f m\n",    minimum(Tide), maximum(Tide))

# Sanity check: SWLs must be physically attainable at the seaward boundary.
boundary_depth_min = -minimum(z_init) - maximum(swlbc)
println("  Min boundary depth at peak tide = $(round(boundary_depth_min,digits=2)) m")
boundary_depth_min < 1.5 && @warn "Seaward boundary too shallow for forcing waves"

# ============================================================================
# 3. SEDIMENT — 2 fractions blended for a smooth d50 gradient
#    0.10 mm offshore (deepest)  →  0.18 mm at the beach (highest z)
# ============================================================================
d_fine, d_coarse = 0.10e-3, 0.18e-3
# Linear blend in elevation: w=0 at z_min (all fine), w=1 at z_max (all coarse).
zmin_grid, zmax_grid = minimum(z_init), maximum(z_init)
w_coarse = clamp.((z_init .- zmin_grid) ./ (zmax_grid - zmin_grid), 0.0, 1.0)
frac_spatial = hcat(1.0 .- w_coarse, w_coarse)   # (np, 2), rows sum to 1
d50_eff = d_fine .* (1.0 .- w_coarse) .+ d_coarse .* w_coarse
@printf("Sediment: d50 spatial blend %.3f → %.3f mm  (%d fractions)\n",
    minimum(d50_eff)*1e3, maximum(d50_eff)*1e3, length([d_fine, d_coarse]))

# `make_sediment` still wants a representative d50 (used for shields, fall vel
# in places).  Pass the grid-mean; per-fraction physics use mf.grain_sizes.
# GA-calibrated transport params (joint Line 17 + Line 29, RMSTE-optimal,
# 131 evals, joint RMSTE = 36.66 m²; profile RMSE L17=0.500 m, L29=0.266 m)
# See examples/movie_output/sedex2_calibration/ga_best_params.txt
sed = make_sediment(d50=mean(d50_eff),
                    effb=0.00309, efff=0.01681,
                    slp=0.1856, blp=0.006409, tanphi=0.63)
mf  = MultifractionConfig(
        grain_sizes=[d_fine, d_coarse],
        initial_fractions=[0.5, 0.5],          # overridden by spatial below
        initial_fractions_spatial=frac_spatial,
        nlayers=3, layer_thickness=0.2, porosity=0.4, n_pickup_smooth=15)

USE_RUESSINK = get(ENV, "USE_RUESSINK", "1") == "1"
GAMMA = 0.78        # used as fallback when Ruessink is off
γA, γB = 0.76, 0.29 # RWS2003 a·kh + b
γMIN, γMAX = 0.35, 0.90
println("Wave-breaking model: ",
    USE_RUESSINK ? "Ruessink-Walstra-Southgate (2003)  γ = clamp($γA·kh + $γB, $γMIN, $γMAX)"
                 : "constant γ = $GAMMA")

# ============================================================================
# 4. BUILD & RUN
# ============================================================================
opts = OptionFlags(iprofl=1)
output_interval_s = 6 * 3600.0   # 6-hourly snapshots → ~140 frames over campaign
nc_path = joinpath(OUTDIR, "sedex2_line$(LINE)_hindcast.nc")

cfg = build_config(
    dx=DX, bathymetry_x=x_init, bathymetry_z=z_init, friction=0.015,
    timebc=timebc, tpbc=tpbc, hrmsbc=hrmsbc, swlbc=swlbc,
    options=opts, sediment=sed, multifraction=mf, gamma=GAMMA,
    gamma_method=USE_RUESSINK ? :ruessink2003 : :constant,
    gamma_a=γA, gamma_b=γB, gamma_min=γMIN, gamma_max=γMAX)

println("\nRunning SEDEX2 Line $LINE hindcast ($(round(camp_days,digits=1)) days, $(n_steps) BC steps)…")
@time state = run_simulation!(cfg; outfile=nc_path, output_interval_s=output_interval_s)
jmax = state.jmax[1]
println("  jmax=$jmax / $(np)  jr=$(state.jr)")

# ============================================================================
# 5. PLOTS
# ============================================================================
println("\nGenerating plots…")
save_figure(plot_profile(x_init, z_init; title="SEDEX2 Line $LINE — Initial profile (2016-08-02)", swl=0.0),
    joinpath(OUTDIR, "01_initial_profile.png"))
save_figure(plot_profile_evolution(nc_path; title="SEDEX2 Line $LINE Hindcast"),
    joinpath(OUTDIR, "02_profile_evolution.png"))
save_figure(plot_hovmoller(nc_path; var=:zb, title="SEDEX2 Line $LINE — Bed elevation"),
    joinpath(OUTDIR, "03_hovmoller_zb.png"))
save_figure(plot_hovmoller(nc_path; var=:hrms, title="SEDEX2 Line $LINE — Hrms"),
    joinpath(OUTDIR, "04_hovmoller_hrms.png"))

# Model vs measured (final)
fig_cmp = CairoMakie.Figure(size=(1100, 520))
ax = CairoMakie.Axis(fig_cmp[1,1], xlabel="x (m, offshore→shore)", ylabel="z (m)",
    title="SEDEX2 Line $LINE — Model vs Measured (2016-08-02 → 2016-09-08)")
CairoMakie.lines!(ax, x_init, z_init,             color=:black, linestyle=:dash, linewidth=1.2, label="Measured 2016-08-02")
CairoMakie.lines!(ax, x_init[1:jmax], state.zb[1:jmax,1], color=:steelblue, linewidth=2.0, label="CSHORE 2016-09-08")
CairoMakie.lines!(ax, x_init, z_final,            color=:red, linestyle=:dot,  linewidth=1.5, label="Measured 2016-09-08")
CairoMakie.axislegend(ax, position=:lt)
save_figure(fig_cmp, joinpath(OUTDIR, "05_model_vs_measured.png"))

# Scalar skill statistics on the active (jmax) grid
zmodel = state.zb[1:jmax, 1]
zmeas  = z_final[1:jmax]
valid  = .!isnan.(zmeas) .& .!isnan.(zmodel)
if any(valid)
    err = zmodel[valid] .- zmeas[valid]
    rmse = sqrt(mean(err .^ 2))
    bias = mean(err)
    bss  = 1.0 - sum((zmodel[valid] .- zmeas[valid]).^2) /
                  sum((z_init[1:jmax][valid] .- zmeas[valid]).^2)
    # Bosboom & Reniers RMSTE — cumulative cross-shore transport-equivalent error.
    resid_full = (zmodel .- zmeas) .* valid
    qerr = (1 - 0.4) .* cumsum(resid_full) .* DX
    rmste_val = sqrt(mean(qerr[valid] .^ 2))
    @printf("\nSkill: RMSE=%.3f m  bias=%+.3f m  BSS=%+.3f  RMSTE=%.2f m²  on %d nodes\n",
        rmse, bias, bss, rmste_val, count(valid))
end

println("\nAll outputs in: $OUTDIR")
println("Done.")
