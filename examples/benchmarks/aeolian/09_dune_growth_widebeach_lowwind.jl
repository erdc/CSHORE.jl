#==============================================================================
09_dune_growth_widebeach_lowwind.jl — 20-yr dune growth, wider beach + halved wind

Companion to 08_dune_growth_20yr.jl. Same machinery, but:

  • Bare beach 100 m wide (5× wider than the 20 m beach in script 08).
  • Mean wind speed 3.5 m/s (half of the 7.0 m/s in script 08).

Expected from analytical reasoning:

  - The bare-beach width matters only if it's shorter than the
    Delgado-Fernández critical fetch (~ 4.38·u_w m). Above ~10 m/s
    that's >35 m, so a 5× wider beach doesn't increase flux during
    energetic days — the new beach is well past saturation everywhere.
  - The threshold wind for u*_t (D50=0.3 mm) is u10 ≈ 8.25 m/s.
    Halving the mean wind to 3.5 m/s drops the fraction of days
    above threshold from ~30% (at mean=7) to ~1.3% (at mean=3.5).
    So the dune should build *much* slower, dominated by the few
    stormy days each year, with much less of the rapid early
    growth seen in script 08.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Random
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, ContourVegetation, WindShearConfig
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# 1. Wider hypothetical cross-section (5× the previous beach width)
# ------------------------------------------------------------------
DX = 1.0
x = collect(0.0:DX:300.0)        # 300 m profile, 100 m wider than script 08
function profile_z(xi)
    if xi <= 60.0
        return -3.0 + 3.0 * (xi / 60.0)         # shoreface to 0
    elseif xi <= 80.0
        return 1.0 * (xi - 60.0) / 20.0         # short ramp 0 → 1.0 m
    elseif xi <= 180.0
        return 1.0                              # 100 m flat bare beach at z=1.0
    elseif xi <= 200.0
        return 1.0 + 0.5 * (xi - 180.0) / 20.0  # ramp 1.0 → 1.5 over 20 m
    else
        return 1.5                              # back-beach (above contour)
    end
end
z0 = [profile_z(xi) for xi in x]

Z_VEG_CONTOUR = 1.5

println("=== 20-yr dune-growth, wider beach + halved wind ===")
@printf("Profile: 300 m × 1 m grid. 100 m flat bare beach at z = +1.0 m.\n")
@printf("Vegetation contour at z = %.1f m (~ x = 200 m).\n", Z_VEG_CONTOUR)

# ------------------------------------------------------------------
# 2. Wind series — same shape as script 08, but mean speed halved
# ------------------------------------------------------------------
N_DAYS = 20 * 365
Random.seed!(20251102)              # same seed for reproducibility / fair compare

day_of_year = (1:N_DAYS) .% 365
seasonal = 1.0 .+ 0.25 .* sin.(2π .* (day_of_year .- 90) ./ 365)
sigma_w  = 2.8                      # → mean ≈ 3.5 m/s (half of 5.6 / mean 7.0)
u10_series = Float64[]
for d in 1:N_DAYS
    U = max(rand(), 1e-12)
    u = sigma_w * seasonal[d] * sqrt(-2 * log(U))
    push!(u10_series, u)
end
u10_series .= min.(u10_series, 18.0)

wangle_series = Float64[]
for d in 1:N_DAYS
    if rand() < 0.7
        push!(wangle_series, deg2rad((rand() - 0.5) * 120))
    else
        push!(wangle_series, deg2rad(180 + (rand() - 0.5) * 120))
    end
end

SECONDS_PER_DAY = 86400.0
timebc = collect(0.0:SECONDS_PER_DAY:(N_DAYS * SECONDS_PER_DAY))
push!(u10_series, u10_series[end])
push!(wangle_series, wangle_series[end])

# ---- Diagnostic: fraction of days with u10 above the saltation threshold ----
# Threshold for D50=0.3 mm sand: u*_t = 0.252 m/s, which requires u10 ≈ 8.25 m/s
# given log-law with z0 ≈ 2e-5 m.
n_above = count(u -> u > 8.25, u10_series)
n_total = length(u10_series)
@printf("\nWind statistics (20 yr daily series):\n")
@printf("  mean u10 = %.2f m/s,  std = %.2f m/s,  max = %.2f m/s\n",
        sum(u10_series)/n_total,
        sqrt(sum((u10_series .- sum(u10_series)/n_total).^2) / n_total),
        maximum(u10_series))
@printf("  days above sand-saltation threshold (u10 > 8.25 m/s): %d / %d = %.1f%%\n",
        n_above, n_total, 100 * n_above / n_total)

hrms_series   = fill(0.0, length(u10_series))
tp_series     = fill(8.0, length(u10_series))
swl_series    = fill(0.0, length(u10_series))
wangbc_series = fill(0.0, length(u10_series))

# ------------------------------------------------------------------
# 3. Build config + run
# ------------------------------------------------------------------
cfg = build_config(
    dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
    friction = 0.003,
    timebc = timebc,
    tpbc   = tp_series,   hrmsbc = hrms_series,
    swlbc  = swl_series,  wangbc = wangbc_series,
    w10    = u10_series,  wangle = wangle_series,
    options = OptionFlags(
        iprofl = 1, iangle = 0,
        iaeolian = 1, iwindshear = 1, iwind = 0),
    sediment = make_sediment(d50 = 0.3e-3),
    multifraction = MultifractionConfig(
        grain_sizes = [0.3e-3], nlayers = 5,
        layer_thickness = 0.5, porosity = 0.4,
        initial_fractions = [1.0],
        transport_formula = :size_adaptive),
    aeolian = AeolianConfig(
        vegetation = ContourVegetation(z_contour = Z_VEG_CONTOUR),
        Ck = 1.8,
        saturation_length = 5.0,
        dune_decay_length = 8.0,
        deposition_shape = :triangular,
        veg_deposition_center = 0.0),
    windshear = WindShearConfig(
        kroy_alpha = 3.0, kroy_beta = 0.2,
        mask_bathymetry = true,
        lee_slope = 0.4),
)

state = initialize_state(cfg)
apply_initial_bathymetry!(state, cfg)
compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

snap_year = Float64[0.0]
snap_zb   = Vector{Vector{Float64}}([copy(state.zb[1:state.jmax[1], 1])])
snap_tau  = Vector{Vector{Float64}}([copy(state.tau_perturbation[1:state.jmax[1]])])
dune_volume = Float64[0.0]
times_yr    = Float64[0.0]

println("\nRunning 20-year aeolian simulation (low wind, wide beach)...")
t0 = time()
for itime in 1:(length(timebc) - 1)
    step_bc_window!(state, cfg, itime)
    if itime % 365 == 0
        jm = state.jmax[1]
        push!(snap_year, itime / 365.0)
        push!(snap_zb,   copy(state.zb[1:jm, 1]))
        push!(snap_tau,  copy(state.tau_perturbation[1:jm]))
        zb_now = state.zb[1:jm, 1]
        vol = sum(max.(zb_now .- Z_VEG_CONTOUR, 0.0)) * DX
        push!(dune_volume, vol)
        push!(times_yr, itime / 365.0)
    elseif itime % 30 == 0
        jm = state.jmax[1]
        zb_now = state.zb[1:jm, 1]
        vol = sum(max.(zb_now .- Z_VEG_CONTOUR, 0.0)) * DX
        push!(dune_volume, vol)
        push!(times_yr, itime / 365.0)
    end
end
elapsed = time() - t0
@printf("Done. Wall time: %.1f s.\n", elapsed)

# ------------------------------------------------------------------
# 4. Diagnostics
# ------------------------------------------------------------------
jm = state.jmax[1]
zb_final = state.zb[1:jm, 1]
dz_total = zb_final .- z0[1:jm]
i_dune_peak = argmax(zb_final)

println()
@printf("=== Final state after %.0f years ===\n", N_DAYS / 365)
@printf("Dune crest elevation : %.2f m  (initial: %.2f m)\n",
        zb_final[i_dune_peak], z0[i_dune_peak])
@printf("Dune crest location  : x = %.1f m\n", state.xb[i_dune_peak])
@printf("Total dune build-up  : %.2f m\n",
        zb_final[i_dune_peak] - z0[i_dune_peak])
@printf("Dune volume above veg contour: %.3f m³/m\n", dune_volume[end])
@printf("Total beach erosion  : max %.3f m at x = %.1f m\n",
        -minimum(dz_total), state.xb[argmin(dz_total)])
@printf("Mass balance: ae_loss_landward = %.3f m³/m,  ae_loss_seaward = %.3f m³/m\n",
        state.ae_loss_landward, state.ae_loss_seaward)

avg_dune_growth = dune_volume[end] / (N_DAYS / 365)
@printf("Average dune-volume growth rate: %.4f m³/m/yr\n", avg_dune_growth)

# ------------------------------------------------------------------
# 5. Plot — same panels as script 08, with the volume curve compared
# ------------------------------------------------------------------
fig = CM.Figure(size=(1500, 1100), backgroundcolor=:white)
xlo, xhi = 50.0, 240.0

ax_p = CM.Axis(fig[1, 1:2]; ylabel = "z (m)",
               title = @sprintf("Profile evolution — wider beach (100 m), halved wind (mean %.1f m/s)",
                                sum(u10_series[1:N_DAYS])/N_DAYS))
mask = (x .>= xlo) .& (x .<= xhi)
CM.band!(ax_p, x[mask], fill(0.0, sum(mask)), z0[mask]; color = (:tan, 0.4))
CM.lines!(ax_p, x[mask], z0[mask]; color = :black, linewidth = 1.8,
          linestyle = :dash, label = "year 0 (initial)")
CM.hlines!(ax_p, [Z_VEG_CONTOUR]; color = :forestgreen, linewidth = 0.8,
           linestyle = :dash, label = "veg contour")
n_snaps = length(snap_year)
colors = CM.cgrad(:viridis, n_snaps; categorical = true)
plot_indices = 1:5:n_snaps
for i in plot_indices
    m = (state.xb[1:length(snap_zb[i])] .>= xlo) .&
        (state.xb[1:length(snap_zb[i])] .<= xhi)
    CM.lines!(ax_p, state.xb[1:length(snap_zb[i])][m], snap_zb[i][m];
              color = colors[i], linewidth = 1.5,
              label = @sprintf("year %.0f", snap_year[i]))
end
CM.xlims!(ax_p, xlo, xhi)
CM.ylims!(ax_p, 0.0, max(maximum(snap_zb[end]) + 0.5, 3.5))
CM.axislegend(ax_p; position = :rt, labelsize = 9)
CM.hidexdecorations!(ax_p; grid = false)

ax_v = CM.Axis(fig[2, 1]; xlabel = "year", ylabel = "Dune volume (m³/m)",
               title = "Cumulative dune volume above contour")
CM.lines!(ax_v, times_yr, dune_volume; color = :firebrick, linewidth = 1.5)
CM.hlines!(ax_v, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)

ax_w = CM.Axis(fig[2, 2]; xlabel = "year", ylabel = "u10 (m/s)",
               title = "Wind speed (daily) — threshold ~ 8.25 m/s shown")
yrs = (1:length(u10_series)) ./ 365
CM.lines!(ax_w, yrs, u10_series; color = :royalblue, linewidth = 0.4, alpha = 0.7)
CM.hlines!(ax_w, [8.25]; color = :red, linewidth = 1, linestyle = :dash)

ax_t = CM.Axis(fig[3, 1]; xlabel = "x (m)", ylabel = "τ/τ₀",
               title = "Final shear-stress perturbation")
CM.lines!(ax_t, state.xb[1:jm], snap_tau[end]; color = :firebrick, linewidth = 1.5)
CM.hlines!(ax_t, [1.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_t, xlo, xhi)

ax_dz = CM.Axis(fig[3, 2]; xlabel = "x (m)", ylabel = "Δzb (m)",
                title = "Cumulative bed change")
CM.lines!(ax_dz, state.xb[1:jm], dz_total; color = :darkgreen, linewidth = 1.5)
CM.hlines!(ax_dz, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_dz, xlo, xhi)

CM.rowgap!(fig.layout, 5)
CM.colgap!(fig.layout, 8)
outpath = joinpath(OUTDIR, "benchmark_aeolian_dune_growth_widebeach_lowwind.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
