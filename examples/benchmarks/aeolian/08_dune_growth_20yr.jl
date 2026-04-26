#==============================================================================
08_dune_growth_20yr.jl — 20-year aeolian-only dune growth simulation

A long-timescale process-correctness check: can the aeolian-only
machinery in CSHORE.jl produce a recognizable foredune from a flat
back-beach over 20 years of realistic wind forcing?

Setup:
  • Hypothetical 200 m cross-section, flat back-beach at z = +1.5 m
    behind a 1:13 ramp from the waterline. Vegetation contour at
    z = +2.5 m (~ x = 130 m on the beach), defining where deposition
    is concentrated. No waves (hrms=0); no swash; no morphology from
    hydro processes — pure aeolian.

  • 20 years × 365 days = 7,300 daily wind records. Wind speed sampled
    from a Weibull-like distribution with mean ~ 7 m/s and a seasonal
    cycle (windier winters). Direction biased onshore with ~30% offshore
    days.

  • Triangular deposition (DRT Style 1) so the dune builds with a
    realistic peak ~ L/3 inside the deposition zone.

  • IWINDSHEAR=1 so the dune's growing shape feeds back on local u*
    (crest speed-up + lee shadow). This is the loop that should make a
    self-sustaining dune.

  • Per-fraction sand transport with surface-D50 weighting; D50 = 0.3 mm.
    Single-grain for now (multifraction tested in 04_*).

Diagnostics:
  • Annual snapshots of the bed profile.
  • Cumulative dune-zone volume (above the contour) over time.
  • Final τ/τ₀ and lee zone over the established dune.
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
# 1. Hypothetical cross-section
# ------------------------------------------------------------------
DX = 1.0
x = collect(0.0:DX:200.0)
function profile_z(xi)
    if xi <= 60.0
        # offshore shoreface (just for context — never reached by aeolian)
        return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0
        # 1:13 beach ramp from 0 to 1.5
        return 1.5 * (xi - 60.0) / 20.0
    else
        # flat back-beach at z = +1.5
        return 1.5
    end
end
z0 = [profile_z(xi) for xi in x]

# Vegetation contour at +1.5 m — right at the seaward edge of the back-
# beach. Cells from x=80 onwards are above this contour from t=0, so the
# deposition zone exists immediately and the dune builds upward from x=80.
Z_VEG_CONTOUR = 1.5

println("=== 20-year aeolian dune-growth test ===")
@printf("Profile: 200 m × 1 m grid. Flat back-beach at z = +1.5 m.\n")
@printf("Vegetation contour at z = %.1f m (deposition concentrates here once dune climbs above).\n",
        Z_VEG_CONTOUR)
@printf("No waves, no swash, no hydro morphology — aeolian only.\n\n")

# ------------------------------------------------------------------
# 2. Realistic 20-year wind time series (daily resolution)
# ------------------------------------------------------------------
# Wind speed: Rayleigh-like distribution with seasonal modulation.
# The Rayleigh distribution is what you get from sampling a Weibull(2, σ).
# Mean ~ σ · √(π/2). Pick σ to give mean ~ 7 m/s → σ ≈ 5.6 m/s.
# Seasonal modulation: 1.25× in winter, 0.75× in summer (mid-latitude
# coastal pattern).
N_DAYS = 20 * 365
Random.seed!(20251102)

day_of_year = (1:N_DAYS) .% 365
seasonal = 1.0 .+ 0.25 .* sin.(2π .* (day_of_year .- 90) ./ 365)   # peak in winter
sigma_w = 5.6
u10_series = Float64[]
for d in 1:N_DAYS
    # Rayleigh draw: u = σ · √(-2 ln U)
    U = max(rand(), 1e-12)
    u = sigma_w * seasonal[d] * sqrt(-2 * log(U))
    push!(u10_series, u)
end
# Cap at realistic max (typical extreme onshore winds 20-25 m/s)
u10_series .= min.(u10_series, 22.0)

# Direction: 0 rad = onshore in our convention.
# 70% of days have onshore-ish wind (cosine > 0.5, i.e. within ±60° of
# shore-normal). 30% offshore. We do this with a simple bimodal sample.
wangle_series = Float64[]
for d in 1:N_DAYS
    if rand() < 0.7
        # onshore: angle ∈ (-60°, +60°), centered on shore-normal
        push!(wangle_series, deg2rad((rand() - 0.5) * 120))
    else
        # offshore: angle ∈ (120°, 240°)
        push!(wangle_series, deg2rad(180 + (rand() - 0.5) * 120))
    end
end

# BC time grid: daily windows
SECONDS_PER_DAY = 86400.0
timebc = collect(0.0:SECONDS_PER_DAY:(N_DAYS * SECONDS_PER_DAY))

# Append a sentinel for the final BC window (CSHORE expects ntimes-1
# step calls, each from timebc[i] to timebc[i+1])
push!(u10_series, u10_series[end])
push!(wangle_series, wangle_series[end])

@printf("Wind statistics (20 yr daily series):\n")
@printf("  mean u10 = %.2f m/s,  std = %.2f m/s,  max = %.2f m/s\n",
        sum(u10_series)/length(u10_series),
        sqrt(sum((u10_series .- sum(u10_series)/length(u10_series)).^2) / length(u10_series)),
        maximum(u10_series))
n_onshore = count(c -> cos(c) > 0.0, wangle_series)
@printf("  fraction onshore (cos > 0): %.0f%%\n",
        100 * n_onshore / length(wangle_series))

# Hrms / Tp / SWL all flat-zero (no waves)
hrms_series   = fill(0.0, length(u10_series))
tp_series     = fill(8.0, length(u10_series))   # nominal — wave dispersion needs > 0
swl_series    = fill(0.0, length(u10_series))
wangbc_series = fill(0.0, length(u10_series))   # wave angle (irrelevant)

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
        dune_decay_length = 8.0,                # base length L of triangle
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

# Annual snapshots
snap_year = Float64[0.0]
snap_zb   = Vector{Vector{Float64}}([copy(state.zb[1:state.jmax[1], 1])])
snap_tau  = Vector{Vector{Float64}}([copy(state.tau_perturbation[1:state.jmax[1]])])
dune_volume = Float64[0.0]
times_yr    = Float64[0.0]

println("\nRunning 20-year aeolian simulation...")
t0 = time()
for itime in 1:(length(timebc) - 1)
    step_bc_window!(state, cfg, itime)
    if itime % 365 == 0      # every year
        jm = state.jmax[1]
        push!(snap_year, itime / 365.0)
        push!(snap_zb,   copy(state.zb[1:jm, 1]))
        push!(snap_tau,  copy(state.tau_perturbation[1:jm]))
        # Dune volume: bed area above z = Z_VEG_CONTOUR (the contour)
        zb_now = state.zb[1:jm, 1]
        vol = sum(max.(zb_now .- Z_VEG_CONTOUR, 0.0)) * DX
        push!(dune_volume, vol)
        push!(times_yr, itime / 365.0)
    elseif itime % 30 == 0    # monthly volume probe (no full snapshot)
        jm = state.jmax[1]
        zb_now = state.zb[1:jm, 1]
        vol = sum(max.(zb_now .- Z_VEG_CONTOUR, 0.0)) * DX
        push!(dune_volume, vol)
        push!(times_yr, itime / 365.0)
    end
end
elapsed = time() - t0
@printf("Done. Wall time: %.1f s for %d daily steps.\n",
        elapsed, length(timebc) - 1)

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
@printf("Total dune build-up  : %.2f m  (above initial profile at peak)\n",
        dz_total[i_dune_peak])
@printf("Dune volume above veg contour (z=%.1f): %.2f m³/m\n",
        Z_VEG_CONTOUR, dune_volume[end])
@printf("Total beach erosion  : max %.3f m at x = %.1f m\n",
        -minimum(dz_total), state.xb[argmin(dz_total)])
@printf("Mass balance: ae_loss_landward = %.3f m³/m,  ae_loss_seaward = %.3f m³/m\n",
        state.ae_loss_landward, state.ae_loss_seaward)

# Average annual rates
avg_dune_growth = dune_volume[end] / (N_DAYS / 365)
@printf("Average dune-volume growth rate: %.3f m³/m/yr\n", avg_dune_growth)

# ------------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1500, 1100), backgroundcolor=:white)
xlo, xhi = 50.0, 200.0

# Top: profile evolution snapshots
ax_p = CM.Axis(fig[1, 1:2]; ylabel = "z (m)",
               title = "Profile evolution over 20 years (snapshots every 4 yr)")
mask = (x .>= xlo) .& (x .<= xhi)
CM.band!(ax_p, x[mask], fill(0.0, sum(mask)), z0[mask]; color = (:tan, 0.4))
CM.lines!(ax_p, x[mask], z0[mask]; color = :black, linewidth = 1.8,
          linestyle = :dash, label = "year 0 (initial)")
CM.hlines!(ax_p, [Z_VEG_CONTOUR]; color = :forestgreen, linewidth = 0.8,
           linestyle = :dash, label = "veg contour")
n_snaps = length(snap_year)
colors = CM.cgrad(:viridis, n_snaps; categorical = true)
plot_indices = 1:5:n_snaps        # every 4 years
for i in plot_indices
    m = (state.xb[1:length(snap_zb[i])] .>= xlo) .&
        (state.xb[1:length(snap_zb[i])] .<= xhi)
    CM.lines!(ax_p, state.xb[1:length(snap_zb[i])][m], snap_zb[i][m];
              color = colors[i], linewidth = 1.5,
              label = @sprintf("year %.0f", snap_year[i]))
end
CM.xlims!(ax_p, xlo, xhi)
CM.ylims!(ax_p, 0.0, max(maximum(snap_zb[end]) + 0.5, 5.0))
CM.axislegend(ax_p; position = :rb, labelsize = 9)
CM.hidexdecorations!(ax_p; grid = false)

# Middle-left: dune volume over time
ax_v = CM.Axis(fig[2, 1]; xlabel = "year", ylabel = "Dune volume (m³/m)",
               title = "Cumulative dune volume above veg contour")
CM.lines!(ax_v, times_yr, dune_volume; color = :firebrick, linewidth = 1.5)
CM.hlines!(ax_v, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)

# Middle-right: wind statistics summary
ax_w = CM.Axis(fig[2, 2]; xlabel = "year", ylabel = "u10 (m/s)",
               title = "Wind speed (daily)")
yrs = (1:length(u10_series)) ./ 365
CM.lines!(ax_w, yrs, u10_series; color = :royalblue, linewidth = 0.4, alpha = 0.7)

# Bottom-left: τ/τ₀ over the final profile
ax_t = CM.Axis(fig[3, 1]; xlabel = "x (m)", ylabel = "τ/τ₀",
               title = "Final shear-stress perturbation over the established dune")
CM.lines!(ax_t, state.xb[1:jm], snap_tau[end]; color = :firebrick, linewidth = 1.5)
CM.hlines!(ax_t, [1.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_t, xlo, xhi)
# Mark lee zones
le = findall(state.lee_zone[1:jm])
if !isempty(le)
    CM.scatter!(ax_t, state.xb[le], state.tau_perturbation[le];
                color = :royalblue, marker = :diamond, markersize = 6,
                label = "lee zone")
    CM.axislegend(ax_t; position = :rt, labelsize = 9)
end

# Bottom-right: bed change
ax_dz = CM.Axis(fig[3, 2]; xlabel = "x (m)", ylabel = "Δzb (m)",
                title = "Cumulative bed change")
CM.lines!(ax_dz, state.xb[1:jm], dz_total; color = :darkgreen, linewidth = 1.5)
CM.hlines!(ax_dz, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_dz, xlo, xhi)

CM.rowgap!(fig.layout, 5)
CM.colgap!(fig.layout, 8)
outpath = joinpath(OUTDIR, "benchmark_aeolian_dune_growth_20yr.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
