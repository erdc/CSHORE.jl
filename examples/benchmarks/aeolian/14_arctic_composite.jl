#==============================================================================
14_arctic_composite.jl — Hero benchmark: Arctic permafrost coast

Showcases the full aeolian Phase 1+2+3 stack working together:

  • Multifraction sand + gravel bed (D50 = 0.25 mm, 5 mm; 70/30)
  • Hardbottom from permafrost active-layer base (0.5 m below initial)
  • Vegetation density trap with growth/burial dynamics
  • AEOLIS-style Kroy shear with self-consistent (α,β) and σ=2 m smoothing
  • Threshold extras: sheltering ON (multifraction armouring beyond
    simple availability gating) + bedslope correction
  • 5-year run with seasonal wind climatology

Profile: bluff/upland behind a thin beach with permafrost active-layer
limiting how deep the wind can erode. Sparse Arctic-grass vegetation
on the bluff edge; bare beach below. Wind blows mostly onshore in
winter, more variable in summer.

Expected qualitative result:
  - Sand fines deflate fastest; gravel surface accumulates on the
    beach toe (armouring + sheltering reinforce each other).
  - Where active-layer is shallow, the bed bottoms out at the perma-
    frost surface; mass loss tracks how much was sand vs gravel.
  - Vegetation on the bluff edge gets buried during high-wind events
    and slowly regrows in the calm seasons.
  - τ/τ₀ over the bluff shows crest speed-up + wet-zone masking
    (no spurious shear bumps over the offshore shoreface).

This benchmark is a smoke-test for "do all the features still play
nicely together end-to-end?", not a calibration to a specific site.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Random
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, VegetationDensityTrap, WindShearConfig,
              DiffusionConfig
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# 1. Hypothetical Arctic coast profile
# ------------------------------------------------------------------
DX = 1.0
x = collect(0.0:DX:300.0)
function profile_z(xi)
    if xi <= 60.0
        # offshore shoreface
        return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0
        # 1:13 beach ramp
        return 1.5 * (xi - 60.0) / 20.0
    elseif xi <= 200.0
        # flat bare back-beach at z = +1.5 m
        return 1.5
    elseif xi <= 230.0
        # bluff/dune transition: ramp from 1.5 to 4 m over 30 m
        return 1.5 + 2.5 * (xi - 200.0) / 30.0
    else
        # upland tundra at z = +4 m
        return 4.0
    end
end
z0 = [profile_z(xi) for xi in x]

# Permafrost active layer base — only on the dry-beach-and-up region
# (offshore shoreface has no permafrost in this hypothetical setup).
ALT_DEPTH = 0.5  # active layer thickness, m
hard_z = fill(-Inf, length(x))
for j in eachindex(x)
    if x[j] >= 60                    # only beach + upland have permafrost
        hard_z[j] = z0[j] - ALT_DEPTH
    end
end

# Vegetation: sparse Arctic grass, increasing landward
function build_vegrho()
    rho = zeros(length(x))
    for (j, xj) in enumerate(x)
        if xj < 200.0
            rho[j] = 0.0                          # bare beach
        elseif xj <= 230.0
            rho[j] = 0.4 * (xj - 200.0) / 30.0    # ramp 0 → 0.4 (sparse)
        else
            rho[j] = 0.4                          # upland tundra cover
        end
    end
    return rho
end

println("=== Arctic composite benchmark ===")
@printf("Profile: 300 m × 1 m grid. Beach toe x=60, back-beach 1.5 m,\n")
@printf("         bluff transition 200-230 m, tundra at 4 m.\n")
@printf("Permafrost active-layer base: %.2f m below initial bed (x ≥ 60 m).\n",
        ALT_DEPTH)
@printf("Vegetation: ramp 0 → 0.4 over 200-230 m (sparse Arctic cover).\n\n")

# ------------------------------------------------------------------
# 2. Synthetic 5-year wind climatology with seasonal cycle
# ------------------------------------------------------------------
N_DAYS = 1 * 365      # 1 year — enough to exercise all features integrated;
                      # longer runs without avalanching / wave redistribution
                      # produce unphysically tall dune piles since the
                      # aeolian-only mode has no opposing redistribution.
Random.seed!(20250425)

day_of_year = (1:N_DAYS) .% 365
# Seasonal modulation: 1.4× in winter (DJF), 0.7× in summer (JJA)
seasonal = 1.0 .+ 0.35 .* sin.(2π .* (day_of_year .- 90) ./ 365)
sigma_w = 5.5    # → mean ≈ 6.9 m/s with seasonal modulation

u10_series = Float64[]
for d in 1:N_DAYS
    U = max(rand(), 1e-12)
    u = sigma_w * seasonal[d] * sqrt(-2 * log(U))
    push!(u10_series, u)
end
u10_series .= min.(u10_series, 24.0)

# Direction: 100% onshore for this aeolian-only test. Aeolian-only mode
# (no waves) cannot redistribute offshore-wind-disposed sand from the
# swash zone — wave-aeolian coupling (Phase 3 deferred item) would
# normally redistribute that mass each tide. Without it, offshore-wind
# disposal accumulates as unphysical mass piles at the seaward edge
# of the active beach. Restrict to onshore winds so this benchmark
# is a clean integration test of the dune-building loop.
wangle_series = Float64[]
for d in 1:N_DAYS
    push!(wangle_series, deg2rad((rand() - 0.5) * 60))   # within ±30° of shore-normal
end

SECONDS_PER_DAY = 86400.0
timebc = collect(0.0:SECONDS_PER_DAY:(N_DAYS * SECONDS_PER_DAY))
push!(u10_series, u10_series[end])
push!(wangle_series, wangle_series[end])

# Sentinel-pad all wave/SWL arrays to match
hrms_series   = fill(0.0, length(u10_series))
tp_series     = fill(8.0, length(u10_series))
swl_series    = fill(0.0, length(u10_series))
wangbc_series = fill(0.0, length(u10_series))

@printf("Wind: %d daily records, mean = %.2f m/s, max = %.2f m/s\n",
        length(u10_series),
        sum(u10_series)/length(u10_series),
        maximum(u10_series))

# ------------------------------------------------------------------
# 3. Build config + run
# ------------------------------------------------------------------
vegrho_init = build_vegrho()

cfg = build_config(
    dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
    hardbottom_z = hard_z,
    friction = 0.003,
    timebc = timebc,
    tpbc   = tp_series,   hrmsbc = hrms_series,
    swlbc  = swl_series,  wangbc = wangbc_series,
    w10    = u10_series,  wangle = wangle_series,
    options = OptionFlags(
        iprofl = 1, iangle = 0, isedav = 1,
        iaeolian = 1, iwindshear = 1, iwind = 0),
    sediment = make_sediment(d50 = 0.25e-3),
    multifraction = MultifractionConfig(
        grain_sizes = [0.25e-3, 5.0e-3], nlayers = 5,
        layer_thickness = 0.20, porosity = 0.4,
        initial_fractions = [0.7, 0.3],   # 70% sand, 30% gravel
        transport_formula = :size_adaptive),
    aeolian = AeolianConfig(
        trapping = VegetationDensityTrap(
            vegrho = copy(vegrho_init), alpha = 4.0,
            dynamics_enabled = true,
            vegrho_eq = copy(vegrho_init),
            tau_growth = 2.0 * 365 * 86400.0,    # 2 yr (Arctic regrowth is slow)
            k_burial = 4.0,
        ),
        Ck = 1.8, saturation_length = 5.0,
        dune_decay_length = 8.0,
        deposition_shape = :triangular,
        # Threshold extras
        iuth_sheltering = true,
        iuth_bedslope   = true,
        sheltering_msigma = 1.5,
    ),
    windshear = WindShearConfig(
        shear_method = :aeolis_kroy,
        aeolis_length_scale = 30.0,
        tau_smooth_sigma = 2.0,
        mask_bathymetry = true,
        lee_slope = 0.4,
    ),
    # Hillslope diffusion — avalanches the slip-face when it exceeds
    # the angle-of-repose. Without this, the triangular kernel can
    # build dunes with steeper-than-physical lee faces over long runs.
    # `max_diffusivity` floored at 1 m²/day so the CFL sub-step doesn't
    # explode on this fine 1 m grid.
    diffusion = DiffusionConfig(D_base = 0.005,
                                 max_diffusivity = 1.0,
                                 thermal_control = false),
)

state = initialize_state(cfg)
apply_initial_bathymetry!(state, cfg)
compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

# Yearly snapshots
snap_year = Float64[0.0]
snap_zb     = Vector{Vector{Float64}}([copy(state.zb[1:state.jmax[1], 1])])
snap_vegrho = Vector{Vector{Float64}}([copy(cfg.aeolian.trapping.vegrho)])
snap_sandfrac = Vector{Vector{Float64}}([copy(state.active_frac[1:state.jmax[1], 1])])

println("\nRunning 5-year Arctic composite simulation...")
t0 = time()
for itime in 1:(length(timebc) - 1)
    step_bc_window!(state, cfg, itime)
    if itime % 365 == 0
        push!(snap_year, itime / 365.0)
        push!(snap_zb,     copy(state.zb[1:state.jmax[1], 1]))
        push!(snap_vegrho, copy(cfg.aeolian.trapping.vegrho))
        push!(snap_sandfrac, copy(state.active_frac[1:state.jmax[1], 1]))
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
sandfrac_final = state.active_frac[1:jm, 1]

# Where did the bed bottom out at the hardbottom?
on_hardbottom = falses(jm)
@inbounds for j in 1:jm
    zh = state.zb_hard[j, 1]
    if isfinite(zh) && abs(zb_final[j] - zh) < 1e-4
        on_hardbottom[j] = true
    end
end
n_on_hard = count(on_hardbottom)

println()
@printf("=== Final state after %.0f years ===\n", N_DAYS / 365)
@printf("Max erosion        : %+.3f m at x = %.1f m\n",
        minimum(dz_total), state.xb[argmin(dz_total)])
@printf("Max accretion      : %+.3f m at x = %.1f m\n",
        maximum(dz_total), state.xb[argmax(dz_total)])
@printf("Cells on hardbottom: %d / %d (%.0f%% of profile bottomed out)\n",
        n_on_hard, jm, 100 * n_on_hard / jm)
@printf("Mass balance       : ae_loss_landward = %.2f m³/m,  seaward = %.2f m³/m\n",
        state.ae_loss_landward, state.ae_loss_seaward)

# Bluff-edge probe (where vegetation transitions)
i_bluff = findfirst(xi -> xi >= 215.0, state.xb[1:jm])
@printf("\nBluff probe (x=%.0f m, where vegrho is mid-ramp):\n",
        state.xb[i_bluff])
@printf("  Initial sand frac: %.3f,  Final: %.3f  (Δ = %+.3f)\n",
        snap_sandfrac[1][i_bluff], sandfrac_final[i_bluff],
        sandfrac_final[i_bluff] - snap_sandfrac[1][i_bluff])
@printf("  Initial vegrho   : %.3f,  Final: %.3f  (Δ = %+.3f)\n",
        snap_vegrho[1][i_bluff], snap_vegrho[end][i_bluff],
        snap_vegrho[end][i_bluff] - snap_vegrho[1][i_bluff])
@printf("  Bed change       : %+.3f m\n", dz_total[i_bluff])

# Beach-toe probe (saturation-ramp zone)
i_toe = findfirst(xi -> xi >= 80.0, state.xb[1:jm])
@printf("\nBeach-toe probe (x=%.0f m, saturation-ramp donor):\n",
        state.xb[i_toe])
@printf("  Initial sand frac: %.3f,  Final: %.3f  (Δ = %+.3f)\n",
        snap_sandfrac[1][i_toe], sandfrac_final[i_toe],
        sandfrac_final[i_toe] - snap_sandfrac[1][i_toe])
@printf("  Bed change       : %+.3f m\n", dz_total[i_toe])
@printf("  On hardbottom    : %s\n", on_hardbottom[i_toe] ? "YES" : "no")

# ------------------------------------------------------------------
# 5. Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1500, 1200), backgroundcolor=:white)
xlo, xhi = 50.0, 280.0

# Top: profile + hardbottom
ax_p = CM.Axis(fig[1, 1:2]; ylabel = "z (m)",
               title = @sprintf("5-yr Arctic composite — %d days, mean wind %.1f m/s",
                                N_DAYS, sum(u10_series)/length(u10_series)))
mask = (x .>= xlo) .& (x .<= xhi)
CM.band!(ax_p, x[mask], fill(0.0, sum(mask)), z0[mask]; color = (:tan, 0.4))
CM.lines!(ax_p, x[mask], z0[mask]; color = :black, linewidth = 1.6,
          linestyle = :dash, label = "year 0")
n_snaps = length(snap_year)
colors = CM.cgrad(:viridis, n_snaps; categorical = true)
for i in 1:n_snaps
    m = (state.xb[1:jm] .>= xlo) .& (state.xb[1:jm] .<= xhi)
    CM.lines!(ax_p, state.xb[1:jm][m], snap_zb[i][m];
              color = colors[i], linewidth = 1.5,
              label = @sprintf("year %.0f", snap_year[i]))
end
# hardbottom dotted
hard_mask = isfinite.(hard_z) .& mask
CM.lines!(ax_p, x[hard_mask], hard_z[hard_mask];
          color = :red, linewidth = 1.0, linestyle = :dot,
          label = "permafrost active-layer base")
CM.xlims!(ax_p, xlo, xhi)
CM.axislegend(ax_p; position = :rb, labelsize = 9)
CM.hidexdecorations!(ax_p; grid = false)

# Middle-left: surface sand fraction
ax_s = CM.Axis(fig[2, 1]; ylabel = "Surface sand fraction",
               title = "Sand surface fraction — armouring on beach toe, intact on bluff")
CM.lines!(ax_s, state.xb[1:jm], snap_sandfrac[1];
          color = :black, linewidth = 1.6, linestyle = :dash, label = "year 0")
for i in 2:n_snaps
    CM.lines!(ax_s, state.xb[1:jm], snap_sandfrac[i];
              color = colors[i], linewidth = 1.0,
              label = i == n_snaps ? @sprintf("year %.0f", snap_year[i]) : nothing)
end
CM.xlims!(ax_s, xlo, xhi)
CM.ylims!(ax_s, 0.0, 1.0)
CM.axislegend(ax_s; position = :rt, labelsize = 9)

# Middle-right: vegetation density evolution
ax_v = CM.Axis(fig[2, 2]; ylabel = "ρ_veg",
               title = "Vegetation cover — burial near bluff edge")
CM.lines!(ax_v, x, snap_vegrho[1]; color = :black, linewidth = 1.6,
          linestyle = :dash, label = "year 0")
for i in 2:n_snaps
    CM.lines!(ax_v, x, snap_vegrho[i]; color = colors[i], linewidth = 1.0,
              label = i == n_snaps ? @sprintf("year %.0f", snap_year[i]) : nothing)
end
CM.xlims!(ax_v, xlo, xhi)
CM.ylims!(ax_v, -0.05, 0.6)
CM.axislegend(ax_v; position = :rt, labelsize = 9)

# Bottom-left: τ/τ₀ — final
ax_t = CM.Axis(fig[3, 1]; xlabel = "x (m)", ylabel = "τ/τ₀",
               title = "Final shear-stress perturbation (AEOLIS Kroy + σ=2 m smooth)")
CM.lines!(ax_t, state.xb[1:jm], state.tau_perturbation[1:jm];
          color = :firebrick, linewidth = 1.5)
CM.hlines!(ax_t, [1.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_t, xlo, xhi)

# Bottom-right: Δzb with hardbottom-clamp marker
ax_dz = CM.Axis(fig[3, 2]; xlabel = "x (m)", ylabel = "Δzb (m)",
                title = "Cumulative bed change — red marks cells at hardbottom")
CM.lines!(ax_dz, state.xb[1:jm], dz_total; color = :darkgreen, linewidth = 1.5)
CM.hlines!(ax_dz, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)
if n_on_hard > 0
    j_on = findall(on_hardbottom)
    CM.scatter!(ax_dz, state.xb[1:jm][j_on], dz_total[j_on];
                color = :red, marker = :cross, markersize = 6)
end
CM.xlims!(ax_dz, xlo, xhi)

CM.rowgap!(fig.layout, 5)
CM.colgap!(fig.layout, 8)
outpath = joinpath(OUTDIR, "benchmark_aeolian_arctic_composite.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
