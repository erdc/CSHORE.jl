#==============================================================================
15_thermal_coupled_arctic.jl — Thermal-coupled Arctic aeolian benchmark

Steps beyond `14_arctic_composite` by replacing the static permafrost
hardbottom with the **dynamic thermal/permafrost submodel**: each node
has its own column-resolved heat equation, the active layer thickness
(ALT) advances as summers thaw and winters refreeze, and `state.zb_hard`
is updated each BC window from `zb - ALT`.

This means the **floor under the aeolian erosion is itself seasonal**:

  • Late winter (March-April): ALT ≈ 0 → hardbottom essentially at the
    bed surface → aeolian winds cannot dig into the frozen substrate.
  • Late summer (August-September): ALT ≈ 0.5-0.8 m → wind can mobilise
    sand from a half-metre-thick thawed layer → erosion rates peak.
  • Refreeze in autumn → wind resumes mobilising only the very thin
    surface layer that hasn't yet refrozen.

This is the real Arctic-coast feedback: aeolian erosion intensity is
gated by the seasonal thermal regime, not just by wind statistics.

Setup:
  • Same hypothetical Arctic profile as 14_*
  • Thermal column at every node (T_init = -5 °C, organic-rich silt
    moisture = 35%)
  • 2-year run with realistic Arctic surface-temperature cycle
    (mean -8 °C, amplitude 20 °C → -28 °C winter / +12 °C summer)
  • Same aeolian feature stack as 14_* (multifraction, vegetation
    dynamics, AEOLIS Kroy, threshold extras, hillslope diffusion)

Diagnostic: ALT(t) at the beach toe — should oscillate seasonally
between 0 (winter) and 0.4-0.6 m (summer), and the bed-elevation
record at the same cell should track ALT (i.e., aeolian erosion
follows the seasonal thaw curve).
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Random
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, VegetationDensityTrap, WindShearConfig,
              DiffusionConfig, ThermalConfig, ThermalBoundaryTimeSeries
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# Same profile as 14_*
DX = 1.0
x = collect(0.0:DX:300.0)
function profile_z(xi)
    if xi <= 60.0;  return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0; return 1.5 * (xi - 60.0) / 20.0
    elseif xi <= 200.0; return 1.5
    elseif xi <= 230.0; return 1.5 + 2.5 * (xi - 200.0) / 30.0
    else; return 4.0
    end
end
z0 = [profile_z(xi) for xi in x]

function build_vegrho()
    rho = zeros(length(x))
    for (j, xj) in enumerate(x)
        if xj < 200.0; rho[j] = 0.0
        elseif xj <= 230.0; rho[j] = 0.4 * (xj - 200.0) / 30.0
        else; rho[j] = 0.4
        end
    end
    return rho
end

println("=== Thermal-coupled Arctic aeolian benchmark ===")

# 2 years of daily wind + 6-hourly thermal forcing
N_DAYS = 2 * 365
SECONDS_PER_DAY = 86400.0
timebc = collect(0.0:SECONDS_PER_DAY:(N_DAYS * SECONDS_PER_DAY))
ntimes = length(timebc)

# Wind: same Rayleigh+seasonal as 14_*
Random.seed!(20250425)
day_of_year = (1:N_DAYS) .% 365
seasonal = 1.0 .+ 0.35 .* sin.(2π .* (day_of_year .- 90) ./ 365)
sigma_w = 5.5

u10_series = Float64[]
for d in 1:N_DAYS
    U = max(rand(), 1e-12)
    u = sigma_w * seasonal[d] * sqrt(-2 * log(U))
    push!(u10_series, u)
end
u10_series .= min.(u10_series, 24.0)
push!(u10_series, u10_series[end])
wangle_series = [deg2rad((rand() - 0.5) * 60) for d in 1:N_DAYS]
push!(wangle_series, wangle_series[end])

hrms_series   = fill(0.0, ntimes)
tp_series     = fill(8.0, ntimes)
swl_series    = fill(0.0, ntimes)
wangbc_series = fill(0.0, ntimes)

# Thermal forcing: realistic Arctic surface temperature cycle
# T_air = -8 + 20·sin(2π·(d-200)/365)  → range -28°C (winter) to +12°C (summer)
# Sample every 6 hours
SECONDS_PER_6H = 6 * 3600.0
n_thermal = N_DAYS * 4 + 1
thermal_time = collect(0.0:SECONDS_PER_6H:(N_DAYS * SECONDS_PER_DAY))
T_air_series = [-8.0 +
    20.0 * sin(2π * ((t / SECONDS_PER_DAY) - 200) / 365) +
    5.0 * (rand() - 0.5)              # ±2.5 °C noise
    for t in thermal_time]
T_water_series = [-1.5 +
    8.0 * sin(2π * ((t / SECONDS_PER_DAY) - 220) / 365)
    for t in thermal_time]
@printf("Thermal forcing: T_air mean = %.1f°C, range %.1f → %.1f°C\n",
        sum(T_air_series)/length(T_air_series),
        minimum(T_air_series), maximum(T_air_series))
@printf("                 T_water mean = %.1f°C, range %.1f → %.1f°C\n",
        sum(T_water_series)/length(T_water_series),
        minimum(T_water_series), maximum(T_water_series))

# ----- Build config ------------------------------------------------
cfg = build_config(
    dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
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
        initial_fractions = [0.7, 0.3],
        transport_formula = :size_adaptive),
    aeolian = AeolianConfig(
        trapping = VegetationDensityTrap(
            vegrho = build_vegrho(), alpha = 4.0,
            dynamics_enabled = true,
            vegrho_eq = build_vegrho(),
            tau_growth = 2.0 * 365 * 86400.0,
            k_burial = 4.0,
        ),
        Ck = 1.8, saturation_length = 5.0,
        dune_decay_length = 8.0,
        deposition_shape = :triangular,
        iuth_sheltering = true, iuth_bedslope = true,
        sheltering_msigma = 1.5,
    ),
    windshear = WindShearConfig(
        shear_method = :aeolis_kroy,
        aeolis_length_scale = 30.0,
        tau_smooth_sigma = 2.0,
        mask_bathymetry = true,
        lee_slope = 0.4,
    ),
    diffusion = DiffusionConfig(D_base = 0.005,
                                 max_diffusivity = 1.0,
                                 thermal_control = false),
    # ---- Thermal / permafrost submodel ----
    thermal = ThermalConfig(
        nz = 20, dz = 0.1,                    # 2 m column, 10 cm cells
        T_init = -5.0,
        T_lower = -3.0,                       # bottom of column (warm permafrost)
        moisture = 0.35,
        cfl_safety = 0.3,
    ),
    thermal_time = thermal_time,
    T_air = T_air_series,
    T_water = T_water_series,
)

state = initialize_state(cfg)
apply_initial_bathymetry!(state, cfg)
compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

# When using `step_bc_window!` directly (bypassing `run_simulation!`),
# thermal state must be initialized manually — `run_simulation!`
# normally does this between `apply_initial_bathymetry!` and the
# step loop. Without this, `step_bc_window!` would see `state.thermal
# == nothing` and the thermal solver would be skipped.
if cfg.thermal !== nothing
    state.thermal = CSHORE.initialize_thermal_state(cfg.thermal, state)
    for l in 1:cfg.options.iline
        jmax = state.jmax[l]
        @inbounds for j in 1:jmax
            state.zb_hard[j, l] = state.zb[j, l] - state.thermal.ALT[j]
        end
    end
end

# Snapshots: profiles + ALT
i_toe = findfirst(xi -> xi >= 80.0, x)
snap_t      = Float64[0.0]
snap_zb     = Vector{Vector{Float64}}([copy(state.zb[1:state.jmax[1], 1])])
snap_alt    = Vector{Vector{Float64}}([Float64[]])
snap_ALT_toe = Float64[0.0]
snap_zb_toe  = Float64[state.zb[i_toe, 1]]

println("\nRunning 2-yr thermal-coupled aeolian simulation...")
t0 = time()
for itime in 1:(ntimes - 1)
    step_bc_window!(state, cfg, itime)
    if itime % 30 == 0
        push!(snap_t, state.time / SECONDS_PER_DAY)
        push!(snap_zb_toe, state.zb[i_toe, 1])
        if state.thermal !== nothing
            push!(snap_ALT_toe, state.thermal.ALT[i_toe])
        else
            push!(snap_ALT_toe, 0.0)
        end
    end
    if itime % 90 == 0
        push!(snap_zb, copy(state.zb[1:state.jmax[1], 1]))
        if state.thermal !== nothing
            push!(snap_alt, copy(state.thermal.ALT[1:state.jmax[1]]))
        else
            push!(snap_alt, Float64[])
        end
    end
end
elapsed = time() - t0
@printf("Done. Wall time: %.1f s.\n", elapsed)

# ----- Diagnostics ---------------------------------------------------
jm = state.jmax[1]
zb_final = state.zb[1:jm, 1]
dz_total = zb_final .- z0[1:jm]
ALT_final = state.thermal !== nothing ? state.thermal.ALT[1:jm] : zeros(jm)

println()
@printf("=== After %.0f years ===\n", N_DAYS / 365)
@printf("Max erosion : %+.3f m at x = %.1f m\n",
        minimum(dz_total), state.xb[argmin(dz_total)])
@printf("Max accretion: %+.3f m at x = %.1f m\n",
        maximum(dz_total), state.xb[argmax(dz_total)])
@printf("Final ALT range: %.3f → %.3f m  (mean %.3f m)\n",
        minimum(ALT_final[60:end]), maximum(ALT_final[60:end]),
        sum(ALT_final[60:end])/length(60:length(ALT_final)))
@printf("Mass balance : ae_loss_landward = %.2f m³/m,  seaward = %.2f m³/m\n",
        state.ae_loss_landward, state.ae_loss_seaward)

@printf("\nALT seasonality at beach toe (x=80 m, sampled monthly):\n")
@printf("  %-10s   %-10s   %-10s\n", "day", "ALT (m)", "zb (m)")
for ti in 1:5:length(snap_t)
    @printf("  %10.0f   %10.3f   %10.3f\n",
            snap_t[ti], snap_ALT_toe[ti], snap_zb_toe[ti])
end

# ----- Plot ----------------------------------------------------------
fig = CM.Figure(size=(1500, 1100), backgroundcolor=:white)

# Top: profile evolution
ax_p = CM.Axis(fig[1, 1:2]; ylabel = "z (m)",
               title = "Profile evolution — thermal-coupled Arctic aeolian (2 yr)")
mask = (x .>= 50) .& (x .<= 280)
CM.band!(ax_p, x[mask], fill(-1.0, sum(mask)), z0[mask]; color = (:tan, 0.4))
CM.lines!(ax_p, x[mask], z0[mask]; color = :black, linewidth = 1.6,
          linestyle = :dash, label = "year 0")
n_snaps = length(snap_zb)
colors = CM.cgrad(:viridis, n_snaps; categorical = true)
for i in 2:n_snaps
    CM.lines!(ax_p, state.xb[1:length(snap_zb[i])], snap_zb[i];
              color = colors[i], linewidth = 1.2,
              label = i == n_snaps ? @sprintf("year %.1f", snap_t[end]/365) : nothing)
end
# final hardbottom (current zb_hard from thermal)
CM.lines!(ax_p, state.xb[1:jm], state.zb_hard[1:jm, 1];
          color = :red, linewidth = 1.2, linestyle = :dot,
          label = "final permafrost top")
CM.xlims!(ax_p, 50, 280)
CM.axislegend(ax_p; position = :rb, labelsize = 9)
CM.hidexdecorations!(ax_p; grid = false)

# Middle: ALT(x) snapshots
ax_a = CM.Axis(fig[2, 1:2]; ylabel = "ALT (m)",
               title = "Active-layer thickness — seasonal thaw cycle visible")
for i in 2:length(snap_alt)
    if !isempty(snap_alt[i])
        CM.lines!(ax_a, state.xb[1:length(snap_alt[i])], snap_alt[i];
                  color = colors[min(i, length(colors))], linewidth = 1.0)
    end
end
CM.hlines!(ax_a, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_a, 50, 280)
CM.hidexdecorations!(ax_a; grid = false)

# Bottom-left: ALT(t) at beach-toe probe
ax_t1 = CM.Axis(fig[3, 1]; xlabel = "Day", ylabel = "ALT (m)",
                title = @sprintf("ALT at x = %.0f m (seasonal thaw curve)",
                                  state.xb[i_toe]))
CM.lines!(ax_t1, snap_t, snap_ALT_toe; color = :firebrick, linewidth = 1.5)
CM.hlines!(ax_t1, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)

# Bottom-right: zb(t) at the same probe — should track ALT inversely
ax_t2 = CM.Axis(fig[3, 2]; xlabel = "Day", ylabel = "Bed elevation (m)",
                title = @sprintf("zb at x = %.0f m (aeolian erosion limited by thaw)",
                                  state.xb[i_toe]))
CM.lines!(ax_t2, snap_t, snap_zb_toe; color = :darkgreen, linewidth = 1.5)
# overlay zb_hard at this cell — the floor
hard_toe = z0[i_toe] .- snap_ALT_toe
CM.lines!(ax_t2, snap_t, hard_toe;
          color = :red, linewidth = 1.0, linestyle = :dot,
          label = "permafrost top")
CM.axislegend(ax_t2; position = :rt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
CM.colgap!(fig.layout, 8)
outpath = joinpath(OUTDIR, "benchmark_aeolian_thermal_coupled.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
