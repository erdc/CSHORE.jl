#!/usr/bin/env julia
#=============================================================================
interactive_setup.jl — CSHORE.jl simulation driver

Edit ONLY the USER SETTINGS block below, then run:
    julia --project=. examples/interactive_setup.jl

Outputs (in examples/movie_output/interactive/):
  - 8+ PNG diagnostic figures (profile, waves, transport, composition, ...)
  - Multi-panel MP4 animation
  - NetCDF output file
=============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, ".."))
using CSHORE
import CairoMakie, NCDatasets, Dates
using Printf

# ╔═══════════════════════════════════════════════════════════════════════════╗
# ║                         USER SETTINGS                                    ║
# ║  Change these values to configure your simulation. Everything below      ║
# ║  this block runs automatically.                                          ║
# ╚═══════════════════════════════════════════════════════════════════════════╝

# ── Profile ──────────────────────────────────────────────────────────────────
#   Options: :arctic_bluff, :beach_dune, :planar_beach, :rocky_shore
PROFILE         = :arctic_bluff
OFFSHORE_DEPTH  = 10.0       # (m)
BEACH_SLOPE     = 0.04
BEACH_WIDTH     = 25.0      # (m)
BLUFF_HEIGHT    = 5.0       # dune or bluff height (m)
BLUFF_SLOPE     = 0.25      # dune or bluff face slope
DX              = 5.0       # grid spacing (m)

# ── Sediment ─────────────────────────────────────────────────────────────────
#   Options: :fine_sand, :medium_sand, :coarse_gravel, :arctic_mix
#   Or :custom with GRAIN_SIZES and GRAIN_FRACTIONS below
SEDIMENT        = :arctic_mix
GRAIN_SIZES     = [0.063e-3, 0.3e-3, 2.0e-3]   # (m) — used only if SEDIMENT = :custom
GRAIN_FRACTIONS = [0.3, 0.5, 0.2]               # must sum to 1.0

# ── Transport formula ────────────────────────────────────────────────────────
#   :original        — CSHORE erfc formula for all sizes (FORTRAN parity)
#   :size_adaptive   — CSHORE for sand (d<2mm), Meyer-Peter-Müller for gravel (d≥2mm)
#   :soulsby_vanrijn — Soulsby-Van Rijn (1997) for all sizes
TRANSPORT_FORMULA = :size_adaptive

# ── Spatial grain-size variability ───────────────────────────────────────────
#   true  = realistic zonation (silt bluff → gravel beach → sand offshore)
#   false = uniform initial composition everywhere
SPATIAL_GRAINS  = true

# Fractions per zone: [silt, sand, gravel] — each row sums to 1.0
# These represent the initial bed composition in each geomorphic zone.
OFFSHORE_FRACS  = [0.05, 0.80, 0.15]   # shelf: sand-dominated, minor silt/gravel
BEACH_FRACS     = [0.05, 0.25, 0.70]   # beach: gravel-dominated lag deposit
BLUFF_FRACS     = [0.80, 0.15, 0.05]   # bluff: silt-dominated frozen permafrost

# ── Smoothing (controls composition noise vs sharpness) ──────────────────────
#   Higher values = smoother (less noise, less detail)
#   Lower values  = sharper (more noise, more detail)
#   Set to 0 to disable any specific smoothing
FACE_FLUX_SMOOTH    = 3     # 1-2-1 passes on face fluxes (default 3)
PICKUP_SMOOTH       = 20    # 1-2-1 passes on pickup field (default 10)
COMPOSITION_SMOOTH  = 10    # 1-2-1 passes on active composition (default 1, try 2-4 to reduce checkerboard)

# ── Wave forcing ─────────────────────────────────────────────────────────────
#   Options: :constant, :storm, :seasonal
WAVE_TYPE       = :seasonal
HRMS            = 1.0       # RMS wave height (m), or peak for :storm
TP              = 8.0       # peak period (s)
SWL             = 0.0       # still water level / storm surge (m)
WAVE_ANGLE      = 0.0       # wave angle (degrees, 0 = shore-normal)
DURATION_DAYS   = 365       # simulation length (days)
DT_HOURS        = 1.0       # model boundary-condition time step (hours)

# ── Output ───────────────────────────────────────────────────────────────────
OUTPUT_INTERVAL_HOURS = 12.0  # NetCDF output interval (hours). Set to 0 for every BC step.
                              # Larger values = smaller files. E.g., 24.0 for daily snapshots.

# ── Nature-based solutions ───────────────────────────────────────────────────
#   List any combination: :eelgrass, :kelp, :beach_grass, :dune_grass,
#                         :log_jam, :breakwater, :nourishment
#   Empty vector [] = no NbS
NBS             = Symbol[]
# NBS           = [:eelgrass]
# NBS           = [:beach_grass, :nourishment]
# NBS           = [:breakwater]

# ── Overtopping ──────────────────────────────────────────────────────────────
OVERTOPPING     = false     # true to enable wave overtopping (IOVER=1)
CREST_ELEV      = NaN       # crest elevation (m) — NaN = auto-detect

# ── Hillslope diffusion ──────────────────────────────────────────────────────
#   Non-wave gravity-driven mass wasting. Steep slopes above the angle of
#   repose slump and diffuse. Blocked where ground is frozen (thermal control).
DIFFUSION       = true     # true to enable hillslope diffusion
D_BASE          = 10.0      # base diffusivity (m²/day) — gentle slopes
CRITICAL_SLOPE  = 0.2       # critical slope angle (rad, ~40°)
SLOPE_EXPONENT  = 2.0       # nonlinearity (1=linear, 2=quadratic)

# ── Thermal / permafrost ─────────────────────────────────────────────────────
THERMAL         = true    # true to enable permafrost coupling
T_SUMMER        = 100.0      # peak summer air temperature (°C)
T_WINTER        = 10.0     # peak winter air temperature (°C)

# ── Output ───────────────────────────────────────────────────────────────────
MAKE_MOVIE      = true      # generate multi-panel MP4 animation
MOVIE_FPS       = 15        # frames per second

# ╔═══════════════════════════════════════════════════════════════════════════╗
# ║                    AUTOMATED SETUP (do not edit below)                   ║
# ╚═══════════════════════════════════════════════════════════════════════════╝

OUTDIR = joinpath(@__DIR__, "movie_output", "interactive")
mkpath(OUTDIR)

# ── 1. Build profile ─────────────────────────────────────────────────────────
x, z = if PROFILE == :arctic_bluff
    arctic_bluff_profile(; offshore_depth=OFFSHORE_DEPTH, beach_slope=BEACH_SLOPE,
        beach_width=BEACH_WIDTH, bluff_height=BLUFF_HEIGHT, bluff_slope=BLUFF_SLOPE, dx=DX)
elseif PROFILE == :beach_dune
    beach_dune_profile(; offshore_depth=OFFSHORE_DEPTH, beach_slope=BEACH_SLOPE,
        beach_width=BEACH_WIDTH, dune_height=BLUFF_HEIGHT,
        dune_width=BLUFF_HEIGHT/BLUFF_SLOPE, dx=DX)
elseif PROFILE == :planar_beach
    planar_beach(; offshore_depth=OFFSHORE_DEPTH, slope=BEACH_SLOPE, dx=DX)
elseif PROFILE == :rocky_shore
    rocky_shore_profile(; offshore_depth=OFFSHORE_DEPTH, cliff_height=BLUFF_HEIGHT, dx=DX)
else
    error("Unknown PROFILE: $PROFILE")
end
println("Profile ($PROFILE): $(length(x)) nodes, x ∈ [$(x[1]), $(x[end])] m")

# ── 2. Build sediment ────────────────────────────────────────────────────────
mf = if SEDIMENT == :fine_sand;       sediment_fine_sand()
elseif SEDIMENT == :medium_sand;      sediment_medium_sand()
elseif SEDIMENT == :coarse_gravel;    sediment_coarse_gravel()
elseif SEDIMENT == :arctic_mix;       sediment_arctic_mix()
elseif SEDIMENT == :custom
    sediment_custom(; grain_sizes=GRAIN_SIZES, fractions=GRAIN_FRACTIONS)
else error("Unknown SEDIMENT: $SEDIMENT")
end
# Build spatial fractions if requested
spatial_frac_matrix = if SPATIAL_GRAINS && length(mf.grain_sizes) > 1
    spatially_varying_fractions(x, z, mf.grain_sizes;
        offshore_fracs = OFFSHORE_FRACS,
        beach_fracs    = BEACH_FRACS,
        bluff_fracs    = BLUFF_FRACS,
        transition_width = 30.0)
else
    zeros(0, 0)
end

# Apply user smoothing settings + spatial fractions
mf = MultifractionConfig(;
    grain_sizes                = mf.grain_sizes,
    nlayers                    = mf.nlayers,
    layer_thickness            = mf.layer_thickness,
    porosity                   = mf.porosity,
    initial_fractions          = mf.initial_fractions,
    initial_fractions_spatial  = spatial_frac_matrix,
    n_face_flux_smooth         = FACE_FLUX_SMOOTH,
    n_pickup_smooth            = PICKUP_SMOOTH,
    n_composition_smooth       = COMPOSITION_SMOOTH,
    transport_formula          = TRANSPORT_FORMULA,
)
nf = length(mf.grain_sizes)
println("Sediment ($SEDIMENT): $nf fractions — $(mf.grain_sizes .* 1e3) mm")
if SPATIAL_GRAINS && nf > 1
    println("  Spatial composition: offshore=$(OFFSHORE_FRACS) → beach=$(BEACH_FRACS) → bluff=$(BLUFF_FRACS)")
end
println("Smoothing: face_flux=$(FACE_FLUX_SMOOTH), pickup=$(PICKUP_SMOOTH), composition=$(COMPOSITION_SMOOTH)")

# ── 3. Build waves ───────────────────────────────────────────────────────────
wf = if WAVE_TYPE == :constant
    constant_waves(; hrms=HRMS, tp=TP, swl=SWL, angle=WAVE_ANGLE,
        duration_days=DURATION_DAYS, dt_hours=DT_HOURS)
elseif WAVE_TYPE == :storm
    storm_sequence(; hrms_peak=HRMS, tp_peak=TP, surge_peak=SWL,
        angle=WAVE_ANGLE, duration_hours=DURATION_DAYS*24.0, dt_hours=DT_HOURS)
elseif WAVE_TYPE == :seasonal
    seasonal_waves(; hrms_summer=HRMS*0.5, hrms_winter=HRMS, tp=TP,
        duration_years=DURATION_DAYS/365.25, dt_hours=DT_HOURS)
else error("Unknown WAVE_TYPE: $WAVE_TYPE")
end
output_interval_s = OUTPUT_INTERVAL_HOURS * 3600.0
println("Waves ($WAVE_TYPE): $(length(wf.timebc)) BC steps (dt=$(DT_HOURS)h), $(DURATION_DAYS) days")
println("NetCDF output every $(OUTPUT_INTERVAL_HOURS)h → ~$(round(Int, DURATION_DAYS*24/max(OUTPUT_INTERVAL_HOURS,DT_HOURS))) snapshots")

# ── 4. Build NbS ─────────────────────────────────────────────────────────────
vegetation = nothing; hardbottom_z = nothing; iveg = 0; idiss = 0
for n in NBS
    if n == :eelgrass
        vegetation = nbs_eelgrass(x, z); iveg = 3; idiss = 1
    elseif n == :kelp
        vegetation = nbs_kelp(x, z); iveg = 3; idiss = 1
    elseif n == :beach_grass
        si = findfirst(zi -> zi ≥ 0.0, z); bi = findfirst(zi -> zi ≥ 2.0, z)
        (si !== nothing && bi !== nothing) && (vegetation = nbs_beach_grass(x, z; x_start=x[si], x_end=x[bi]); iveg = 1)
    elseif n == :dune_grass
        cx = x[argmax(z)]
        vegetation = nbs_dune_grass(x, z; x_start=cx-20.0, x_end=cx+10.0); iveg = 1
    elseif n == :log_jam
        si = findfirst(zi -> zi ≥ 0.0, z)
        si !== nothing && (vegetation = nbs_log_jam(x, z; x_center=x[si]+20.0); iveg = 1)
    elseif n == :breakwater
        x, z, hardbottom_z = nbs_breakwater(x, z)
    elseif n == :nourishment
        x, z = nbs_nourishment(x, z)
    else @warn "Unknown NbS: $n"
    end
end
!isempty(NBS) && println("NbS: $(NBS)")

# ── 5. Build thermal ─────────────────────────────────────────────────────────
thermal_cfg = nothing; thermal_time = nothing; T_air = nothing; T_water = nothing
if THERMAL
    thermal_cfg = ThermalConfig()
    tf = seasonal_temperature(; T_summer=T_SUMMER, T_winter=T_WINTER,
        duration_years=DURATION_DAYS/365.25)
    thermal_time = wf.timebc
    ntbc = length(wf.timebc); nt_tf = length(tf.T_air)
    T_air   = [tf.T_air[clamp(round(Int, (i-1)/(ntbc-1)*(nt_tf-1))+1, 1, nt_tf)] for i in 1:ntbc]
    T_water = [tf.T_water[clamp(round(Int, (i-1)/(ntbc-1)*(nt_tf-1))+1, 1, nt_tf)] for i in 1:ntbc]
    println("Thermal: ON (T_air ∈ [$T_WINTER, $T_SUMMER] °C)")
end

# ── 5b. Build diffusion ──────────────────────────────────────────────────────
diffusion_cfg = if DIFFUSION
    println("Diffusion: ON (D_base=$(D_BASE) m²/day, S_c=$(CRITICAL_SLOPE) rad)")
    DiffusionConfig(D_base=D_BASE, critical_slope=CRITICAL_SLOPE,
        slope_exponent=SLOPE_EXPONENT, thermal_control=THERMAL)
else
    nothing
end

# ── 6. Build config & run ────────────────────────────────────────────────────
iangle = maximum(abs.(wf.wangbc)) > 0 ? 1 : 0
opts = OptionFlags(iprofl=1, iangle=iangle, iveg=iveg, idiss=idiss,
    iover=OVERTOPPING ? 1 : 0, isedav=(hardbottom_z !== nothing ? 1 : 0))

nc_path = joinpath(OUTDIR, "simulation.nc")

cfg = build_config(
    dx=DX, bathymetry_x=x, bathymetry_z=z, friction=0.002,
    timebc=wf.timebc, tpbc=wf.tpbc, hrmsbc=wf.hrmsbc,
    swlbc=wf.swlbc, wangbc=wf.wangbc,
    options=opts, sediment=make_sediment(),
    multifraction=mf, vegetation=vegetation,
    hardbottom_z=hardbottom_z, rcrest=(OVERTOPPING ? CREST_ELEV : NaN),
    diffusion=diffusion_cfg,
    thermal=thermal_cfg, thermal_time=thermal_time,
    T_air=T_air, T_water=T_water,
)

println("\nRunning simulation...")
@time state = run_simulation!(cfg; outfile=nc_path, output_interval_s=output_interval_s)
jmax = state.jmax[1]

println("\n" * "=" ^ 65)
@printf("  RESULTS: %d nodes, jr=%d, QO=%.4f m²/s, max Hrms=%.3f m\n",
    jmax, state.jr, state.qo[1], maximum(state.hrms[1:jmax]))
println("  NetCDF: $nc_path")
println("=" ^ 65)

# ╔═══════════════════════════════════════════════════════════════════════════╗
# ║                         STATIC PLOTS                                     ║
# ╚═══════════════════════════════════════════════════════════════════════════╝

println("\nGenerating plots...")

save_figure(plot_profile(x, z; title="Initial Profile ($PROFILE)", swl=SWL),
    joinpath(OUTDIR, "01_initial_profile.png"))
save_figure(plot_wave_field(state),
    joinpath(OUTDIR, "02_wave_field.png"))
save_figure(plot_transport(state),
    joinpath(OUTDIR, "03_transport.png"))
save_figure(plot_profile_evolution(nc_path; title="Profile Evolution"),
    joinpath(OUTDIR, "04_profile_evolution.png"))
save_figure(plot_hovmoller(nc_path; var=:zb, title="Bed Elevation"),
    joinpath(OUTDIR, "05_pcolor_zb.png"))

if nf > 1
    save_figure(plot_mass_balance(nc_path), joinpath(OUTDIR, "06_mass_balance.png"))
    save_figure(plot_hovmoller(nc_path; var=:d50_surface, title="Surface d50"),
        joinpath(OUTDIR, "06b_pcolor_d50.png"))

    # ── Initial vs final composition side-by-side ──
    if SPATIAL_GRAINS
        println("Generating spatial composition comparison...")
        frac_colors = [(:steelblue, 0.7), (:coral, 0.7), (:seagreen, 0.7),
                        (:mediumpurple, 0.7), (:goldenrod, 0.7)]
        frac_labels = [string(round(d*1e3, digits=3), " mm") for d in mf.grain_sizes]

        fig_sc = CairoMakie.Figure(size=(1000, 700))

        # Top: initial spatial composition (from spatial_frac_matrix)
        ax_init = CairoMakie.Axis(fig_sc[1,1], ylabel="Fraction",
            title="Initial bed composition (spatially varying)")
        bottom_i = zeros(length(x))
        for k in 1:nf
            fk_init = [spatial_frac_matrix[j, k] for j in 1:length(x)]
            CairoMakie.band!(ax_init, x, bottom_i, bottom_i .+ fk_init,
                color=frac_colors[mod1(k, length(frac_colors))], label=frac_labels[k])
            bottom_i .+= fk_init
        end
        CairoMakie.ylims!(ax_init, 0, 1.05)
        CairoMakie.axislegend(ax_init, position=:rt)

        # Middle: final surface composition (from bed_mass)
        ax_final = CairoMakie.Axis(fig_sc[2,1], ylabel="Fraction",
            title="Final surface composition (after $(DURATION_DAYS) days)")
        bottom_f = zeros(jmax)
        for k in 1:nf
            top_k = [max(0.0, state.bed_mass[j, 1, k]) for j in 1:jmax]
            tot_k = [sum(max(0.0, state.bed_mass[j, 1, kk]) for kk in 1:nf) for j in 1:jmax]
            fk = clamp.(top_k ./ max.(tot_k, 1e-12), 0.0, 1.0)
            CairoMakie.band!(ax_final, state.xb[1:jmax], bottom_f, bottom_f .+ fk,
                color=frac_colors[mod1(k, length(frac_colors))], label=frac_labels[k])
            bottom_f .+= fk
        end
        CairoMakie.ylims!(ax_final, 0, 1.05)
        CairoMakie.axislegend(ax_final, position=:rt)

        # Bottom: profile with d50 color
        ax_d50 = CairoMakie.Axis(fig_sc[3,1], xlabel="Cross-shore x (m)",
            ylabel="Elevation (m)", title="Final profile colored by surface d50")
        CairoMakie.lines!(ax_d50, x[1:jmax], z[1:jmax], color=:black, linestyle=:dash,
            linewidth=0.8, label="Initial")
        # Color final profile by d50
        NCDatasets.NCDataset(nc_path, "r") do ds
            d50_final = Array(ds["d50_surface"])[:, end]  # last time step
            CairoMakie.lines!(ax_d50, state.xb[1:jmax], state.zb[1:jmax, 1],
                color=d50_final[1:jmax] .* 1e3, colormap=CairoMakie.Reverse(:RdYlBu),
                linewidth=3, label="Final (d50 color)")
        end
        CairoMakie.hlines!(ax_d50, [SWL], color=(:dodgerblue, 0.3), linestyle=:dot)
        CairoMakie.ylims!(ax_d50, minimum(z)-1, maximum(z)+1)

        save_figure(fig_sc, joinpath(OUTDIR, "11_spatial_composition.png"))
    end
end

if OVERTOPPING
    save_figure(plot_swash(state), joinpath(OUTDIR, "07_swash.png"))
end

if THERMAL
    save_figure(plot_thermal(nc_path; title="Thermal / Permafrost Evolution"),
        joinpath(OUTDIR, "12_thermal.png"))
end

# ── Final vs initial ─────────────────────────────────────────────────────────
fig8 = CairoMakie.Figure(size=(900, 400))
ax8 = CairoMakie.Axis(fig8[1,1], xlabel="Cross-shore distance (m)", ylabel="Elevation (m)",
    title="Final vs Initial Profile")
CairoMakie.band!(ax8, x[1:jmax], fill(-OFFSHORE_DEPTH-1, jmax), z[1:jmax], color=(:lightblue, 0.3))
CairoMakie.lines!(ax8, x[1:jmax], z[1:jmax], color=:black, linestyle=:dash, linewidth=1, label="Initial")
CairoMakie.lines!(ax8, state.xb[1:jmax], state.zb[1:jmax, 1], color=:steelblue, linewidth=2, label="Final")
CairoMakie.hlines!(ax8, [SWL], color=(:dodgerblue, 0.3), linestyle=:dot)
CairoMakie.axislegend(ax8, position=:lt)
CairoMakie.ylims!(ax8, minimum(z)-1, maximum(z)+1)
save_figure(fig8, joinpath(OUTDIR, "08_final_vs_initial.png"))

# ── Multifraction composition (per-fraction transport + stacked composition) ──
if nf > 1
    println("Generating multifraction composition plots...")

    # Per-fraction transport overlay
    fig_mf = CairoMakie.Figure(size=(1000, 700))
    ax_qb = CairoMakie.Axis(fig_mf[1,1], xlabel="x (m)", ylabel="QBX (m²/s)",
        title="Per-fraction bedload transport")
    ax_qs = CairoMakie.Axis(fig_mf[2,1], xlabel="x (m)", ylabel="QSX (m²/s)",
        title="Per-fraction suspended transport")
    ax_qt = CairoMakie.Axis(fig_mf[3,1], xlabel="x (m)", ylabel="Q total (m²/s)",
        title="Per-fraction total transport")
    frac_colors = [:steelblue, :coral, :seagreen, :mediumpurple, :goldenrod]
    for k in 1:nf
        c = frac_colors[mod1(k, length(frac_colors))]
        d_mm = round(mf.grain_sizes[k]*1e3, digits=3)
        CairoMakie.lines!(ax_qb, state.xb[1:jmax], state.qbx[1:jmax, k],
            color=c, linewidth=1.2, label="$d_mm mm")
        CairoMakie.lines!(ax_qs, state.xb[1:jmax], state.qsx[1:jmax, k],
            color=c, linewidth=1.2, label="$d_mm mm")
        CairoMakie.lines!(ax_qt, state.xb[1:jmax],
            (state.qbx[1:jmax, k] .+ state.qsx[1:jmax, k]),
            color=c, linewidth=1.2, label="$d_mm mm")
    end
    CairoMakie.axislegend(ax_qb, position=:rt)
    CairoMakie.axislegend(ax_qs, position=:rt)
    CairoMakie.axislegend(ax_qt, position=:rt)
    save_figure(fig_mf, joinpath(OUTDIR, "09_multifraction_transport.png"))

    # Stacked composition at final time
    fig_comp = CairoMakie.Figure(size=(900, 400))
    ax_comp = CairoMakie.Axis(fig_comp[1,1], xlabel="x (m)", ylabel="Surface fraction",
        title="Surface-layer bed composition (final state)")
    nlayers = mf.nlayers
    bottom = zeros(jmax)
    for k in 1:nf
        top_mass = [max(0.0, state.bed_mass[j, 1, k]) for j in 1:jmax]
        total_mass = [sum(max(0.0, state.bed_mass[j, 1, kk]) for kk in 1:nf) for j in 1:jmax]
        frac_k = clamp.(top_mass ./ max.(total_mass, 1e-12), 0.0, 1.0)
        c = frac_colors[mod1(k, length(frac_colors))]
        d_mm = round(mf.grain_sizes[k]*1e3, digits=3)
        CairoMakie.band!(ax_comp, state.xb[1:jmax], bottom, bottom .+ frac_k,
            color=(c, 0.7), label="$d_mm mm")
        bottom .+= frac_k
    end
    CairoMakie.ylims!(ax_comp, 0, 1.05)
    CairoMakie.axislegend(ax_comp, position=:rt)
    save_figure(fig_comp, joinpath(OUTDIR, "10_surface_composition.png"))
end

# ╔═══════════════════════════════════════════════════════════════════════════╗
# ║                    MULTI-PANEL MP4 ANIMATION                             ║
# ╚═══════════════════════════════════════════════════════════════════════════╝

if MAKE_MOVIE
    println("\nGenerating multi-panel animation...")

    NCDatasets.NCDataset(nc_path, "r") do ds
        x_nc  = Array(ds["x"])
        zb_nc = Array(ds["zb"])                # (nx, nt)
        hrms_nc = Array(ds["hrms"])            # (nx, nt)
        time_raw = Array(ds["time"])
        time_s = if eltype(time_raw) <: Dates.AbstractDateTime
            t0 = time_raw[1]
            Float64[Dates.value(t - t0) / 1000.0 for t in time_raw]
        else Float64.(time_raw)
        end
        # Adaptive time unit for display
        total_s = time_s[end] - time_s[1]
        time_divisor, time_unit_label, _ = CSHORE._time_unit(total_s)
        time_display = time_s ./ time_divisor
        time_unit_short = time_divisor == 3600.0 ? "h" : time_divisor == 86400.0 ? "d" : "yr"

        nx_nc = size(zb_nc, 1)
        nt_nc = size(zb_nc, 2)

        # Load d50 and bed_mass if multifraction
        has_d50 = haskey(ds, "d50_surface")
        has_bm  = haskey(ds, "bed_mass")
        d50_nc = has_d50 ? Array(ds["d50_surface"]) : nothing  # (nx, nt)
        bm_nc  = has_bm  ? Array(ds["bed_mass"])  : nothing    # (nx, nlay, nf, nt)

        # Determine panel layout
        n_panels = 2  # always: profile + wave
        if nf > 1; n_panels += 2; end   # d50 + composition
        if OVERTOPPING; n_panels += 1; end

        # Set up figure
        fig = CairoMakie.Figure(size=(1200, 250 * n_panels))
        row = 1

        x_lo, x_hi = x_nc[1], x_nc[end]
        grain_sizes_mm = if haskey(ds, "fraction")
            Array(ds["fraction"]) .* 1e3
        else
            [0.0, 1.0]
        end
        d50_ymax = maximum(grain_sizes_mm) * 1.15

        # Panel 1: Profile evolution
        ax_prof = CairoMakie.Axis(fig[row, 1], xlabel="x (m)", ylabel="Elevation (m)",
            title="")
        CairoMakie.lines!(ax_prof, x_nc, zb_nc[:, 1], color=(:black, 0.3), linestyle=:dash,
            linewidth=0.8, label="Initial")
        line_zb = CairoMakie.lines!(ax_prof, x_nc, zb_nc[:, 1], color=:steelblue, linewidth=2)
        CairoMakie.hlines!(ax_prof, [SWL], color=(:dodgerblue, 0.3), linestyle=:dot)
        CairoMakie.xlims!(ax_prof, x_lo, x_hi)
        CairoMakie.ylims!(ax_prof, minimum(z)-1, maximum(z)+1)
        row += 1

        # Panel 2: Wave height
        ax_hrms = CairoMakie.Axis(fig[row, 1], xlabel="x (m)", ylabel="Hrms (m)")
        line_hrms = CairoMakie.lines!(ax_hrms, x_nc, hrms_nc[:, 1], color=:teal, linewidth=1.5)
        CairoMakie.xlims!(ax_hrms, x_lo, x_hi)
        CairoMakie.ylims!(ax_hrms, 0, maximum(hrms_nc)*1.1 + 0.01)
        row += 1

        # Panel 3: Surface d50 (multifraction only)
        line_d50 = nothing
        if nf > 1 && has_d50
            ax_d50 = CairoMakie.Axis(fig[row, 1], xlabel="x (m)", ylabel="d50 (mm)")
            # Add reference lines for each grain size class
            for gs_mm in grain_sizes_mm
                CairoMakie.hlines!(ax_d50, [gs_mm], color=(:gray, 0.3), linestyle=:dash, linewidth=0.5)
            end
            line_d50 = CairoMakie.lines!(ax_d50, x_nc, d50_nc[:, 1] .* 1e3,
                color=:darkorange, linewidth=1.5)
            CairoMakie.xlims!(ax_d50, x_lo, x_hi)
            CairoMakie.ylims!(ax_d50, 0, d50_ymax)
            row += 1
        end

        # Panel 4: Stacked composition (multifraction only)
        comp_bands = nothing
        if nf > 1 && has_bm
            ax_frac = CairoMakie.Axis(fig[row, 1], xlabel="x (m)", ylabel="Surface fraction")
            CairoMakie.xlims!(ax_frac, x_lo, x_hi)
            CairoMakie.ylims!(ax_frac, 0, 1.05)
            # Initial composition bands — will be updated per frame
            comp_bands = []
            frac_colors_rgba = [(:steelblue, 0.7), (:coral, 0.7), (:seagreen, 0.7),
                                (:mediumpurple, 0.7), (:goldenrod, 0.7)]
            row += 1
        end

        # Title observable
        title_text = CairoMakie.Observable("")
        CairoMakie.Label(fig[0, 1], title_text, fontsize=14, font=:bold)

        # Animation
        mp4_path = joinpath(OUTDIR, "simulation_movie.mp4")
        frame_skip = max(1, nt_nc ÷ 300)  # cap at ~300 frames

        CairoMakie.record(fig, mp4_path, 1:frame_skip:nt_nc; framerate=MOVIE_FPS) do ti
            # Update title
            title_text[] = @sprintf("CSHORE.jl — t = %.1f %s / %.1f %s",
                time_display[ti], time_unit_short, time_display[end], time_unit_short)

            # Update profile
            line_zb[2] = zb_nc[:, ti]

            # Update waves
            line_hrms[2] = hrms_nc[:, ti]

            # Update d50
            if line_d50 !== nothing && has_d50
                line_d50[2] = d50_nc[:, ti] .* 1e3
            end

            # Update composition — rebuild bands each frame
            if comp_bands !== nothing && has_bm
                # Clear old bands
                for b in comp_bands
                    delete!(ax_frac, b)
                end
                empty!(comp_bands)

                bottom_arr = zeros(nx_nc)
                for k in 1:nf
                    surf_k = [max(0.0, bm_nc[j, 1, k, ti]) for j in 1:nx_nc]
                    total_s = [sum(max(0.0, bm_nc[j, 1, kk, ti]) for kk in 1:nf) for j in 1:nx_nc]
                    frac_k = surf_k ./ max.(total_s, 1e-12)
                    frac_k .= clamp.(frac_k, 0.0, 1.0)
                    c = frac_colors_rgba[mod1(k, length(frac_colors_rgba))]
                    b = CairoMakie.band!(ax_frac, x_nc, bottom_arr, bottom_arr .+ frac_k, color=c)
                    push!(comp_bands, b)
                    bottom_arr .+= frac_k
                end
            end
        end
        println("  Movie saved: $mp4_path ($(nt_nc ÷ frame_skip) frames)")
    end
end

println("\nAll outputs in: $OUTDIR")
println("Done!")
