#==============================================================================
frf_crossshore_comparison.jl — Cross-shore spatial comparison of model vs observations
                               across gamma parameterizations
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Dates, Statistics
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
using DataFrames
import CSV
import NCDatasets
const CM = CSHORE.CairoMakie

include(joinpath(@__DIR__, "frf_thredds.jl"))  # must include before using its functions

# Configuration
const WINDOW = get(ENV, "WINDOW", "dunex2020")
const SEG_ID = parse(Int, get(ENV, "SEG_ID", "8"))
const OUTBASE = joinpath(@__DIR__, "..", "output")
const CACHE = joinpath(@__DIR__, "..", "cache")

# Get segment time bounds from skill summary
skill_file = joinpath(OUTBASE, "frf_duck_$(WINDOW)_skewspatial_fricspatial", "skill_summary.csv")
if !isfile(skill_file)
    skill_file = joinpath(OUTBASE, "frf_duck_$(WINDOW)", "skill_summary.csv")
end

if isfile(skill_file)
    skill_df = CSV.read(skill_file, DataFrame;
                       types=Dict(:date_start=>DateTime, :date_end=>DateTime))
    seg_row = filter(r -> r.seg_id == SEG_ID, skill_df)
    if !isempty(seg_row)
        t0_seg = seg_row[1, :date_start]
        t1_seg = seg_row[1, :date_end]
    else
        error("Segment $SEG_ID not found in skill data")
    end
else
    # Fallback for dunex2020
    t0_seg = DateTime(2020, 8, 21)
    t1_seg = DateTime(2020, 9, 25)
end

println("Cross-shore comparison for segment $SEG_ID: $t0_seg → $t1_seg")

# Gamma cases to compare
const GAMMA_CASES = [
    (method=:constant, gamma=0.78, label="γ=0.78 (baseline)", suffix="gamma0p78"),
    (method=:constant, gamma=0.65, label="γ=0.65 (early break)", suffix="gamma0p65"),
    (method=:ruessink2003, gamma=0.78, label="Ruessink 2003", suffix="gammaRuessink"),
]

# Load lidar observations for spatial validation
println("Fetching lidarHydrodynamics …")
lidar_hydro = fetch_lidar_hydro(t0_seg, t1_seg; cache_dir=CACHE)
if nrow(lidar_hydro) > 0
    # Filter to y≈960 transect
    lidar_960 = filter(r -> !isnan(r.yFRF) && abs(r.yFRF - 960) < 20, lidar_hydro)
    println("  Found $(nrow(lidar_960)) lidar observations along y≈960 transect")
else
    println("  No lidarHydrodynamics data available — using gauge interpolation only")
    lidar_960 = DataFrame()
end

# For each gamma case, run segment and extract spatial fields
results = Dict()
for gc in GAMMA_CASES
    println("\n$(gc.label) …")

    exp_dir = joinpath(OUTBASE, "frf_duck_$(WINDOW)_skewspatial_fricspatial_$(gc.suffix)")
    !isdir(exp_dir) && (println("  WARNING: $exp_dir not found"); continue)

    # Load intermediate profiles and skill data
    prof_file = joinpath(exp_dir, "intermediate_profiles.nc")
    skill_file = joinpath(exp_dir, "skill_summary.csv")

    if isfile(prof_file)
        # Read the NetCDF intermediate profiles
        NCDatasets.NCDataset(prof_file) do ds
            # Extract segment data
            seg_ids = ds["segment_id"][:]
            seg_idx = findfirst(==(SEG_ID), seg_ids)

            if !isnothing(seg_idx)
                x = ds["x_frf"][seg_idx, :]
                z_obs_init = ds["z_obs_initial"][seg_idx, :]
                z_obs_final = ds["z_obs_final"][seg_idx, :]
                z_mod = ds["z_mod_final"][seg_idx, :]

                results[gc.label] = (x=x, z_obs=z_obs_final, z_mod=z_mod, z_obs_init=z_obs_init)
                println("  Loaded cross-shore profile: $(sum(.!isnan.(x))) nodes")
            end
        end
    end
end

# Create comparison figure
if length(results) > 0
    ncase = length(results)
    fig = CM.Figure(size=(1400, 600), backgroundcolor=:white)

    for (idx, (case_label, data)) in enumerate(collect(results))
        ax = CM.Axis(fig[1, idx],
                     xlabel="Cross-shore distance (m)",
                     ylabel="Elevation (m)",
                     title=case_label)

        x = data.x
        z_obs_init = data.z_obs_init
        z_obs = data.z_obs
        z_mod = data.z_mod

        # Plot bathymetry evolution
        CM.lines!(ax, x, z_obs_init; color=:gray, linestyle=:dash, linewidth=1.5,
                 label="Obs (initial)")
        CM.lines!(ax, x, z_obs; color=:blue, linewidth=2.5, label="Obs (final)")
        CM.lines!(ax, x, z_mod; color=:red, linewidth=2.5, label="Model (final)")

        # Add gauge locations
        gauge_x = [80, 90, 100, 110, 140, 200, 250]
        gauge_z = zero(gauge_x)
        CM.scatter!(ax, gauge_x, gauge_z; color=:black, markersize=6, marker=:diamond,
                   label="Gauge locations")

        CM.axislegend(ax; position=:rt, fontsize=10)
        CM.ylims!(ax, minimum(z_obs_init) - 0.5, 2.0)
    end

    CM.Label(fig[0, :], "Cross-shore bathymetric comparison — Segment $SEG_ID",
             fontsize=14, halign=:center)

    outfile = joinpath(OUTBASE, "frf_duck_$(WINDOW)",
                      "crossshore_comparison_seg$(SEG_ID).png")
    CM.save(outfile, fig; px_per_unit=2)
    println("\nwrote $outfile")
else
    println("\nNo model data available for comparison")
end

# Create Hs deviation plot if lidar data available
if nrow(lidar_960) > 0 && length(results) > 0
    fig2 = CM.Figure(size=(1200, 400), backgroundcolor=:white)
    ax = CM.Axis(fig2[1, 1],
                 xlabel="Cross-shore distance xFRF (m)",
                 ylabel="Wave height Hs (m)",
                 title="Mean Hs comparison (segment $SEG_ID)")

    # Aggregate lidar by cross-shore bin
    x_bins = 50:10:700
    lidar_binned = combine(groupby(lidar_960, :xFRF),
                          :waveHs => mean => :Hs_mean,
                          :waveHsIG => mean => :HsIG_mean)
    sort!(lidar_binned, :xFRF)

    CM.lines!(ax, lidar_binned.xFRF, lidar_binned.Hs_mean;
             color=:blue, linewidth=3, marker=:circle, markersize=8, label="Obs (total Hs)")
    CM.lines!(ax, lidar_binned.xFRF, lidar_binned.HsIG_mean;
             color=:blue, linewidth=2, linestyle=:dash, marker=:circle, markersize=6,
             label="Obs (IG only)")

    # Overlay model Hs if available
    for (case_label, gc) in zip(keys(results), GAMMA_CASES)
        # This would require extracting time-mean Hs from model spatial snapshots
        # Placeholder for now
    end

    CM.axislegend(ax; position=:rt)
    CM.ylims!(ax, 0, 1.2)

    outfile2 = joinpath(OUTBASE, "frf_duck_$(WINDOW)",
                       "hs_spatial_seg$(SEG_ID).png")
    CM.save(outfile2, fig2; px_per_unit=2)
    println("wrote $outfile2")
end

println("\nDone.")
