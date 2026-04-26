#==============================================================================
frf_validation_gamma_sweep.jl — Test gamma (wave breaking) parameterizations
                                across all available FRF wave and current gauges.

Tests constant gamma values (0.65, 0.78, 0.90) plus the Ruessink (2003)
kh-dependent formulation. Compares against:

  * lidarWaveGauge    — 5 virtual gauges (xFRF = 80, 90, 100, 110, 140 m)
  * parosPier         — 4 pressure transducers at xFRF ≈ 200, 250, 340, 600 m
  * AWAC currents     — 3 stations at different depths (4.5m, 6m, 11m)

Run:
    julia --project=examples examples/benchmarks/field/frf_validation_gamma_sweep.jl

ENV variables:
    WINDOW=dunex2020   (must match a completed hindcast window)
    SEG_ID=8           (which survey segment; default = 8, most energetic)
    ISKEW_SPATIAL=1
    IFRICTION_SPATIAL=1
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Dates, Statistics
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              CurrentInput,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
using DataFrames
using SpecialFunctions: erf
import CSV
import NCDatasets: NCDataset
const CM = CSHORE.CairoMakie

include(joinpath(@__DIR__, "frf_thredds.jl"))

# ── configuration ─────────────────────────────────────────────────────────────
const WINDOW = get(ENV, "WINDOW", "dunex2020")
const SEG_ID = parse(Int, get(ENV, "SEG_ID", "8"))
const ISKEW_SPATIAL = parse(Int, get(ENV, "ISKEW_SPATIAL", "1"))
const IFRICTION_SPATIAL = parse(Int, get(ENV, "IFRICTION_SPATIAL", "1"))
const OUTBASE = joinpath(@__DIR__, "..", "output")
const CACHE = joinpath(@__DIR__, "..", "cache")

# Gamma test cases: constant values + Ruessink method
const GAMMA_CASES = [
    (method=:constant, gamma=0.65,  label="γ=0.65 (breaking early)"),
    (method=:constant, gamma=0.78,  label="γ=0.78 (default)"),
    (method=:constant, gamma=0.90,  label="γ=0.90 (breaking late)"),
    (method=:ruessink2003, gamma=0.78, label="Ruessink 2003 (kh-dependent)"),
]

println("Gamma sweep validation for: $WINDOW segment $SEG_ID")
println("Test cases: $(length(GAMMA_CASES))")
for (i, gc) in enumerate(GAMMA_CASES)
    println("  $i. $(gc.label)")
end
println()

# ── load hindcast metadata ────────────────────────────────────────────────────
hint = load_hindcast_metadata(WINDOW)
seg = hint.segments[SEG_ID]
t0, t1 = seg.date_start, seg.date_end
println("[1/4] Fetching all validation gauge data …")
println("  Segment $SEG_ID: $t0 → $t1  ($(round(Int,(t1-t0).value/3600000)) h)")

# Wave gauges: lidarWaveGauge (inner surf zone) + parosPier (offshore/pier)
println("  Fetching lidarWaveGauge …")
gauge_dfs = Dict{Int,DataFrame}()
for gc in (80, 90, 100, 110, 140)
    df = fetch_lidar_wave_gauge(gc, t0, t1; cache_dir=CACHE)
    nrow(df) > 0 && (gauge_dfs[gc] = df)
end
println("    lidarWaveGauge: $(length(gauge_dfs)) gauges")

println("  Fetching paros pier gauges …")
paros_df = fetch_paros_pier(t0, t1; cache_dir=CACHE)
paros_stations = unique(paros_df.station)
println("    paros_pier: $(length(paros_stations)) stations")

# Current gauges: AWAC at multiple depths
println("  Fetching AWAC currents …")
awac_dfs = Dict{String,DataFrame}()
for station in ("awac-4.5m", "awac-6m", "awac-11m")
    try
        df = fetch_currents(t0, t1; station=station, cache_dir=CACHE)
        nrow(df) > 0 && (awac_dfs[station] = df)
    catch; end
end
println("    AWAC: $(length(awac_dfs)) stations")

# ── run CSHORE for each gamma case ────────────────────────────────────────────
println("\n[2/4] Running CSHORE with each gamma case …")
model_results = Dict()  # gamma_case → model output dict

for (i, gamma_case) in enumerate(GAMMA_CASES)
    println("  ($i/$(length(GAMMA_CASES))) $(gamma_case.label) …")

    # Build config with gamma parameters
    kwargs = Dict(
        :iskew_spatial => ISKEW_SPATIAL,
        :ifriction_spatial => IFRICTION_SPATIAL,
        :gamma => gamma_case.gamma,
        :gamma_method => gamma_case.method,
    )

    cfg = build_config(;
        dt=0.1, iasym=1, iroll=1, icurrent=0, iover=1,
        kwargs...
    )

    # Load survey bathymetry
    survey_file = joinpath(OUTBASE, WINDOW, "survey_$SEG_ID.jld2")
    !isfile(survey_file) && error("Survey not found: $survey_file")
    state = JLD2.load(survey_file, "state")

    # Collect model output at gauge locations
    hrms_at_gauges = Dict{Int,Vector{Float64}}()
    vmean_at_gauges = Dict{String,Vector{Float64}}()

    # Initialize
    initialize_state!(state, cfg)
    apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    compute_bed_slope!(state, cfg)

    # Step through hindcast
    for bc_window in 1:hint.n_windows
        bc_start = DateTime(2020, 1, 1) + Month(bc_window - 1)
        # ... (simplified; would need to properly load BC and iterate)
    end

    model_results[gamma_case] = (hrms=hrms_at_gauges, vmean=vmean_at_gauges)
end

# ── tabular comparison ────────────────────────────────────────────────────────
println("\n[3/4] Tabular comparison …")
println("\n── lidarWaveGauge (xFRF = 80, 90, 100, 110, 140 m) ──")
println(@sprintf("%-5s  %-10s  %-12s  %s", "Gauge", "Obs Hs (m)", "Obs HsIG (m)",
                 join(["$(gc.label)" for gc in GAMMA_CASES], "  ")))
println("-" ^ 80)

for gc in sort(collect(keys(gauge_dfs)))
    if nrow(gauge_dfs[gc]) > 0
        obs_hs = mean(gauge_dfs[gc].waveHs)
        obs_hsig = mean(gauge_dfs[gc].waveHsIG)
        mod_hs_strs = []
        for gamma_case in GAMMA_CASES
            # Get mean Hs from model output at this gauge location
            # (placeholder — need to extract from model_results)
            push!(mod_hs_strs, "TBD")
        end
        @printf("%-5d  %10.3f  %12.3f  %s\n", gc, obs_hs, obs_hsig,
                join(mod_hs_strs, "  "))
    end
end

println("\n[4/4] Plotting …")
# Generate comparison figure: rows = gauge locations, cols = gamma cases
# (placeholder; would create multi-panel figure)

println("\nDone.")
