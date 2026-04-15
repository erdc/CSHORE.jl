#!/usr/bin/env julia
"""
nbs_comparison.jl — Run 14+ NbS (Nature-Based Solution) and hybrid
intervention scenarios through CSHORE.jl and write summary results
for the Python plotting script.

Demonstrates: vegetation (IVEG=1,3), variable friction, hardbottom,
multifraction, thermal permafrost — all composed together.
"""

using CSHORE
using CSHORE: build_config, run_simulation!, make_sediment, OptionFlags,
              MultifractionConfig, VegetationInput, ThermalConfig,
              ThermalBoundaryTimeSeries, surface_d50

using Printf

# ============================================================================
# Domain constants (Arctic permafrost bluff)
# ============================================================================
const DX            = 1.0       # grid spacing (m)
const OFFSHORE_DEPTH = 8.0      # depth at seaward boundary (m)
const OFFSHORE_DIST  = 600.0    # distance to seaward boundary (m)
const BEACH_WIDTH    = 30.0     # beach face width (m)
const BEACH_SLOPE    = 0.04
const BLUFF_HEIGHT   = 4.0      # bluff height above MSL (m)
const BLUFF_SLOPE    = 0.25     # ~14° (typical Arctic ice-rich bluff)
const UPLAND_WIDTH   = 50.0     # flat upland behind bluff (m)

# Sediment
const D50_FINE       = 0.3e-3   # fine sand baseline (m)
const D50_COBBLE     = 5.0e-3   # cobble nourishment (m)
const FRIC_BASELINE  = 0.002    # friction factor
const FRIC_COBBLE    = 0.006    # cobble friction

# Vegetation: beach grass (IVEG=1)
const VEG_CD      = 1.0
const VEG_N       = 100.0      # stems/m²
const VEG_DIA     = 0.01       # 1 cm
const VEG_HT      = 0.25       # 25 cm

# Vegetation: dense dune grass
const DUNE_VEG_CD  = 1.2
const DUNE_VEG_N   = 200.0
const DUNE_VEG_DIA = 0.004
const DUNE_VEG_HT  = 0.50

# Vegetation: LWD / log jam
const LOG_CD   = 1.0
const LOG_N    = 3.0
const LOG_DIA  = 0.25
const LOG_HT   = 0.50
const LOG_WIDTH = 15.0

# Vegetation: eelgrass (IVEG=3, in-water)
const EELGRASS_CD  = 0.40
const EELGRASS_N   = 500.0
const EELGRASS_DIA = 0.003
const EELGRASS_HT  = 0.50

# Vegetation: kelp (IVEG=3, in-water)
const KELP_CD  = 0.30
const KELP_N   = 10.0
const KELP_DIA = 0.05
const KELP_HT  = 2.0

# Wave forcing: 3-day storm
const N_DAYS     = 3
const HRMS_STORM = 1.5        # Hrms (m)
const TP_STORM   = 9.0        # peak period (s)
const SWL_SURGE  = 1.5        # storm surge (m) — raises water level into bluff zone

# Thermal
const T_AIR_SUMMER  = 10.0    # °C
const T_WATER       = 6.0     # °C

# ============================================================================
# Profile builder
# ============================================================================
function make_profile(;
    nourishment_width=0.0, nourishment_elev=0.0,
    dune_width=0.0, dune_height=0.0,
    breakwater_depth=0.0, breakwater_width=0.0, breakwater_crest=0.0,
)
    # Build x, z arrays for the baseline Arctic bluff profile
    x_pts = Float64[]
    z_pts = Float64[]

    # Offshore shelf → shore (slope to -OFFSHORE_DEPTH)
    x_shore = OFFSHORE_DIST
    push!(x_pts, 0.0);       push!(z_pts, -OFFSHORE_DEPTH)
    push!(x_pts, x_shore);   push!(z_pts, 0.0)

    # Beach face
    x_beach_end = x_shore + BEACH_WIDTH
    push!(x_pts, x_beach_end); push!(z_pts, BEACH_WIDTH * BEACH_SLOPE)

    # Bluff toe → crest
    bluff_toe_x = x_beach_end
    bluff_toe_z = BEACH_WIDTH * BEACH_SLOPE
    bluff_crest_z = bluff_toe_z + BLUFF_HEIGHT
    bluff_crest_x = bluff_toe_x + BLUFF_HEIGHT / BLUFF_SLOPE
    push!(x_pts, bluff_crest_x); push!(z_pts, bluff_crest_z)

    # Upland
    x_end = bluff_crest_x + UPLAND_WIDTH
    push!(x_pts, x_end); push!(z_pts, bluff_crest_z)

    # Interpolate to uniform grid
    x = collect(0.0:DX:x_end)
    z = [_linterp(x_pts, z_pts, xi) for xi in x]

    # Apply modifications
    if nourishment_width > 0
        for i in eachindex(x)
            if x[i] ≥ (x_shore - nourishment_width) && x[i] ≤ x_shore
                frac = (x[i] - (x_shore - nourishment_width)) / nourishment_width
                z_fill = nourishment_elev * frac
                z[i] = max(z[i], z_fill)
            end
        end
    end

    if dune_width > 0
        dune_start = bluff_toe_x - dune_width
        for i in eachindex(x)
            if x[i] ≥ dune_start && x[i] ≤ bluff_toe_x
                frac_up = (x[i] - dune_start) / (dune_width / 2)
                frac_dn = (bluff_toe_x - x[i]) / (dune_width / 2)
                frac = min(frac_up, frac_dn, 1.0)
                z_dune = bluff_toe_z + dune_height * max(frac, 0.0)
                z[i] = max(z[i], z_dune)
            end
        end
    end

    # Breakwater / reef mound
    if breakwater_width > 0 && breakwater_depth > 0
        bw_center_x = breakwater_depth / (OFFSHORE_DEPTH / OFFSHORE_DIST)
        bw_start = bw_center_x - breakwater_width / 2
        bw_end   = bw_center_x + breakwater_width / 2
        for i in eachindex(x)
            if x[i] ≥ bw_start && x[i] ≤ bw_end
                z[i] = max(z[i], breakwater_crest)
            end
        end
    end

    return x, z, bluff_toe_x, bluff_crest_x
end

function _linterp(xp, zp, xi)
    if xi ≤ xp[1]; return zp[1]; end
    if xi ≥ xp[end]; return zp[end]; end
    for k in 1:(length(xp)-1)
        if xp[k] ≤ xi ≤ xp[k+1]
            t = (xi - xp[k]) / (xp[k+1] - xp[k])
            return zp[k] + t * (zp[k+1] - zp[k])
        end
    end
    return zp[end]
end

# ============================================================================
# Vegetation helper — create VegetationInput from extent + params
# ============================================================================
function make_vegetation(x::Vector{Float64}; x_start, x_end,
                          cd=1.0, cdm=1.0, n=100.0, dia=0.01, ht=0.25)
    np = length(x)
    vegn = zeros(np, 1); vegb = zeros(np, 1)
    vegd = zeros(np, 1); vegh = zeros(np, 1)
    for i in 1:np
        if x[i] ≥ x_start && x[i] ≤ x_end
            vegn[i, 1] = n
            vegb[i, 1] = dia
            vegd[i, 1] = ht
            vegh[i, 1] = ht
        end
    end
    return VegetationInput(vegcd=cd, vegcdm=cdm,
                            vegn=vegn, vegb=vegb, vegd=vegd, vegh=vegh)
end

# ============================================================================
# Run a single scenario
# ============================================================================
function run_scenario(name::String;
                       profile_kw=Dict(),
                       friction=FRIC_BASELINE,
                       sediment_kw=Dict(),
                       iveg=0, idiss=0, vegetation=nothing,
                       hardbottom_z=nothing,
                       thermal=nothing,
                       hrms=HRMS_STORM, tp=TP_STORM)
    x, z, btoe, bcrest = make_profile(; profile_kw...)
    np = length(x)
    ntimes = N_DAYS * 24 + 1
    t = collect(range(0.0, N_DAYS * 86400.0; length=ntimes))

    sed = make_sediment(; d50=D50_FINE, sediment_kw...)

    opts = OptionFlags(iprofl=1, iveg=iveg, idiss=idiss,
                        isedav=(hardbottom_z !== nothing ? 1 : 0))

    # Thermal setup
    thermal_cfg = nothing
    thermal_time_v = nothing
    T_air_v = nothing
    T_water_v = nothing
    if thermal !== nothing
        thermal_cfg = thermal
        thermal_time_v = t
        T_air_v   = fill(T_AIR_SUMMER, ntimes)
        T_water_v = fill(T_WATER, ntimes)
    end

    cfg = build_config(
        dx=DX, bathymetry_x=x, bathymetry_z=z, friction=friction,
        timebc=t, tpbc=fill(tp, ntimes), hrmsbc=fill(hrms, ntimes),
        swlbc=fill(SWL_SURGE, ntimes),
        options=opts, sediment=sed,
        vegetation=vegetation, hardbottom_z=hardbottom_z,
        thermal=thermal_cfg,
        thermal_time=thermal_time_v,
        T_air=T_air_v, T_water=T_water_v,
    )
    state = run_simulation!(cfg)
    jmax = state.jmax[1]

    # ── Bluff erosion volume: only count material lost from the bluff face
    # and upland (x ≥ btoe, initial z ≥ bluff_toe_elev).  This isolates
    # the protective benefit and ignores nourishment-fill redistribution.
    bluff_toe_z = BEACH_WIDTH * BEACH_SLOPE   # elevation at bluff toe
    bluff_erosion = 0.0
    for j in 1:jmax
        if x[j] ≥ btoe - 5.0   # include a few m seaward for toe under-cutting
            dz = z[j] - state.zb[j, 1]
            if dz > 0   # only erosion, not accretion
                bluff_erosion += dz * DX
            end
        end
    end

    # ── Bluff toe retreat distance: how far landward has the bluff toe moved?
    # Find the most seaward x where initial z ≥ bluff_toe_z and final z < bluff_toe_z
    retreat = 0.0
    for j in 1:jmax
        if x[j] ≥ btoe && z[j] ≥ bluff_toe_z && state.zb[j, 1] < bluff_toe_z
            retreat = max(retreat, x[j] - btoe)
        end
    end

    return (; name, x, z0=z, zb_final=state.zb[1:jmax, 1],
              hrms_final=state.hrms[1:jmax], jmax,
              bluff_erosion, retreat,
              btoe, bcrest)
end

# ============================================================================
# Define and run all scenarios
# ============================================================================
function run_all()
    results = []
    x_base, z_base, btoe, bcrest = make_profile()
    x_shore = OFFSHORE_DIST

    println("Running NbS comparison scenarios...")
    println("=" ^ 60)

    # 1. BASELINE
    r = run_scenario("Baseline")
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 2. BEACH NOURISHMENT
    r = run_scenario("Beach nourishment";
        profile_kw=Dict(:nourishment_width=>100.0, :nourishment_elev=>1.0))
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 3. COBBLE NOURISHMENT
    r = run_scenario("Cobble nourishment";
        profile_kw=Dict(:nourishment_width=>80.0, :nourishment_elev=>0.8),
        friction=FRIC_COBBLE,
        sediment_kw=Dict(:d50=>D50_COBBLE, :tanphi=>0.84))
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 4. SHOREFACE NOURISHMENT
    r = run_scenario("Shoreface nourishment";
        profile_kw=Dict(:nourishment_width=>50.0, :nourishment_elev=>0.3))
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 5. EMERGENT BREAKWATER
    r = run_scenario("Breakwater";
        profile_kw=Dict(:breakwater_depth=>3.0, :breakwater_width=>30.0, :breakwater_crest=>0.5),
        hardbottom_z=[_linterp(
            [0.0, x_shore + BEACH_WIDTH + BLUFF_HEIGHT / BLUFF_SLOPE + UPLAND_WIDTH],
            [-1e30, -1e30],
            xi) for xi in x_base])
    # Re-do with proper hardbottom at breakwater location
    x_bw, z_bw, _, _ = make_profile(breakwater_depth=3.0, breakwater_width=30.0, breakwater_crest=0.5)
    zh_bw = fill(-1e30, length(x_bw))
    bw_center = 3.0 / (OFFSHORE_DEPTH / OFFSHORE_DIST)
    for i in eachindex(x_bw)
        if x_bw[i] ≥ (bw_center - 15.0) && x_bw[i] ≤ (bw_center + 15.0)
            zh_bw[i] = z_bw[i]  # breakwater is non-erodible
        end
    end
    r = run_scenario("Breakwater";
        profile_kw=Dict(:breakwater_depth=>3.0, :breakwater_width=>30.0, :breakwater_crest=>0.5),
        hardbottom_z=zh_bw)
    results[end] = r  # overwrite the failed attempt
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 6. SUBMERGED REEF
    r = run_scenario("Submerged reef";
        profile_kw=Dict(:breakwater_depth=>3.0, :breakwater_width=>30.0, :breakwater_crest=>-1.0))
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 7. TOE REVETMENT (hardbottom at bluff toe region)
    x_rev, z_rev, btoe_r, _ = make_profile()
    zh_rev = fill(-1e30, length(x_rev))
    for i in eachindex(x_rev)
        if x_rev[i] ≥ (btoe_r - 50.0) && x_rev[i] ≤ btoe_r
            zh_rev[i] = z_rev[i]
        end
    end
    r = run_scenario("Toe revetment"; hardbottom_z=zh_rev)
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 8. BEACH VEGETATION (IVEG=1)
    veg_beach = make_vegetation(x_base; x_start=x_shore - 50.0, x_end=btoe,
                                 cd=VEG_CD, n=VEG_N, dia=VEG_DIA, ht=VEG_HT)
    r = run_scenario("Beach vegetation"; iveg=1, vegetation=veg_beach)
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 9. DUNE + VEGETATION
    veg_dune = make_vegetation(x_base; x_start=btoe - 20.0, x_end=btoe,
                                cd=DUNE_VEG_CD, n=DUNE_VEG_N, dia=DUNE_VEG_DIA, ht=DUNE_VEG_HT)
    r = run_scenario("Dune + vegetation"; iveg=1, vegetation=veg_dune,
        profile_kw=Dict(:dune_width=>20.0, :dune_height=>2.0))
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 10. LOG JAM / LWD
    veg_lwd = make_vegetation(x_base; x_start=btoe - LOG_WIDTH, x_end=btoe,
                               cd=LOG_CD, n=LOG_N, dia=LOG_DIA, ht=LOG_HT)
    r = run_scenario("Log jam (LWD)"; iveg=1, vegetation=veg_lwd)
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 11. NOURISHMENT + LWD (hybrid)
    veg_lwd2 = make_vegetation(x_base; x_start=btoe - LOG_WIDTH, x_end=btoe,
                                cd=LOG_CD, n=LOG_N, dia=LOG_DIA, ht=LOG_HT)
    r = run_scenario("Nourishment + LWD"; iveg=1, vegetation=veg_lwd2,
        profile_kw=Dict(:nourishment_width=>100.0, :nourishment_elev=>1.0))
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 12. EELGRASS MEADOW (IVEG=3, shallow subtidal)
    # Eelgrass at 0.2-2.0 m depth → find x range
    x_eel_lo = OFFSHORE_DIST - 2.0 / (OFFSHORE_DEPTH / OFFSHORE_DIST)
    x_eel_hi = OFFSHORE_DIST - 0.2 / (OFFSHORE_DEPTH / OFFSHORE_DIST)
    veg_eel = make_vegetation(x_base; x_start=x_eel_lo, x_end=x_eel_hi,
                               cd=EELGRASS_CD, cdm=EELGRASS_CD, n=EELGRASS_N,
                               dia=EELGRASS_DIA, ht=EELGRASS_HT)
    r = run_scenario("Eelgrass meadow"; iveg=3, idiss=1, vegetation=veg_eel)
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 13. KELP CANOPY (IVEG=3, deeper subtidal)
    x_kelp_lo = OFFSHORE_DIST - 6.0 / (OFFSHORE_DEPTH / OFFSHORE_DIST)
    x_kelp_hi = OFFSHORE_DIST - 2.0 / (OFFSHORE_DEPTH / OFFSHORE_DIST)
    veg_kelp = make_vegetation(x_base; x_start=x_kelp_lo, x_end=x_kelp_hi,
                                cd=KELP_CD, cdm=KELP_CD, n=KELP_N,
                                dia=KELP_DIA, ht=KELP_HT)
    r = run_scenario("Kelp canopy"; iveg=3, idiss=1, vegetation=veg_kelp)
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 14. THERMAL PERMAFROST BASELINE (with thermal coupling)
    therm = ThermalConfig(nz=30, dz=0.1, T_init=-5.0, T_lower=-5.0,
                           moisture=0.35, k_frozen=1.5, k_thawed=0.8)
    r = run_scenario("Thermal baseline"; thermal=therm)
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    # 15. NOURISHMENT + EELGRASS + THERMAL (hybrid NbS)
    veg_eel2 = make_vegetation(x_base; x_start=x_eel_lo, x_end=x_eel_hi,
                                cd=EELGRASS_CD, cdm=EELGRASS_CD, n=EELGRASS_N,
                                dia=EELGRASS_DIA, ht=EELGRASS_HT)
    r = run_scenario("Nourish+eelgrass+thermal"; iveg=3, idiss=1,
        vegetation=veg_eel2, thermal=therm,
        profile_kw=Dict(:nourishment_width=>80.0, :nourishment_elev=>0.8))
    push!(results, r)
    @printf("  %-30s  bluff = %6.2f m²/m  retreat = %5.1f m\n", r.name, r.bluff_erosion, r.retreat)

    println("=" ^ 60)
    println("Done. $(length(results)) scenarios completed.")

    return results
end

# ============================================================================
# Write results to text files for the Python plotter
# ============================================================================
function write_results(results, outdir)
    mkpath(outdir)

    # Summary table
    open(joinpath(outdir, "nbs_summary.txt"), "w") do f
        for r in results
            println(f, "$(r.name)\t$(r.bluff_erosion)\t$(r.retreat)")
        end
    end

    # Per-scenario profiles
    for r in results
        fname = replace(lowercase(r.name), " " => "_", "+" => "_", "(" => "", ")" => "")
        open(joinpath(outdir, "profile_$(fname).txt"), "w") do f
            for j in 1:r.jmax
                @printf(f, "%.2f %.6f %.6f %.6f\n",
                        r.x[j], r.z0[j], r.zb_final[j], r.hrms_final[j])
            end
        end
    end

    # Write x_base, btoe, bcrest for the plotter
    open(joinpath(outdir, "domain_info.txt"), "w") do f
        println(f, "btoe=$(results[1].btoe)")
        println(f, "bcrest=$(results[1].bcrest)")
    end

    println("Results written to $outdir")
end

# ============================================================================
# Main
# ============================================================================
outdir = joinpath(@__DIR__, "movie_output", "nbs_comparison")
results = run_all()
write_results(results, outdir)
