# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

const QUICK_RUN_IVEG3_FV = 1

"""
    quick_run(; profile=:beach_dune, sediment=:medium_sand, waves=:constant,
               nbs=Symbol[], thermal=false, duration_days=1) -> CshoreState

Run a demo simulation in one call (bed friction 0.002; erosion floor 2 m below the profile's lowest
point unless a hardbottom, revetment or the thermal model bounds erosion).
- `profile`: `:planar_beach`, `:beach_dune`, `:arctic_bluff`, `:rocky_shore`
- `sediment`: `:fine_sand`, `:medium_sand`, `:coarse_gravel`, `:arctic_mix`
- `waves`: `:constant`, `:storm`, `:seasonal`
- `nbs`: any of `:eelgrass`, `:kelp`, `:beach_grass`, `:dune_grass`, `:log_jam`, `:breakwater`,
  `:nourishment`, `:gravel_revetment`, `:cobble_revetment`, `:rubble_mound`, `:thermosyphon`,
  `:sod_insulation`, `:snow`
"""
function quick_run(;
    profile::Symbol=:beach_dune,
    sediment::Symbol=:medium_sand,
    waves::Symbol=:constant,
    nbs::Vector{Symbol}=Symbol[],
    thermal::Bool=false,
    duration_days::Real=1,
    outfile::Union{Nothing,String}=nothing,
)
    x, z = if profile == :planar_beach
        planar_beach()
    elseif profile == :beach_dune
        beach_dune_profile()
    elseif profile == :arctic_bluff
        arctic_bluff_profile()
    elseif profile == :rocky_shore
        rocky_shore_profile()
    else
        error("Unknown profile: $profile. Use :planar_beach, :beach_dune, :arctic_bluff, :rocky_shore")
    end

    mf = if sediment == :fine_sand;       sediment_fine_sand()
    elseif sediment == :medium_sand;      sediment_medium_sand()
    elseif sediment == :coarse_gravel;    sediment_coarse_gravel()
    elseif sediment == :arctic_mix;       sediment_arctic_mix()
    else error("Unknown sediment: $sediment")
    end

    wf = if waves == :constant
        constant_waves(; duration_days=duration_days)
    elseif waves == :storm
        storm_sequence(; duration_hours=duration_days * 24.0)
    elseif waves == :seasonal
        seasonal_waves(; duration_years=duration_days / 365.25)
    else error("Unknown waves: $waves")
    end

    veg = nothing
    hardbottom_z = nothing
    iveg = 0
    idiss = 0
    ifv = 0
    veg_presets = intersect(collect(nbs), (:eelgrass, :kelp, :beach_grass, :dune_grass, :log_jam))
    length(veg_presets) <= 1 || throw(ArgumentError(
        "quick_run: at most one vegetation preset per run (got $(join(veg_presets, ", "))): " *
        "a run holds one VegetationInput, and a later preset would silently replace the earlier one"))
    iperm = 0
    porous_cfg = nothing
    porous_z_vec = nothing
    Q_thermo_vec = Float64[]
    R_insul_vec = Float64[]
    snow_cfg = nothing
    snow_depth_bc = nothing

    for n in nbs
        if n == :eelgrass
            veg = nbs_eelgrass(x, z); iveg = 3; idiss = 1; ifv = QUICK_RUN_IVEG3_FV
        elseif n == :kelp
            veg = nbs_kelp(x, z); iveg = 3; idiss = 1; ifv = QUICK_RUN_IVEG3_FV
        elseif n == :beach_grass
            shore_x = _first_x_above(x, z, 0.0)
            bluff_x = _first_x_above(x, z, 2.0)
            veg = nbs_beach_grass(x, z; x_start=shore_x, x_end=bluff_x); iveg = 1
        elseif n == :dune_grass
            crest_x = x[argmax(z)]
            veg = nbs_dune_grass(x, z; x_start=crest_x - 20.0, x_end=crest_x + 10.0); iveg = 1
        elseif n == :log_jam
            shore_x = _first_x_above(x, z, 0.0)
            veg = nbs_log_jam(x, z; x_center=shore_x + 20.0); iveg = 1
        elseif n == :breakwater
            x, z, hardbottom_z = nbs_breakwater(x, z)
        elseif n == :nourishment
            x, z, _ = nbs_nourishment(x, z; volume = 50.0, berm_elev = 1.0)
        elseif n == :thermosyphon
            bluff_start = _first_x_above(x, z, 2.0)
            bluff_end = x[something(findlast(zi -> zi ≥ 2.0, z), length(x))]
            Q_thermo_vec = nbs_thermosyphon(x; x_start=bluff_start, x_end=bluff_end)
            thermal = true
        elseif n == :sod_insulation
            bluff_start = _first_x_above(x, z, 2.0)
            bluff_end = x[something(findlast(zi -> zi ≥ 2.0, z), length(x))]
            R_insul_vec = nbs_sod_insulation(x; x_start=bluff_start, x_end=bluff_end)
            thermal = true
        elseif n == :snow
            snow_cfg = SnowConfig()
            thermal = true
        elseif n == :gravel_revetment
            porous_z_vec, porous_cfg, hb_rev = nbs_gravel_revetment(x, z)
            hardbottom_z = hardbottom_z === nothing ? hb_rev : max.(hardbottom_z, hb_rev)
        elseif n == :cobble_revetment
            porous_z_vec, porous_cfg, hb_rev = nbs_gravel_revetment(x, z; Dn50=0.05, thickness=0.8)
            hardbottom_z = hardbottom_z === nothing ? hb_rev : max.(hardbottom_z, hb_rev)
        elseif n == :rubble_mound
            porous_z_vec, porous_cfg, hb_rev = nbs_gravel_revetment(x, z; Dn50=0.10, thickness=1.5)
            hardbottom_z = hardbottom_z === nothing ? hb_rev : max.(hardbottom_z, hb_rev)
        else
            @warn "Unknown NbS: $n — skipping"
        end
    end

    thermal_cfg = nothing
    thermal_time = nothing
    T_air = nothing
    T_water = nothing
    if thermal
        thermal_cfg = ThermalConfig(R_insulation=R_insul_vec, Q_thermosyphon=Q_thermo_vec)
        tf = seasonal_temperature(; duration_years=duration_days / 365.25)
        thermal_time = wf.timebc
        T_air = [tf.T_air[clamp(round(Int, t / (tf.thermal_time[end] / length(tf.T_air))) + 1,
                                1, length(tf.T_air))] for t in wf.timebc]
        T_water = [tf.T_water[clamp(round(Int, t / (tf.thermal_time[end] / length(tf.T_water))) + 1,
                                    1, length(tf.T_water))] for t in wf.timebc]
    end

    bounded = hardbottom_z !== nothing || porous_z_vec !== nothing || thermal
    floor_z = bounded ? hardbottom_z : minimum(z) - 2.0
    comp = BedComposition(grain_sizes = mf.grain_sizes, fractions = mf.initial_fractions,
                          nlayers = mf.nlayers, layer_thickness = mf.layer_thickness, porosity = mf.porosity)
    cfg =configure(mode = :extended,
        initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = floor_z,
                                    porous_z = porous_z_vec, composition = comp),
        forcing = Forcing(time = wf.timebc, hrms = wf.hrmsbc, tp = wf.tpbc, swl = wf.swlbc, wang = wf.wangbc,
                          thermal = thermal ? ThermalForcing(time = thermal_time, T_air = T_air, T_water = T_water) : nothing),
        bed = Bed(friction = 0.002, sediment = SedimentConfig()),
        hydro = iveg == 3 ? Hydrodynamics(dissipation = idiss, fv = ifv) : Hydrodynamics(dissipation = idiss),
        thermal = thermal ? Thermal(R_insulation = R_insul_vec, Q_thermosyphon = Q_thermo_vec, snow = snow_cfg) : nothing,
        vegetation = veg === nothing ? nothing : Vegetation(drag = veg, mode = iveg),
        structures = porous_cfg === nothing ? nothing : Structures(porous = porous_cfg))

    return run_simulation!(cfg; outfile=outfile)
end

function _first_x_above(x, z, level)
    k = findfirst(zi -> zi ≥ level, z)
    k === nothing && throw(ArgumentError("quick_run: this profile does not reach z = $level m, which the chosen option needs"))
    return x[k]
end
