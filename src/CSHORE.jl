# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    CSHORE

Julia implementation of the cross-shore model CSHORE (cshore.f) with multi-fraction bed composition.
Inputs are held in `CshoreConfig`, mutable state in `CshoreState`.
"""
module CSHORE

using LinearAlgebra
using Printf
using SpecialFunctions: erfc, erf
using Statistics
using Dates
using NCDatasets
using FFTW

include("config.jl")
include("thermal/thermal_types.jl")
include("state.jl")
include("utilities.jl")
include("diagnostics.jl")
include("hydrodynamics/waves.jl")
include("hydrodynamics/hydro.jl")
include("hydrodynamics/wetdry.jl")
include("hydrodynamics/overtopping.jl")
include("vegetation.jl")
include("groundwater/porous.jl")
include("groundwater/groundwater.jl")
include("aeolian/wind_shear.jl")
include("aeolian/aeolian.jl")
include("sediment/fractions.jl")
include("sediment/composition.jl")
include("sediment/transport.jl")
include("sediment/exner.jl")
include("sediment/mass_budget.jl")
include("sediment/erosion.jl")
include("sediment/diffusion.jl")
include("sediment/avalanche.jl")
include("provenance.jl")
include("thermal/thermal.jl")
include("io/input.jl")
include("io/output.jl")
include("io/netcdf.jl")
include("io/xbeach.jl")
include("io/cshorejl.jl")
include("io/read_config.jl")
include("driver.jl")
include("bmi.jl")
include("presets/profiles.jl")
include("presets/sediment.jl")
include("presets/nbs.jl")
include("presets/forcing.jl")
include("presets/quick_run.jl")
include("configure.jl")
include("ensemble.jl")
include("cli.jl")

const DEFAULT_FACE_BAND = Ref(true)
export CshoreConfig, CshoreState
export GridConfig, SedimentConfig, MultifractionConfig
export VegetationInput, SwashConfig, DiffusionConfig, FaceReflectConfig
export SlopeRelaxationConfig
export DikeErosionInput, ClayInput, TidalInput, CurrentInput, PorousInput
export AeolianConfig, AeolianVegetationModel, ContourVegetation, DensityVegetation
export WaveNonlinearityConfig
export GroundwaterConfig
export VegetationSpecies, MultiSpeciesVegetation
export species_dune_grass, species_shrub, species_forb
export update_vegetation_density!
export WindShearConfig, compute_wind_shear!
export ThermalConfig, ThermalBoundaryTimeSeries, SnowConfig
export read_infile
export write_fortran_output!
export configure, InitialConditions, CrossShoreLine, BedComposition, Forcing, WindForcing, ThermalForcing
export Bed, TransportOptions, Hydrodynamics, Breaking, Thermal, Vegetation, Aeolian
export Groundwater, Structures, Numerics, Solver, Output, UserConfig, auto_refine_band, fortran_equivalent
export read_xbeach_params
export read_cshorejl
export read_config
export run_simulation!, initialize_state, step_bc_window!
export mass_budget_terms, check_mass_budget!
export diagnostics_help, migrate_cshore_config
export is_telescoping, generate_grid_nodes
export EnsembleResult, ensemble_run, successes, failures
export ProvenanceConfig, ProvenanceState
export init_provenance, step_provenance!, provenance_fractions
export open_netcdf, write_step!, close_netcdf!
export CshoreBMI
export bmi_inject_dzb!, bmi_inject_dmass!, bmi_compute_qby_total!
export planar_beach, beach_dune_profile, arctic_bluff_profile, rocky_shore_profile
export sediment_fine_sand, sediment_medium_sand, sediment_coarse_gravel
export sediment_arctic_mix, sediment_custom
export spatially_varying_fractions
export nbs_eelgrass, nbs_kelp, nbs_beach_grass, nbs_dune_grass
export nbs_log_jam, nbs_breakwater, nbs_nourishment
export nbs_gravel_revetment
export nbs_thermosyphon, nbs_sod_insulation
export constant_waves, storm_sequence, seasonal_waves
export seasonal_temperature, seasonal_snow
export quick_run
export julia_main

end
