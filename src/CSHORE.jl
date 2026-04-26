"""
    CSHORE

Julia port of CSHORE USACE (CSHORE_USACE_hardbottom.f) with native multi-fraction
bed composition.

Port target: `/Users/rdchlntc/Documents/GitHub/cshore-permafrost/src/fortran/CSHORE_USACE_hardbottom.f`
(6,828 lines, FORTRAN-77, 27 subroutines, 32 COMMON blocks).

Design:
- Each COMMON block becomes a field in `CshoreConfig` (immutable inputs) or
  `CshoreState` (mutable per-timestep state).
- Multi-fraction state (`bed_mass[j,layer,k]`) is present from day one; single-grain
  runs use `nf=1` as a degenerate case — no branching in transport or Exner.
- The three Python port bug fixes (BUG FIX #24 supply factor, #26 grain sorting,
  #27 no comp[k] scaling) are enforced by design.

Feature scope (in): waves, sediment, Exner, hardbottom (ISEDAV=±1), wet/dry swash,
overtopping/runup (IOVER=1), vegetation (IVEG=1,2,3), porous beds (IPERM=1).

Feature scope (out): dike grass erosion (IPROFL=2), clay (ICLAY=1), wire mesh
(ISEDAV=2), ponded ridge-runnel (IPOND=1), tidal gradient (ITIDE=1), Weibull
spectra (IWEIBULL=1), measured spectrum (IDISS=3).
"""
module CSHORE

using LinearAlgebra
using Printf
using SpecialFunctions: erfc
using Statistics
using Dates
using NCDatasets
using FFTW

# Configuration (immutable inputs — mirrors FORTRAN COMMON blocks read by INPUT)
include("config.jl")

# Mutable simulation state (mirrors COMMON blocks that evolve in time)
include("state.jl")

# Pure utilities (INTGRL, SMOOTH, EXTRAPO, INTERP1, TSINTP)
include("physics/utilities.jl")

# Physics kernels
include("physics/waves.jl")           # LWAVE, DBREAK, GBXAGF, dispersion
include("physics/hydro.jl")           # PARAM, VSTGBY, roller
include("physics/wetdry.jl")          # WETDRY, TRANWD, PROBWD, GBWD, GDWD
include("physics/porous.jl")          # POFLOW
include("physics/vegetation.jl")      # DVEG, PHASEAVEFV
include("physics/overtopping.jl")     # QORATE, WTRANS, runup
include("physics/erosion.jl")         # EROSON — grassed dike + sand-over-clay
include("physics/diffusion.jl")      # Hillslope diffusion (non-wave mass wasting)
include("physics/wind_shear.jl")     # IWINDSHEAR — Kroy shear over topography + lee mask
include("physics/aeolian.jl")         # IAEOLIAN — wind-driven sediment transport (DRT-style)

# Sediment + morphology
include("sediment/fractions.jl")      # fall velocity, critical shields, hiding/exposure
include("sediment/composition.jl")    # bed layer mass tracking, grain sorting
include("sediment/transport.jl")      # SEDTRA + per-fraction wrapper
include("sediment/exner.jl")          # CHANGE — Exner + limiter

# Provenance tracking (optional; included before driver.jl so driver can use types)
include("provenance.jl")

# Thermal / permafrost (optional — drives zb_hard via active-layer thickness)
include("thermal/thermal.jl")

# I/O
include("io/input.jl")                # read_infile, build_config
include("io/output.jl")               # write_obprof, write_osetup (FORTRAN ASCII stubs)
include("io/netcdf.jl")               # NetcdfWriter — CF-1.10 output
include("io/xbeach.jl")               # read_xbeach_params — XBeach params.txt → CshoreConfig
include("io/cshorejl.jl")             # read_cshorejl — native TOML .cshore format

# Top-level driver (must come after io/netcdf.jl so it can use open_netcdf)
include("driver.jl")

# BMI bindings (must come after driver.jl — needs step_bc_window!)
include("bmi.jl")

# High-level presets (must come after driver.jl + io/input.jl)
include("presets.jl")

# Visualization (CairoMakie-based plotting utilities)
include("plotting.jl")

# Environmental data fetching (NDBC, NOAA CO-OPS)
include("data.jl")

# Public API — core types
export CshoreConfig, CshoreState
export OptionFlags, GridConfig, SedimentConfig, MultifractionConfig
export BoundaryTimeSeries, BathyInput
export VegetationInput, OvertoppingConfig, DiffusionConfig
export DikeErosionInput, ClayInput, TidalInput, CurrentInput
export AeolianConfig, AeolianTrappingModel, ContourTrap, VegetationDensityTrap
export VegetationSpecies, MultiSpeciesVegetationTrap
export species_dune_grass, species_shrub, species_forb
export step_aeolian!, update_vegetation_density!
export WindShearConfig, kroy_shear_perturbation, lee_separation_mask, compute_wind_shear!
export ThermalConfig, ThermalBoundaryTimeSeries, ThermalState, SnowConfig
export read_infile, write_outputs, make_sediment, build_config
export read_xbeach_params    # XBeach params.txt reader
export read_cshorejl          # Native CSHORE.jl TOML format reader
export run_simulation!, initialize_state, step_bc_window!
# Provenance tracking
export ProvenanceConfig, ProvenanceState
export init_provenance, step_provenance!, provenance_fractions
export TransportMethod, WatanabeTransport, SvrTransport, OriginalCshoreTransport, SizeAdaptiveTransport
# NetCDF output
export NetcdfWriter, open_netcdf, write_step!, maybe_write_step!, close_netcdf!
# BMI wrapper
export CshoreBMI
# Presets — profile builders
export planar_beach, beach_dune_profile, arctic_bluff_profile, rocky_shore_profile
# Presets — sediment
export sediment_fine_sand, sediment_medium_sand, sediment_coarse_gravel
export sediment_arctic_mix, sediment_custom
export spatially_varying_fractions
# Presets — NbS
export nbs_eelgrass, nbs_kelp, nbs_beach_grass, nbs_dune_grass
export nbs_log_jam, nbs_breakwater, nbs_nourishment
export nbs_gravel_revetment
export nbs_thermosyphon, nbs_sod_insulation
# Presets — wave forcing
export constant_waves, storm_sequence, seasonal_waves
export seasonal_temperature, seasonal_snow
# Presets — quick run
export quick_run
# Plotting
export plot_profile, plot_profile_evolution, plot_wave_field, plot_transport
export plot_hovmoller, plot_mass_balance, plot_swash, plot_thermal, save_figure
# Data fetching
export fetch_ndbc_realtime, fetch_ndbc_historical, fetch_tides
export ndbc_to_cshore_bc, tides_to_swl

end # module CSHORE
