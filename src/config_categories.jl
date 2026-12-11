# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    WindForcing(; time, w10, wangle, windcd = nothing)

Wind on its own time axis, interpolated onto `Forcing.time` (held at its first / last value outside its range).

- `time` (s), `w10` (m/s)
- `wangle`: degrees from shore-normal, the direction the wind blows to; 0 = onshore. `mode = :extended`
  interpolates and window-averages it along the shorter arc (cshore.f: linearly, so 170 and -170 give 0)
- `windcd`: drag coefficient; `nothing` = Large & Pond (1981), cshore.f's rule; 0 = no surf-zone wind stress
  (`mode = :extended` only)
"""
Base.@kwdef struct WindForcing
    time::Vector{Float64}
    w10::Vector{Float64}
    wangle::Vector{Float64}
    windcd::Union{Nothing,Vector{Float64}} = nothing
end

"""
    ThermalForcing(; time, T_air, T_water, snow_depth = nothing)

Air and water temperature (°C) and optional snow depth (m, ≥ 0) on their own axis. A snow depth series
is used as given, with `Thermal.snow` (default `SnowConfig()`) setting its conductivity.
"""
Base.@kwdef struct ThermalForcing
    time::Vector{Float64}
    T_air::Vector{Float64}
    T_water::Vector{Float64}
    snow_depth::Union{Nothing,Vector{Float64}} = nothing
end

"""
    Forcing(; time, hrms, tp, swl, wang, wset, tide, current, wind, thermal)

Every time series the run is driven by. `time/hrms/tp/swl` are the wave and
water-level boundary condition; `wang` (deg) and `wset` (m) default to zero (the default mode
takes `wset` in lab mode only: cshore.f sets WSETBC = 0 in field mode).
`tide::TidalInput`, `current::CurrentInput`, `wind::WindForcing` and
`thermal::ThermalForcing` are present when the process that consumes them is.
"""
Base.@kwdef struct Forcing
    time::Vector{Float64}
    hrms::Vector{Float64}
    tp::Vector{Float64}
    swl::Vector{Float64}
    wang::Union{Nothing,Vector{Float64}} = nothing
    wset::Union{Nothing,Vector{Float64}} = nothing
    tide::Union{Nothing,TidalInput} = nothing
    current::Union{Nothing,CurrentInput} = nothing
    wind::Union{Nothing,WindForcing} = nothing
    thermal::Union{Nothing,ThermalForcing} = nothing
    lab_units::Bool = false
    t_end::Union{Nothing,Float64} = nothing
    window_mean::Bool = false
end

"""
    BedComposition(; grain_sizes, fractions, spatial, nlayers, layer_thickness, porosity)

Initial bed composition: grain sizes (m), their fractions (or a `spatial`
matrix, one row per bathymetry node), and the rolling-stack geometry.
"""
Base.@kwdef struct BedComposition
    grain_sizes::Vector{Float64} = Float64[]
    fractions::Vector{Float64} = [1.0]
    spatial::Matrix{Float64} = zeros(0, 0)
    nlayers::Int = 3
    layer_thickness::Float64 = 0.1
    porosity::Float64 = 0.4
end

"""
    CrossShoreLine(; x, z, friction = nothing, hardbottom_z = nothing, hardbottom_x = nothing, y = 0.0, angle = 0.0)

One cross-shore line of a multi-line run (cshore.f ILINE > 1): profile `x`, `z` (x = 0 at the seaward
boundary), friction factor (`nothing` = `Bed.friction`), optional hard bottom (at `x`, or at its own
points `hardbottom_x` as `InitialConditions.hardbottom_x`), alongshore coordinate `y`
(YLINE, m) and azimuth `angle` (AGLINE, degrees, same reference as the wave angle).
"""
Base.@kwdef struct CrossShoreLine
    x::Vector{Float64}
    z::Vector{Float64}
    friction::Union{Nothing,Float64,Vector{Float64}} = nothing
    hardbottom_z::Union{Nothing,Vector{Float64}} = nothing
    hardbottom_x::Union{Nothing,Vector{Float64}} = nothing
    y::Float64 = 0.0
    angle::Float64 = 0.0
end

"""
    InitialConditions(; x, z, dx, dx_fine, refine, refine_x0, refine_x1, refine_z0, refine_z1, transition_length,
                        hardbottom_z, hardbottom_x, porous_z, allow_unbounded,
                        composition, T_init, T_init_profile, T_lower, lines)

The profile (`x`, `z`), the grid, the erosion bounds, the initial bed composition and the initial ground
temperature. `hardbottom_x` gives the floor its own points (cshore.f XPINP): `hardbottom_z` is then a
vector at those points and the floor is linear between them at every node; `nothing`: `hardbottom_z` is
at `x`. `dx_fine` left unset: `mode = :extended` refines a morphodynamic run to 0.1 m in the band
`refine` places (`:auto`: transition 5·dx and 5 m past the crest unless `transition_length` /
`refine_margin_landward` are given). `lines` (length ≥ 2) makes a multi-line run (cshore.f ILINE):
`lines[1]` must be the profile `x`, `z`; uniform grid, one grain size, and none of thermal, aeolian,
vegetation, groundwater, dike, clay, transmission, ponding, wall, wire mesh, stone on sand, tide or an
imposed current.
"""
Base.@kwdef struct InitialConditions
    x::Vector{Float64}
    z::Vector{Float64}
    dx::Float64
    dx_fine::Float64 = NaN
    refine::Symbol = :auto
    refine_x0::Float64 = NaN
    refine_x1::Float64 = NaN
    refine_z0::Float64 = NaN
    refine_z1::Float64 = NaN
    transition_length::Float64 = 50.0
    refine_margin_landward::Float64 = 0.0
    hardbottom_z::Union{Nothing,Float64,Vector{Float64}} = nothing
    hardbottom_x::Union{Nothing,Vector{Float64}} = nothing
    porous_z::Union{Nothing,Vector{Float64}} = nothing
    allow_unbounded::Bool = false
    hardbottom_active::Union{Nothing,Bool} = nothing
    composition::BedComposition = BedComposition()
    T_init::Float64 = -5.0
    T_init_profile::Vector{Tuple{Float64,Float64}} = Tuple{Float64,Float64}[]
    T_lower::Float64 = -5.0
    smooth_bottom::Bool = false
    segment_inputs::Bool = true
    lines::Vector{CrossShoreLine} = CrossShoreLine[]
end

"""
    TransportOptions(; formula, svr_scale, svr_wave_scale, svr_current_scale,
                       size_dependent_shields, hiding_exposure, hiding_method,
                       tadapt_multiplier, facDOD, ...)

Transport choices. `formula`: `:original` (cshore.f SEDTRA for every class), `:soulsby_vanrijn` (Soulsby 1997
eq. 136; with oblique waves it needs `Hydrodynamics(v_transport = true)`), or `:size_adaptive` (classes
d >= `GRAVEL_D` move by SEDTRA's stone/gravel branch, Kobayashi et al. 2010, with Nc = `PorousInput.cstabn`
when finite, else `GRAVEL_CSTABN`; finer classes by Soulsby-Van Rijn when `v_transport`, else SEDTRA).
"""
Base.@kwdef struct TransportOptions
    formula::Symbol = :original
    svr_scale::Float64 = 1.0
    svr_wave_scale::Float64 = 1.0
    svr_current_scale::Float64 = 1.0
    size_dependent_shields::Bool = true
    hiding_exposure::Bool = false
    hiding_method::Symbol = :egiazaroff
    tadapt_multiplier::Float64 = 1.0
    facDOD::Float64 = 0.2
    igmild::Symbol = :off
    xbeach_facsl::Float64 = 0.0
    swash_transport_unblended::Bool = false
end

const GRAVEL_D = 2.0e-3

const GRAVEL_CSTABN = 0.7

"""
    Bed(; friction, sediment, transport, clay, slopes, seaward_sediment,
          landward_sediment, f_min, f_sheet, theta_sheet, f_ripple_exp)

What the bed is made of and how it moves. `friction` (scalar, or a per-node vector) is required;
`sediment === nothing` is a fixed bed.
"""
Base.@kwdef struct Bed
    friction::Union{Float64,Vector{Float64}}
    sediment::Union{Nothing,SedimentConfig} = nothing
    morphodynamic::Union{Nothing,Bool} = nothing
    transport::TransportOptions = TransportOptions()
    clay::Union{Nothing,ClayInput} = nothing
    slopes::SlopeRelaxationConfig = SlopeRelaxationConfig()
    seaward_sediment::Union{Nothing,Symbol} = nothing
    landward_sediment::Symbol = :closed
    alongshore_gradient::Bool = false
    washload_d::Float64 = 0.0
    friction_model::Symbol = :constant
    ks_factor::Float64 = 2.5
    fw_max::Float64 = 0.3
    friction_regime::Bool = false
    f_min::Float64 = 0.002
    f_sheet::Float64 = 0.015
    theta_sheet::Float64 = 1.0
    f_ripple_exp::Float64 = 0.5
    floor_transport_limit::Bool = false
end

"""
    Breaking(; gamma, method, a, b, min, max, sr_slope, delay)

Depth-limited breaking: `method = :constant` (`gamma`), `:ruessink2003` (γ = a·kh + b in [min, max]) or
`:steepness_sr` (γ = sr_slope·√(Hs/L), Hs = √2·Hrms, in [min, max]); `delay` for breaker delay.
"""
Base.@kwdef struct Breaking
    gamma::Float64 = 0.78
    method::Symbol = :constant
    a::Float64 = 0.76
    b::Float64 = 0.29
    min::Float64 = 0.35
    max::Float64 = 0.90
    sr_slope::Float64 = 3.9
    delay::Float64 = 0.0
end

"""
    Hydrodynamics(; breaking, nonlinearity, face_reflect,
                    roller, angle, wave_current, alongshore,
                    transmission, nl_dispersion, v_transport, dissipation,
                    fv, breaking_fraction, saturation_limit,
                    submerged_transmission, breaker_delay_lam,
                    breaker_delay_mode, longshore_mixing_M)

Wave transformation, breaking, currents and swash. The Bools are cshore.f's
`I*` flags; `dissipation` is cshore.f IDISS (IVEG=3: 1 Mendez & Losada,
2 Chen & Zhao with JONSWAP, 3 Chen & Zhao with a measured spectrum) and `fv`
is IFV.
"""
Base.@kwdef struct Hydrodynamics
    breaking::Breaking = Breaking()
    nonlinearity::Union{Nothing,WaveNonlinearityConfig} = nothing
    face_reflect::Union{Nothing,FaceReflectConfig} = nothing
    roller::Bool = false
    angle::Bool = false
    wave_current::Bool = false
    alongshore::Bool = false
    transmission::Bool = false
    nl_dispersion::Bool = false
    v_transport::Bool = false
    dissipation::Int = 0
    fv::Union{Nothing,Int} = nothing
    breaking_fraction::Symbol = :battjes_janssen
    saturation_limit::Bool = false
    submerged_transmission::Bool = false
    breaker_delay_lam::Float64 = 0.0
    breaker_delay_mode::Symbol = :onset
    longshore_mixing_M::Float64 = 0.0
end

"""
    Thermal(; k_frozen, k_thawed, C_frozen, C_thawed, L, moisture,
              alt_lateral_max, z_bottom, R_insulation, Q_thermosyphon, snow)

Permafrost material properties and the active-layer model; needs `Forcing.thermal`. `moisture`:
volumetric water content of exposed ground (latent heat `L·moisture`); submerged ground holds
`BedComposition.porosity`. `R_insulation` (m²·K/W) and `Q_thermosyphon` (W/m²): one value per input
point of `InitialConditions.x`, or per grid node.
"""
Base.@kwdef struct Thermal
    k_frozen::Float64 = 1.5
    k_thawed::Float64 = 0.8
    C_frozen::Float64 = 1.8e6
    C_thawed::Float64 = 3.0e6
    L::Float64 = 3.34e8
    moisture::Float64 = 0.35
    alt_lateral_max::Float64 = 1.0
    z_bottom::Float64 = -Inf
    R_insulation::Vector{Float64} = Float64[]
    Q_thermosyphon::Vector{Float64} = Float64[]
    snow::Union{Nothing,SnowConfig} = nothing
end

"""
    Vegetation(; drag::VegetationInput, mode, dynamics, cover)

- `drag`: stem geometry the wave model dissipates on (`mode` = cshore.f IVEG 1/2/3)
- `dynamics`: has no effect; `true` is refused (dynamic aeolian cover: `dynamics_enabled` of the `cover` model)
- `cover`: surface-cover model of the aeolian kernel (`ContourVegetation`, `DensityVegetation`, `MultiSpeciesVegetation`)
- `root_binding`: uncalibrated heuristic; scales the transport by 1 − min(vegn·vegrd/500, 0.3) in the rooted layer
"""
Base.@kwdef struct Vegetation
    drag::Union{Nothing,VegetationInput} = nothing
    mode::Int = 1
    dynamics::Bool = false
    cover::Union{Nothing,AeolianVegetationModel} = nothing
    root_binding::Bool = false
end

"""
    Aeolian(; kernel = AeolianConfig(), windshear, wave_coupling, threshold_extras)

Wind-blown transport. Needs `Forcing.wind`. Vegetation cover comes from `Vegetation.cover`.
"""
Base.@kwdef struct Aeolian
    kernel::AeolianConfig = AeolianConfig()
    windshear::Union{Nothing,WindShearConfig} = nothing
    wave_coupling::Bool = false
    threshold_extras::Bool = false
end

"""
    Groundwater(; model::GroundwaterConfig, infiltration, ponding)

Subsurface hydrology: the groundwater model, infiltration (cshore.f INFILT)
and ponding (IPOND).
"""
Base.@kwdef struct Groundwater
    model::Union{Nothing,GroundwaterConfig} = nothing
    infiltration::Bool = false
    ponding::Bool = false
    iqydy::Union{Nothing,Bool} = nothing
end

"""
    Structures(; dike, porous, stone_diameter, wall, crest_height, runup_wire_height,
                 landward_swl_mode, landward_swl, wire_mesh, stone_on_sand, cpston)

- `dike::DikeErosionInput`, `porous::PorousInput` (`stone_diameter`, m), `wall` (vertical wall)
- `crest_height`: crest elevation (m; cshore.f RCREST)
- `runup_wire_height`: cshore.f RWH (m); enters the runup statistics only
- `wire_mesh` (cshore.f ISEDAV = 2, WMINP): one flag per bathymetry input point, for the segment (x_k, x_{k+1}];
  > 0 = the bed there cannot erode below the initial bed
- `stone_on_sand` (cshore.f ISTSAN = 1; needs `porous` and `Solver(exner = :fortran_change)`): `porous.zpinp` is
  the sand surface beneath a fixed stone layer; sand transport is reduced by `exp(-cpston·hp/d50)`
"""
Base.@kwdef struct Structures
    dike::Union{Nothing,DikeErosionInput} = nothing
    porous::Union{Nothing,PorousInput} = nothing
    stone_diameter::Float64 = 0.02
    wall::Bool = false
    wire_mesh::Union{Nothing,Vector{Float64}} = nothing
    stone_on_sand::Bool = false
    cpston::Float64 = 1.0
    crest_height::Float64 = NaN
    runup_wire_height::Float64 = 0.02
    crest_width::Union{Nothing,Float64} = nothing
    landward_swl_mode::Int = 0
    landward_swl::Union{Nothing,Vector{Float64}} = nothing
end

"""
    Numerics(; max_dzb_per_step, dzb_dt_control,
               min_substep_s, max_substep_s, sorting_cfl, n_composition_smooth,
               n_face_flux_smooth, face_flux_smoothing_length,
               composition_smoothing_length, thermal_nz, thermal_dz,
               mass_ledger, mass_budget_check, calm_window_hrms)

Discretisation and solver control.
"""
Base.@kwdef struct Numerics
    max_dzb_per_step::Float64 = 0.1
    dzb_dt_control::Bool = true
    min_substep_s::Float64 = 0.0
    max_substep_s::Float64 = Inf
    sorting_cfl::Float64 = 4.0
    n_composition_smooth::Int = 1
    n_face_flux_smooth::Int = 0
    face_flux_smoothing_length::Float64 = 0.0
    composition_smoothing_length::Float64 = 0.0
    thermal_nz::Int = 30
    thermal_dz::Float64 = 0.1
    mass_ledger::Bool = false
    mass_budget_check::Symbol = :warn
    calm_window_hrms::Float64 = 0.0
end

"""
    Output(; outdir, outfile, interval_s, composition, T_profile, transport)

What `run_simulation!` writes. `interval_s = 0` writes every BC window.
"""
struct Output
    outdir::String
    outfile::Union{Nothing,String}
    interval_s::Float64
    composition::Bool
    T_profile::Bool
    transport::Bool
end
function Output(; outdir = ".", outfile = nothing, interval_s = 0.0, composition = true, T_profile = true,
                  transport = true, lab_units = nothing)
    lab_units === nothing || throw(ArgumentError(
        "Output(lab_units = ...) was removed: it had no effect. Lab units are a forcing setting, Forcing(lab_units = ...)"))
    return Output(outdir, outfile, interval_s, composition, T_profile, transport)
end


"""
    Solver(; exner, smoothing, smoothing_operator, half_window_cap, fv_landward_tail,
            seaward_decay_padding, wave_current_flux, fortran_numerics,
            swash_zone, swash_hwdmin, swash_start_gap, eps1, eps2, maxite, iwcint_along_tol,
            iwcint_along_maxite, min_depth_wcint, sismax, submerged_h_min, roller_beta,
            thermal_cfl, mass_budget_atol, mass_budget_rtol)

The solver's branch switches and iteration constants. The struct defaults are those of `mode = :extended`;
`mode = :cshore_f` selects cshore.f's branches (`fortran_equivalent`).
"""
Base.@kwdef struct Solver
    exner::Symbol = :finite_volume
    smoothing::Bool = true
    smoothing_operator::Symbol = :tridiagonal
    half_window_cap::Bool = true
    fv_landward_tail::Bool = false
    seaward_decay_padding::Bool = true
    implicit_slope::Bool = true
    wave_current_flux::Symbol = :fortran
    fortran_numerics::Bool = false
    swash_zone::Bool = true
    swash_hwdmin::Union{Nothing,Float64,Symbol} = :fortran
    swash_start_gap::Int = 0
    eps1::Float64 = 1e-3
    eps2::Float64 = 1e-6
    maxite::Int = 20
    iwcint_along_tol::Float64 = 5e-3
    iwcint_along_maxite::Int = 5
    min_depth_wcint::Float64 = 0.10
    sismax::Float64 = 1.0
    submerged_h_min::Float64 = 0.02
    roller_beta::Float64 = 0.1
    thermal_cfl::Float64 = 0.4
    mass_budget_atol::Float64 = 1.0e-6
    mass_budget_rtol::Float64 = 1.0e-9
end

"""
    UserConfig

The configuration categories of a run (Output is a run-time argument).
"""
Base.@kwdef struct UserConfig
    initial::InitialConditions
    forcing::Forcing
    bed::Bed
    hydro::Hydrodynamics = Hydrodynamics()
    thermal::Union{Nothing,Thermal} = nothing
    vegetation::Union{Nothing,Vegetation} = nothing
    aeolian::Union{Nothing,Aeolian} = nothing
    groundwater::Union{Nothing,Groundwater} = nothing
    structures::Union{Nothing,Structures} = nothing
    numerics::Numerics = Numerics()
    solver::Solver = Solver()
    mode::Symbol = :extended
end

is_morphodynamic(u::UserConfig)  = u.bed.morphodynamic === nothing ? u.bed.sediment !== nothing : u.bed.morphodynamic
veg_fv(u::UserConfig) = u.hydro.fv === nothing ? (u.solver.fortran_numerics ? 0 : 1) : u.hydro.fv
is_fixed_bed(u::UserConfig)      = !is_morphodynamic(u)
is_dike_mode(u::UserConfig)      = u.structures !== nothing && u.structures.dike !== nothing
has_current(u::UserConfig)       = u.forcing.current !== nothing
has_tide(u::UserConfig)          = u.forcing.tide !== nothing
has_wind(u::UserConfig)          = u.forcing.wind !== nothing
has_aeolian(u::UserConfig)       = u.aeolian !== nothing
has_porous(u::UserConfig)        = u.structures !== nothing && u.structures.porous !== nothing
has_clay(u::UserConfig)          = u.bed.clay !== nothing
porous_separate(u::UserConfig)   = has_porous(u) && !u.solver.fortran_numerics &&
                                   !u.structures.stone_on_sand && u.structures.wire_mesh === nothing && !has_clay(u)
veg_mode(u::UserConfig)          = (u.vegetation === nothing || u.vegetation.drag === nothing) ? 0 : u.vegetation.mode
lab_units(u::UserConfig)         = u.forcing.lab_units

has_infiltration(u::UserConfig)  = u.groundwater !== nothing && u.groundwater.infiltration
has_windshear(u::UserConfig)     = u.aeolian !== nothing && u.aeolian.windshear !== nothing
profile_mode(u::UserConfig)      = is_dike_mode(u) ? 2 : (is_morphodynamic(u) ? 1 : 0)
function enforces_floor(u::UserConfig)
    ic = u.initial
    ic.hardbottom_active === nothing || return ic.hardbottom_active
    return ic.hardbottom_z !== nothing
end

sediment(u::UserConfig)        = u.bed.sediment === nothing ? SedimentConfig(wf = 0.026) : u.bed.sediment
function multifraction(u::UserConfig)
    c = u.initial.composition; t = u.bed.transport; n = u.numerics
    MultifractionConfig(grain_sizes = c.grain_sizes, nlayers = c.nlayers, layer_thickness = c.layer_thickness,
        porosity = c.porosity, initial_fractions = c.fractions, initial_fractions_spatial = c.spatial,
        use_size_dependent_shields = t.size_dependent_shields, use_hiding_exposure = t.hiding_exposure,
        hiding_method = t.hiding_method, tadapt_multiplier = t.tadapt_multiplier,
        facDOD = t.facDOD, transport_formula = t.formula,
        svr_scale = t.svr_scale, svr_wave_scale = t.svr_wave_scale, svr_current_scale = t.svr_current_scale,
        n_face_flux_smooth = n.n_face_flux_smooth,
        n_composition_smooth = n.n_composition_smooth,
        face_flux_smoothing_length = n.face_flux_smoothing_length,
        composition_smoothing_length = n.composition_smoothing_length)
end
function thermal_config(u::UserConfig)
    t = u.thermal; t === nothing && return nothing
    ic = u.initial; n = u.numerics
    ThermalConfig(nz = n.thermal_nz, dz = n.thermal_dz, cfl_safety = u.solver.thermal_cfl,
        k_frozen = t.k_frozen, k_thawed = t.k_thawed, C_frozen = t.C_frozen, C_thawed = t.C_thawed, L = t.L,
        moisture = t.moisture, T_init = ic.T_init, T_lower = ic.T_lower, T_init_profile = ic.T_init_profile,
        alt_lateral_max = t.alt_lateral_max, z_bottom = t.z_bottom,
        R_insulation = t.R_insulation, Q_thermosyphon = t.Q_thermosyphon)
end
function thermal_bc(u::UserConfig)
    f = u.forcing.thermal; f === nothing && return nothing
    ThermalBoundaryTimeSeries(time = f.time, T_air = f.T_air, T_water = f.T_water,
                              snow_depth = f.snow_depth === nothing ? Float64[] : f.snow_depth)
end
snow(u::UserConfig)            = u.thermal === nothing ? nothing : u.thermal.snow
veg_drag(u::UserConfig)        = (u.vegetation === nothing || veg_mode(u) == 0) ? nothing : u.vegetation.drag
aeolian_kernel(u::UserConfig)  = u.aeolian === nothing ? nothing : u.aeolian.kernel
windshear(u::UserConfig)       = u.aeolian === nothing ? nothing : u.aeolian.windshear
groundwater_model(u::UserConfig) = u.groundwater === nothing ? nothing : u.groundwater.model
porous(u::UserConfig)          = u.structures === nothing ? nothing : u.structures.porous
dike(u::UserConfig)            = u.structures === nothing ? nothing : u.structures.dike

crest_levels(u::UserConfig)    = (u.structures === nothing || isnan(u.structures.crest_height)) ? Float64[] : [u.structures.crest_height]
runup_wire_height(u::UserConfig) = u.structures === nothing ? 0.02 : u.structures.runup_wire_height
