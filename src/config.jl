# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    OptionFlags

cshore.f-style option flags, set once at input time.
"""
Base.@kwdef struct OptionFlags
    iprofl::Int = 1
    iangle::Int = 0
    iroll::Int  = 0
    iwind::Int  = 0
    iperm::Int  = 0
    iover::Int  = 1
    iwcint::Int = 0
    isedav::Int = 0
    iwtran::Int = 0
    ivwall::Vector{Int} = Int[]
    ilab::Int   = 0
    infilt::Int = 0
    ipond::Int  = 0
    itide::Int  = 0
    iline::Int  = 1
    iqydy::Int  = 0
    iveg::Int   = 0
    iclay::Int  = 0
    ismooth::Int = 1
    idiss::Int  = 0
    ifv::Int    = 0
    iweibull::Int = 0
    iasym::Int  = 0
    iwcint_along::Int = 0
    iv_transport::Int = 0
    iwindshear::Int = 0
    iwave_aeolian_coupling::Int = 0
    iwind_threshold_extras::Int = 0
    iveg_dynamics::Int = 0
    iaeolian::Int = 0
    icurrent::Int = 0
    inl_dispersion::Int = 0
    ifriction_spatial::Int = 0
end

"""
    GridConfig

Grid and discretization parameters.
"""
Base.@kwdef struct GridConfig
    dx::Float64
    nn::Int = 20000
    nb::Int = 30000
    nl::Int = 1

    dx_fine::Float64 = 0.0
    refine_x0::Float64 = NaN
    refine_x1::Float64 = NaN
    transition_length::Float64 = 50.0
end

"""
    is_telescoping(g::GridConfig) -> Bool

True when the grid is non-uniform (`dx_fine > 0`).
"""
is_telescoping(g::GridConfig) = g.dx_fine > 0.0

"""
    SedimentConfig

Single representative grain parameters (with several fractions `d50` is only a fallback). The keyword
constructor computes the derived fields (`wfsgm1`, `gsgm1`, `gsd50s`, `bld`) as cshore.f INPUT does.
"""
struct SedimentConfig
    wf::Float64
    sg::Float64
    sporo1::Float64
    tanphi::Float64
    bslop1::Float64
    bslop2::Float64
    effb::Float64
    efff::Float64
    d50::Float64
    shield::Float64
    blp::Float64
    slp::Float64
    slpot::Float64
    bedlm::Float64
    wfsgm1::Float64
    gsgm1::Float64
    gsd50s::Float64
    bld::Float64
end

"""
    SedimentConfig(; d50, sg, sporo1, tanphi, effb, efff, shield, blp, slp, slpot, bedlm, wf, ...)

Keyword constructor. `wf` is derived from `d50` by Soulsby (1997) unless
given; the four derived fields are always computed.
"""
function SedimentConfig(; d50::Float64 = 0.3e-3, sg::Float64 = 2.65,
                          sporo1::Float64 = 0.6, tanphi::Float64 = 0.63,
                          bslop1::Float64 = 0.0, bslop2::Float64 = 0.0,
                          effb::Float64 = 0.005, efff::Float64 = 0.005,
                          shield::Float64 = 0.05, blp::Float64 = 2e-3,
                          slp::Float64 = 0.2, slpot::Float64 = 0.1, bedlm::Float64 = 1.0,
                          wf::Union{Nothing,Float64} = nothing)
    gsgm1 = GRAV * (sg - 1.0)
    wf_val = wf === nothing ? soulsby_settling_velocity(d50, sg) : wf
    return SedimentConfig(wf_val, sg, sporo1, tanphi, bslop1, bslop2, effb, efff,
                          d50, shield, blp, slp, slpot, bedlm,
                          wf_val * (sg - 1.0), gsgm1, gsgm1 * d50 * shield, blp / gsgm1)
end

"""
    soulsby_settling_velocity(d50, sg; ν = 1.0e-6) -> wf (m/s)

Soulsby (1997) eq. 102 with the Stokes / Newton limits.
"""
function soulsby_settling_velocity(d50::Float64, sg::Float64; ν::Float64 = 1.0e-6)
    sgm1 = sg - 1.0
    dstar = d50 * (sgm1 * GRAV / ν^2)^(1/3)
    if dstar < 1.0
        return sgm1 * GRAV * d50^2 / (18 * ν)
    elseif dstar < 100.0
        return ν / d50 * (sqrt(10.36^2 + 1.049 * dstar^3) - 10.36)
    else
        return 1.05 * sqrt(sgm1 * GRAV * d50)
    end
end


"""
    MultifractionConfig

Multi-layer, multi-fraction bed composition. A single grain uses the same
`(nx, nlayers, nf)` arrays with `nf = 1`.
"""
Base.@kwdef struct MultifractionConfig
    grain_sizes::Vector{Float64} = Float64[]
    nlayers::Int = 3
    layer_thickness::Float64 = 0.1
    porosity::Float64 = 0.4
    initial_fractions::Vector{Float64} = [1.0]
    use_size_dependent_shields::Bool = true
    use_hiding_exposure::Bool = false
    hiding_method::Symbol = :egiazaroff
    tadapt_multiplier::Float64 = 1.0
    facDOD::Float64 = 0.2
    n_face_flux_smooth::Int    = 0
    n_composition_smooth::Int  = 1
    face_flux_smoothing_length::Float64 = 0.0
    composition_smoothing_length::Float64 = 0.0
    transport_formula::Symbol = :original
    svr_scale::Float64         = 1.0
    svr_wave_scale::Float64    = 1.0
    svr_current_scale::Float64 = 1.0
    initial_fractions_spatial::Matrix{Float64} = zeros(0, 0)
end

nfractions(m::MultifractionConfig) = length(m.grain_sizes)

"""
    validate(m::MultifractionConfig)

One fraction per grain size, every fraction >= 0, `initial_fractions` summing to 1 and every row of
`initial_fractions_spatial` (one column per grain size) summing to 1 within 1e-3 (rounded file values; the rows
are rescaled to 1 when the bed is filled).
"""
function validate(m::MultifractionConfig)
    nf = nfractions(m)
    length(m.initial_fractions) == nf ||
        throw(ArgumentError("initial_fractions length $(length(m.initial_fractions)) ≠ nf=$nf"))
    all(>=(0.0), m.initial_fractions) ||
        throw(ArgumentError("initial_fractions must be >= 0 (got $(m.initial_fractions))"))
    sum_f = sum(m.initial_fractions)
    isapprox(sum_f, 1.0; atol=1e-9) ||
        throw(ArgumentError("initial_fractions must sum to 1.0 (got $sum_f)"))
    fs = m.initial_fractions_spatial
    if size(fs, 1) > 0
        size(fs, 2) == nf || throw(ArgumentError(
            "the spatial fractions have $(size(fs, 2)) columns but there are $nf grain sizes: one column per size"))
        for i in axes(fs, 1)
            row = view(fs, i, :)
            all(v -> isfinite(v) && v >= 0.0, row) || throw(ArgumentError(
                "spatial fractions, row $i: every fraction must be >= 0 (got $(collect(row)))"))
            abs(sum(row) - 1.0) <= 1e-3 || throw(ArgumentError(
                "spatial fractions, row $i sums to $(sum(row)), not 1: give fractions, not percent " *
                "(got $(collect(row)))"))
        end
    end
    all(d -> d > 0, m.grain_sizes) ||
        throw(ArgumentError("grain_sizes must be positive"))
    m.nlayers >= 1 || throw(ArgumentError("nlayers must be ≥ 1"))
    0 ≤ m.porosity < 1 || throw(ArgumentError("porosity must be in [0,1)"))
    return nothing
end

"""
    BoundaryTimeSeries

Time-ordered offshore boundary conditions.
"""
Base.@kwdef struct BoundaryTimeSeries
    timebc::Vector{Float64}
    tpbc::Vector{Float64}
    hrmsbc::Vector{Float64}
    wsetbc::Vector{Float64}
    swlbc::Vector{Float64}
    wangbc::Vector{Float64}
    w10::Vector{Float64}      = Float64[]
    wangle::Vector{Float64}   = Float64[]
    windcd::Vector{Float64}   = Float64[]
end

ntime(bc::BoundaryTimeSeries) = length(bc.timebc)

"""
    BathyInput

Raw input bathymetry of each cross-shore line, interpolated onto the grid as in SUBROUTINE BOTTOM.
`zhinp` is the erosion floor at the bathymetry points; `xfloor`, `zfloor`, `nfloor` hold the floor on
its own points (cshore.f XPINP, ZPINP, NPINP) when it was given there, and are empty otherwise.
"""
Base.@kwdef struct BathyInput
    xbinp::Matrix{Float64}
    zbinp::Matrix{Float64}
    fbinp::Matrix{Float64}
    nbinp::Vector{Int}
    xs::Vector{Float64}
    yline::Vector{Float64} = Float64[]
    dyline::Vector{Float64} = Float64[]
    agline::Vector{Float64} = Float64[]
    zhinp::Matrix{Float64} = zeros(0, 0)
    xfloor::Matrix{Float64} = zeros(0, 0)
    zfloor::Matrix{Float64} = zeros(0, 0)
    nfloor::Vector{Int} = Int[]
end

"""
    PorousInput

Permeable layer (cshore.f IPERM = 1).
"""
Base.@kwdef struct PorousInput
    xpinp::Matrix{Float64}
    zpinp::Matrix{Float64}
    npinp::Vector{Int}
    wnu::Float64    = 1.0e-6
    snp::Float64    = 0.4
    sdp::Float64    = 0.02
    alpha::Float64  = 1000.0
    beta1::Float64  = 5.0
    beta2::Float64  = 5.0
    cstabn::Float64 = NaN
    ztop::Matrix{Float64} = zeros(0, 0)
end

"""
    PorousInput(x, zp; porosity=0.4, stone_diameter=0.02, viscosity=1e-6, cstabn=NaN, ztop=nothing)

`x`, `zp`: bottom elevation of the porous layer along the profile; `ztop` (optional, same length): its top;
`cstabn`: cshore.f CSTABN (0.6-1.1). Outside FORTRAN mode the bottom is not the erosion floor
(give `InitialConditions(hardbottom_z)`).
"""
function PorousInput(x::Vector{Float64}, zp::Vector{Float64};
                     porosity::Float64=0.4, stone_diameter::Float64=0.02,
                     viscosity::Float64=1.0e-6, cstabn::Float64=NaN,
                     ztop::Union{Nothing,Vector{Float64}}=nothing)
    np = length(x)
    length(zp) == np || throw(DimensionMismatch("x and zp must have the same length"))
    ztop === nothing || length(ztop) == np || throw(DimensionMismatch("x and ztop must have the same length"))
    PorousInput(
        xpinp = reshape(copy(x), np, 1),
        zpinp = reshape(copy(zp), np, 1),
        npinp = [np],
        snp   = porosity,
        sdp   = stone_diameter,
        wnu   = viscosity,
        cstabn = cstabn,
        ztop  = ztop === nothing ? zeros(0, 0) : reshape(copy(ztop), np, 1),
    )
end

"""
    DikeErosionInput

Grassed-dike erosion parameters (IPROFL=2); arrays are (np_raw, nl), interpolated onto the grid.

- `deeb`, `deef`: wave-breaking / bed-friction dissipation efficiency
- `gdinp`: grass layer thickness (m)
- `grinp`: undamaged grass resistance (J/m²)
- `grdinp`: damaged grass resistance at layer base (J/m²)
"""
Base.@kwdef struct DikeErosionInput
    deeb::Float64 = 0.005
    deef::Float64 = 0.005
    gdinp::Matrix{Float64}  = zeros(0, 0)
    grinp::Matrix{Float64}  = zeros(0, 0)
    grdinp::Matrix{Float64} = zeros(0, 0)
end

"""
    ClayInput

Sand-over-clay erosion parameters (ICLAY=1): exposed clay erodes at `rclay · dsta`, `rclay = g / rcinp`.

- `deeb`, `deef`: wave-breaking / bed-friction dissipation efficiency
- `rcinp`: clay erosion-rate input, (np_raw, nl)
- `fcinp`: volumetric sand fraction in clay, (np_raw, nl); FCLAY = 1 - FCINP/(1-n), 0 ≤ fcinp ≤ 1-n
"""
Base.@kwdef struct ClayInput
    deeb::Float64 = 0.005
    deef::Float64 = 0.005
    rcinp::Matrix{Float64} = zeros(0, 0)
    fcinp::Matrix{Float64} = zeros(0, 0)
    xpinp::Matrix{Float64} = zeros(0, 0)
end

"""
    VegetationInput

Stem geometry of the vegetation the waves dissipate on (IVEG > 0).

- `vegcd`: drag coefficient C_D for the wave orbital flow (-)
- `vegcdm`: drag coefficient C_dm for the wave-averaged flow (IVEG=3)
- `vegn`: stem density (stems/m²); `vegb`: stem width (m); `vegd`: height above bed (m); each (nn, nl)
- `vegh`: canopy height above the bed (m); required, normally equal to `vegd`
- `vegrd`: root depth below the bed (m); `vegrh`: root depth of the uprooting check (m; defaults to `vegrd`)
- `vegfb`: set at construction: vegcd·vegn·vegb/FBINP (cshore.f VEGFB)
- `uproot`: whether erosion down to the root base uproots the stand (IVEG 1/3, movable bed)
- `freqmin`, `freqmax`, `freqnum`: per BC record, JONSWAP band (rad/s) and bin count for IDISS=2
- `spec_omega`, `spec_se`, `spec_k`: measured spectrum for IDISS=3 (angular frequency, spectral density, wavenumber)
"""
Base.@kwdef struct VegetationInput
    vegcd::Float64 = 1.0
    vegcdm::Float64 = 1.0
    vegn::Matrix{Float64}   = zeros(0, 0)
    vegb::Matrix{Float64}   = zeros(0, 0)
    vegd::Matrix{Float64}   = zeros(0, 0)
    vegh::Matrix{Float64}   = zeros(0, 0)
    vegrd::Matrix{Float64}  = zeros(0, 0)
    vegrh::Matrix{Float64}  = zeros(0, 0)
    vegfb::Matrix{Float64}  = zeros(0, 0)
    freqmin::Vector{Float64} = Float64[]
    freqmax::Vector{Float64} = Float64[]
    freqnum::Vector{Float64} = Float64[]
    spec_omega::Vector{Float64} = Float64[]
    spec_se::Vector{Float64}    = Float64[]
    spec_k::Vector{Float64}     = Float64[]
    source::Any                 = nothing
    rowidx_vegn::Matrix{Float64} = zeros(0, 0)
    rowidx_vegb::Matrix{Float64} = zeros(0, 0)
    rowidx_vegd::Matrix{Float64} = zeros(0, 0)
    uproot::Bool = true
end

"""
    SwashConfig

Parameters of the swash-zone model (`wetdry!`) and overtopping flux. `awd`, `ewd`, `cwd`, `aqwd`, `bwd`,
`agwd`, `auwd` and `wpm` left at 0 are computed in `wetdry!`; `rcrest` empty = crest taken from the profile.
"""
Base.@kwdef struct SwashConfig
    rwh::Float64    = 0.0
    rcrest::Vector{Float64} = Float64[]
    diketoe::Float64 = 0.0
    awd::Float64 = 0.0; wdn::Float64 = 0.0; ewd::Float64 = 0.0; cwd::Float64 = 0.0
    aqwd::Float64 = 0.0; bwd::Float64 = 0.0; agwd::Float64 = 0.0; auwd::Float64 = 0.0
    wpm::Float64 = 0.0
end

"""
    FaceReflectConfig(; kr_max=0.95, slope_thresh=0.5, n_influence=5, coef=0.1)

Wave reflection at steep faces: where the dry face slope exceeds `slope_thresh`, the sediment face fluxes within
`n_influence` faces of the wall are scaled by (1 − Kr²), Kr = min(coef·ξ², kr_max), ξ = tanβ_face / sqrt(Hrms/L0)
(Battjes 1974).
"""
Base.@kwdef struct FaceReflectConfig
    kr_max::Float64       = 0.95
    slope_thresh::Float64 = 0.5
    n_influence::Int      = 5
    coef::Float64         = 0.1
end


"""
    GroundwaterConfig

Beach groundwater (1D nonlinear Boussinesq) and the surface moisture (Van Genuchten) read by the aeolian threshold.

- `K`: hydraulic conductivity (m/s); `ne`: drainable porosity (-); `D`: aquifer thickness below datum (m)
- `vg_alpha` (1/m), `vg_n` (-), `theta_res`, `theta_sat`: Van Genuchten retention (Carsel & Parrish 1988 medium-sand defaults)
- `infiltration_rate`: `nothing` = `wpm` from `wetdry!` with `infilt=1`, no swash source otherwise; a value overrides both
- `rainfall_rate` (m/s): `nothing`, a constant, or one value per BC time
- `rainfall_wet_theta`: surface moisture during rain (scalar or series); defaults to `theta_sat`
- `gw_eta_landward`: fixed water-table elevation (m) at the landward boundary; `NaN` = no flux
- `dt_gw`: Boussinesq sub-step (s); must satisfy `dt ≤ nₑ dx² / (2 K D)`
"""
Base.@kwdef struct GroundwaterConfig
    K::Float64          = 1e-3
    ne::Float64         = 0.30
    D::Float64          = 3.0
    vg_alpha::Float64   = 14.5
    vg_n::Float64       = 2.68
    theta_res::Float64  = 0.045
    theta_sat::Float64  = 0.38
    infiltration_rate::Union{Nothing,Float64} = nothing
    rainfall_rate::Union{Nothing,Float64,Vector{Float64}} = nothing
    rainfall_wet_theta::Union{Nothing,Float64,Vector{Float64}} = nothing
    gw_eta_landward::Float64 = NaN
    dt_gw::Float64      = 30.0
end

"""
    WaveNonlinearityConfig(; enabled = false, closure = :ruessink, skewness = 1.0, asymmetry = 0.0)

Wave shape (skewness Sk, asymmetry As; Ruessink et al. 2012) and its effect on bedload, which gains
`(skewness·Sk − asymmetry·As)` times its own magnitude (As < 0, a forward-leaning wave, is onshore).
`enabled = false` leaves Sk = As = 0.
"""
Base.@kwdef struct WaveNonlinearityConfig
    enabled::Bool      = false
    closure::Symbol    = :ruessink
    skewness::Float64  = 1.0
    asymmetry::Float64 = 0.0
end

"""
    ThermalConfig

Parameters of the 1D thermal permafrost model.
"""
Base.@kwdef struct ThermalConfig
    nz::Int           = 30
    dz::Float64       = 0.1
    k_frozen::Float64 = 1.5
    k_thawed::Float64 = 0.8
    C_frozen::Float64 = 1.8e6
    C_thawed::Float64 = 3.0e6
    L::Float64        = 3.34e8
    moisture::Float64 = 0.35
    T_init::Float64   = -5.0
    T_lower::Float64  = -5.0
    alt_lateral_max::Float64 = 1.0
    cfl_safety::Float64 = 0.4
    z_bottom::Float64 = -Inf
    T_init_profile::Vector{Tuple{Float64,Float64}} = Tuple{Float64,Float64}[]
    R_insulation::Vector{Float64} = Float64[]
    Q_thermosyphon::Vector{Float64} = Float64[]
end

"""
Hillslope diffusion (creep): D = D_base × [1 + (tan(S)/tan(S_c))^n × f_c]. With a thermal state, cells whose
active layer is below `SlopeRelaxationConfig.min_thaw` are blocked (face flux uses min(D_left, D_right)).
"""
struct DiffusionConfig
    D_base::Float64
    critical_angle_deg::Float64
    slope_exponent::Float64
    critical_factor::Float64
    max_diffusivity::Float64
    wet_critical_angle_deg::Float64
    wet_d_base::Float64
    wet_max_diffusivity::Float64
    swash_buffer_cells::Int
    swash_pwet_min::Float64
    wet_pwet_scaling::Bool
    wet_pwet_scale_floor::Float64
end

function DiffusionConfig(; D_base = 0.01,
                         critical_angle_deg = rad2deg(0.7),
                         slope_exponent = 2.0,
                         critical_factor = 10.0,
                         max_diffusivity = 1000.0,
                         wet_critical_angle_deg = NaN,
                         wet_d_base = NaN,
                         wet_max_diffusivity = NaN,
                         swash_buffer_cells = 0,
                         swash_pwet_min = 0.01,
                         wet_pwet_scaling = false,
                         wet_pwet_scale_floor = 0.05,
                         critical_slope = nothing, wet_critical_slope = nothing, swash_pwet_max = nothing)
    for (old, new, v) in (("critical_slope", "critical_angle_deg", critical_slope),
                          ("wet_critical_slope", "wet_critical_angle_deg", wet_critical_slope))
        v === nothing || throw(ArgumentError(
            "DiffusionConfig: `$old` (radians) was replaced by `$new` (degrees) on 2026-11-02 -- " *
            "use $new = $(round(rad2deg(Float64(v)), digits = 4)) for the value $v rad"))
    end
    swash_pwet_max === nothing || throw(ArgumentError(
        "DiffusionConfig: `swash_pwet_max` was removed on 2026-12-11 (it was never read) -- drop it"))
    return DiffusionConfig(D_base, critical_angle_deg, slope_exponent, critical_factor, max_diffusivity, wet_critical_angle_deg, wet_d_base, wet_max_diffusivity, swash_buffer_cells, swash_pwet_min, wet_pwet_scaling, wet_pwet_scale_floor)
end

"""
Gravity-driven relaxation of over-steep slopes. Underwater faces fail at `SedimentConfig.tanphi`; faces with a
cell in the air at `tanphi_dry` (those the waves wash over at `min(tanphi, tanphi_dry)` with `wet_face_repose`).
`creep`: slow hillslope diffusion, once per BC window. `min_thaw`: thaw gate of failure and creep in thermal runs.
"""
Base.@kwdef struct SlopeRelaxationConfig
    underwater::Bool = true
    tanphi_dry::Float64 = 0.5
    wet_face_repose::Bool = true
    min_thaw::Float64 = 0.01
    creep::Union{Nothing,DiffusionConfig} = nothing
end

"""
    SnowConfig

Snow insulation: degree-day accumulation and melt capped at `max_depth`, adding the surface thermal resistance
`depth / k_snow`. A prescribed `snow_depth` series in the forcing replaces the degree-day depth (and its cap).
"""
Base.@kwdef struct SnowConfig
    k_snow::Float64      = 0.15
    max_depth::Float64   = 0.3
    accum_rate::Float64  = 0.002
    melt_rate::Float64   = 0.005
end

"""
    ThermalBoundaryTimeSeries

Surface thermal forcing: `time` (s, same clock as `BoundaryTimeSeries.timebc`), `T_air` (°C, exposed nodes),
`T_water` (°C, submerged nodes), optional `snow_depth` (m).
"""
Base.@kwdef struct ThermalBoundaryTimeSeries
    time::Vector{Float64}
    T_air::Vector{Float64}
    T_water::Vector{Float64}
    snow_depth::Vector{Float64} = Float64[]
end

"""
    TidalInput

Tidal forcing for ITIDE=1.

- `time` (s): must span the wave BC time range
- `detady` (-): alongshore water-surface gradient
- `dswldt` (m/s): rate of change of the still-water level (ILAB=0 only); empty = from the SWL series
"""
Base.@kwdef struct TidalInput
    time::Vector{Float64}
    detady::Vector{Float64}
    dswldt::Vector{Float64} = Float64[]
end

"""
    CurrentInput

Imposed alongshore current for ICURRENT=1: `vbc` (m/s, positive in +y) at the offshore boundary on `time` (s).
The model back-calculates the alongshore gradient `DETADY` that produces it (`gby_from_vsigt`).
"""
Base.@kwdef struct CurrentInput
    time::Vector{Float64}
    vbc::Vector{Float64}
end

"""
Aeolian vegetation-capture model: `ContourVegetation`, `DensityVegetation` or `MultiSpeciesVegetation`.
"""
abstract type AeolianVegetationModel end

"""
    ContourVegetation(z_contour=NaN; decay_length=0.0)

Capture above the elevation `z_contour` (m; `NaN` = no capture). `decay_length` (m): 0 = all flux deposits in
the first capture cell; > 0 = `η = 1 - exp(-(z - z_contour)/decay_length)`.
"""
Base.@kwdef struct ContourVegetation <: AeolianVegetationModel
    z_contour::Float64 = NaN
    decay_length::Float64 = 0.0
end

"""
    DensityVegetation(; vegrho, alpha=1.0, ...)

Capture efficiency `η = 1 - exp(-α · ρ_veg)` from the fractional cover.

- `vegrho`: initial cover in [0, 1], one value per bathymetry input point or per grid node
- `alpha`: steepness of the capture efficiency
- `dynamics_enabled`: the cover evolves as dρ/dt = (ρ_eq - ρ)/τ_growth − max(0, dz_aeolian/dt)·k_burial
- `vegrho_eq`: equilibrium cover
- `tau_growth`: regrowth time constant (s)
- `k_burial`: burial sensitivity (per metre of bed-elevation gain)
"""
Base.@kwdef struct DensityVegetation <: AeolianVegetationModel
    vegrho::Vector{Float64}
    alpha::Float64 = 1.0
    dynamics_enabled::Bool = false
    vegrho_eq::Vector{Float64} = Float64[]
    tau_growth::Float64 = 31536000.0
    k_burial::Float64 = 1.0
    source::Union{Nothing,DensityVegetation} = nothing
end

"""
    VegetationSpecies(name; biomass_eq, ...)

Per-species parameters of `MultiSpeciesVegetation`; cover is `1 − exp(−c · B / B_eq)`.

- `biomass_eq`: equilibrium biomass (kg/m²)
- `canopy_h_at_eq`: canopy height (m) at equilibrium biomass
- `alpha`: capture-efficiency steepness
- `cover_per_biomass`: coefficient `c` of the cover law
- `tau_growth`: biomass-recovery time constant (s)
- `k_burial`: burial sensitivity per metre of bed-elevation gain
- `frontal_area_factor`: multiplier on the species' share of the capture term
"""
Base.@kwdef struct VegetationSpecies
    name::String
    biomass_eq::Float64
    canopy_h_at_eq::Float64
    alpha::Float64 = 4.0
    cover_per_biomass::Float64 = 4.0
    tau_growth::Float64 = 31536000.0
    k_burial::Float64 = 1.0
    frontal_area_factor::Float64 = 1.0
end

"""
    species_dune_grass(; kwargs...) -> VegetationSpecies

Preset: coastal pioneer dune grass.
"""
species_dune_grass(; kwargs...) = VegetationSpecies(;
    name = "dune_grass",
    biomass_eq = 0.5, canopy_h_at_eq = 0.4,
    alpha = 4.0, cover_per_biomass = 4.0,
    tau_growth = 1.0 * 365 * 86400.0,
    k_burial = 1.0,
    frontal_area_factor = 1.0,
    kwargs...)

"""
    species_shrub(; kwargs...) -> VegetationSpecies

Preset: back-dune shrub.
"""
species_shrub(; kwargs...) = VegetationSpecies(;
    name = "shrub",
    biomass_eq = 3.0, canopy_h_at_eq = 1.2,
    alpha = 6.0, cover_per_biomass = 2.0,
    tau_growth = 5.0 * 365 * 86400.0,
    k_burial = 0.5,
    frontal_area_factor = 1.5,
    kwargs...)

"""
    species_forb(; kwargs...) -> VegetationSpecies

Preset: short-lived forbs.
"""
species_forb(; kwargs...) = VegetationSpecies(;
    name = "forb",
    biomass_eq = 0.2, canopy_h_at_eq = 0.15,
    alpha = 2.0, cover_per_biomass = 3.0,
    tau_growth = 0.5 * 365 * 86400.0,
    k_burial = 5.0,
    frontal_area_factor = 0.8,
    kwargs...)

"""
    MultiSpeciesVegetation(; species, biomass, biomass_eq, dynamics_enabled=false)

Per-species biomass (kg/m²). Capture: `η = 1 − exp(−Σ_s f_s · α_s · cover_s)`, `cover_s = 1 − exp(−c_s · B_s / B_eq,s)`.
With `dynamics_enabled`: dB_s/dt = (B_eq,s − B_s)/τ_growth,s − max(0, dz_aeolian/dt)·k_burial,s.
"""
Base.@kwdef struct MultiSpeciesVegetation <: AeolianVegetationModel
    species::Vector{VegetationSpecies}
    biomass::Matrix{Float64}
    biomass_eq::Matrix{Float64}
    dynamics_enabled::Bool = false
    source::Union{Nothing,MultiSpeciesVegetation} = nothing
end

"""
    AeolianConfig(; vegetation, kwargs...)

Aeolian transport settings (IAEOLIAN=1).

- `vegetation`: the capture model
- `Ck`: Kawamura (1951) coefficient (-)
- `z_meas`: anemometer height of the wind series (m)
- `karman`: von Kármán constant
- `z0_factor`: `z0 = z0_factor · D50`
- `rho_air`: air density (kg/m³)
- `moisture`: surface moisture content (0..1); threshold × `√(1 + 1.87·M)`
- `dry_time`: time (s) over which M decays from `moisture` to `moisture_dry` above the runup line; 0 = static
- `moisture_dry`: moisture content of fully dry cells
- `iuth_sheltering`: Raupach (1993) sheltering by coarser fractions, threshold × `√(1 + m·σ·λ)`
- `iuth_bedslope`: Dyer (1986) bed-slope threshold; `tan φ_r` is `SedimentConfig.tanphi`
- `sheltering_msigma`: Raupach `m·σ`
- `fetch_critical_a`, `fetch_critical_b`: Delgado-Fernández (2011) `Fc = a·u_w + b`; below `Fc` the flux is × `sin(π·F/2Fc)`
- `runup_buffer`: elevation offset (m) above the runup node, the seaward edge of the dry beach
- `saturation_length`: L_sat (m) in `Q = Q_cap · (1 - exp(-x_active/L_sat))`
- `dune_decay_length`: length scale L (m) of the dune-toe deposit
- `deposition_shape`: `:exponential`, `:triangular` (peak at L/3), `:right_triangle` (peak at the seaward edge)
  or `:gaussian` (the triangle smoothed)
- `gaussian_smooth_sigma`: Gaussian standard deviation (m) of `:gaussian`; > 0
- `veg_deposition_center`: offset (m, ≥ 0) of the start of deposition from the contour
- `dt_aeolian_max`: sub-step cap (s); `Inf` = one step per window
"""
Base.@kwdef struct AeolianConfig
    vegetation::AeolianVegetationModel = ContourVegetation()
    Ck::Float64 = 1.8
    z_meas::Float64 = 10.0
    karman::Float64 = 0.4
    z0_factor::Float64 = 2.0 / 30.0
    rho_air::Float64 = 1.225
    moisture::Float64 = 0.0
    dry_time::Float64 = 0.0
    moisture_dry::Float64 = 0.0
    iuth_sheltering::Bool = false
    iuth_bedslope::Bool = false
    sheltering_msigma::Float64 = 1.0
    fetch_critical_a::Float64 = 4.38
    fetch_critical_b::Float64 = -8.23
    runup_buffer::Float64 = 0.0
    saturation_length::Float64 = 5.0
    dune_decay_length::Float64 = 5.0
    deposition_shape::Symbol = :exponential
    gaussian_smooth_sigma::Float64 = 2.0
    veg_deposition_center::Float64 = 0.0
    dt_aeolian_max::Float64 = Inf
end

"""
    WindShearConfig(; ...)

Wind flow over topography (`IWINDSHEAR=1`): Kroy-Sauermann-Herrmann (2002) shear-stress perturbation.

- `kroy_alpha`: overall amplitude
- `kroy_beta`: local-slope weight
- `tau_clamp_floor`: minimum `τ/τ₀`
- `mask_bathymetry`: pass `max(zb, swl)` to the shear solver
- `lee_slope`: recirculation-bubble slope; `τ` = 0 under a plane at this slope from each brink
- `min_brink_drop`: minimum bed drop (m) of a brink
- `tau_smooth_sigma`: Gaussian smoothing (m) of τ/τ₀; 0 = off
- `shear_method`: `:duna_kroy` (fixed α, β) or `:aeolis_kroy` (α, β from `aeolis_length_scale` and `z0`)
- `aeolis_length_scale`: feature half-length L (m) of `:aeolis_kroy`
- `kroy_solver`: `:direct` (O(N²) convolution) or `:fft`
"""
Base.@kwdef struct WindShearConfig
    kroy_alpha::Float64 = 3.0
    kroy_beta::Float64 = 0.2
    tau_clamp_floor::Float64 = 0.1
    mask_bathymetry::Bool = true
    lee_slope::Float64 = 0.4
    min_brink_drop::Float64 = 0.0
    tau_smooth_sigma::Float64 = 0.0
    shear_method::Symbol = :duna_kroy
    aeolis_length_scale::Float64 = 20.0
    kroy_solver::Symbol = :direct
end

include("config_categories.jl")

"""
    CshoreConfig

Top-level immutable configuration, assembled by `_construct`. `fortran_meta` holds what cshore.f echoes to ODOC
but the settings do not keep (the infile's comment lines, hard-bottom points, CSTABN, wind record count);
`read_infile` fills it and the cshore.f-format writer reads it when `run_simulation!` gets no `fortran_meta`.
"""
Base.@kwdef struct CshoreConfig
    grid::GridConfig
    boundary::BoundaryTimeSeries
    bathymetry::BathyInput
    swash::SwashConfig = SwashConfig()
    user::UserConfig
    fortran_meta::Dict{Symbol,Any} = Dict{Symbol,Any}()
    _nl::WaveNonlinearityConfig = WaveNonlinearityConfig()
    CshoreConfig(args...) = new(args[1:end-1]..., _resolve_nonlinearity(args[5]))
end

"""
    nonlinearity(config::CshoreConfig) -> WaveNonlinearityConfig

The effective wave-nonlinearity configuration: `Hydrodynamics.nonlinearity`
when set, otherwise an off configuration.
"""
nonlinearity(config::CshoreConfig) = getfield(config, :_nl)

function _validate_nonlinearity(c::CshoreConfig)
    nl = nonlinearity(c)
    nl.closure === :ruessink || throw(ArgumentError(
        "wave_nonlinearity.closure must be :ruessink (Ruessink et al. 2012, the only wave-shape closure; " *
        "the other closures were removed); got :$(nl.closure)"))
    return nothing
end

_resolve_nonlinearity(u::UserConfig) =
    u.hydro.nonlinearity === nothing ? WaveNonlinearityConfig() : u.hydro.nonlinearity

"""
    _check_one_porosity(u::UserConfig)

The extended bed model (finite-volume Exner, per-fraction columns, aeolian kernel) uses one porosity:
`SedimentConfig.sporo1` must equal `1 - BedComposition.porosity`, else `ArgumentError`.
"""
function _check_one_porosity(u::UserConfig)
    ((is_morphodynamic(u) && u.solver.exner !== :fortran_change) || has_aeolian(u)) || return nothing
    p_sed = 1.0 - sediment(u).sporo1; p_bed = u.initial.composition.porosity
    isapprox(p_sed, p_bed; atol = 1e-12) || throw(ArgumentError(
        "two porosities given: SedimentConfig.sporo1 = $(sediment(u).sporo1) (porosity $p_sed) and " *
        "BedComposition.porosity = $p_bed. The bed model uses one porosity: set sporo1 = 1 - porosity " *
        "(.cshore: porosity in [sediment] or [multifraction], the same value if in both)"))
    return nothing
end

"""
    _reject_veg_dynamics(u::UserConfig)

`Vegetation.dynamics` (.cshore / infile `iveg_dynamics`) has no effect: `true` is an `ArgumentError`.
"""
_reject_veg_dynamics(u::UserConfig) = (u.vegetation !== nothing && u.vegetation.dynamics) && _veg_dynamics_error()

_veg_dynamics_error() = throw(ArgumentError(
    "Vegetation.dynamics (iveg_dynamics = 1) has no effect and is refused: dynamic aeolian cover is " *
    "DensityVegetation / MultiSpeciesVegetation(dynamics_enabled = true) in Vegetation.cover"))

function validate(c::CshoreConfig)
    c.user.solver.swash_start_gap >= 0 || throw(ArgumentError("Solver.swash_start_gap must be ≥ 0 (nodes), got $(c.user.solver.swash_start_gap)"))
    if c.user.solver.exner === :fortran_change
        length(c.user.initial.composition.grain_sizes) == 1 ||
            throw(ArgumentError("Solver.exner = :fortran_change ports single-fraction CHANGE; use one grain size"))
        is_telescoping(c.grid) && throw(ArgumentError("Solver.exner = :fortran_change needs a uniform grid (FORTRAN DX)"))
    elseif c.user.solver.exner !== :finite_volume
        throw(ArgumentError("Solver.exner must be :finite_volume or :fortran_change, got $(c.user.solver.exner)"))
    end
    validate(multifraction(c.user))
    c.user.mode === :extended && _check_one_porosity(c.user)
    c.grid.dx > 0 || throw(ArgumentError("dx must be > 0"))
    let st = c.user.structures
        if st !== nothing && st.wire_mesh !== nothing
            length(st.wire_mesh) == c.bathymetry.nbinp[1] || throw(ArgumentError(
                "Structures.wire_mesh needs one flag per bathymetry input point ($(c.bathymetry.nbinp[1])); got $(length(st.wire_mesh))"))
        end
        if st !== nothing && st.stone_on_sand
            st.porous !== nothing || throw(ArgumentError(
                "Structures.stone_on_sand needs Structures.porous (zpinp = the sand surface beneath the stone)"))
            c.user.solver.exner === :fortran_change || throw(ArgumentError(
                "Structures.stone_on_sand (cshore.f ISTSAN) is ported with cshore.f's CHANGE: use the " *
                "default mode (mode = :cshore_f), or set Solver exner = :fortran_change"))
        end
    end
    c.user.bed.transport.hiding_method in (:egiazaroff, :wilcock_crowe) || throw(ArgumentError(
        "TransportOptions.hiding_method must be :egiazaroff or :wilcock_crowe, got $(c.user.bed.transport.hiding_method)"))
    c.user.bed.transport.igmild in (:off, :fortran, :on) || throw(ArgumentError(
        "TransportOptions.igmild must be :off, :fortran or :on, got $(c.user.bed.transport.igmild)"))
    c.user.bed.washload_d >= 0.0 || throw(ArgumentError("Bed.washload_d must be ≥ 0"))
    (c.user.bed.washload_d > 0.0 && c.grid.nl > 1) && throw(ArgumentError(
        "Bed.washload_d is single-line only (multi-line budgets do not book washload)"))
    c.user.bed.friction_model in (:constant, :swart) || throw(ArgumentError(
        "Bed.friction_model must be :constant or :swart, got $(c.user.bed.friction_model)"))
    (c.user.bed.friction_model === :swart && c.user.bed.friction_regime) && throw(ArgumentError(
        "Bed.friction_model = :swart and friction_regime = true both set the friction; choose one"))
    c.user.numerics.mass_budget_check in (:error, :warn, :off) || throw(ArgumentError(
        "mass_budget_check must be :error, :warn or :off, got $(c.user.numerics.mass_budget_check)"))
    c.user.bed.seaward_sediment in (:closed, :open, :outflow) || throw(ArgumentError(
        "seaward_sediment must be :closed, :open or :outflow, got $(c.user.bed.seaward_sediment)"))
    c.user.bed.landward_sediment in (:closed, :open) || throw(ArgumentError(
        "landward_sediment must be :closed or :open, got $(c.user.bed.landward_sediment)"))
    if is_telescoping(c.grid)
        g = c.grid
        g.dx_fine < g.dx || throw(ArgumentError(
            "grid.dx_fine ($(g.dx_fine)) must be < grid.dx ($(g.dx)) — dx is the coarse/background spacing"))
        (isfinite(g.refine_x0) && isfinite(g.refine_x1)) || throw(ArgumentError(
            "telescoping grid (dx_fine > 0) requires finite refine_x0 and refine_x1"))
        g.refine_x0 < g.refine_x1 || throw(ArgumentError(
            "grid.refine_x0 ($(g.refine_x0)) must be < grid.refine_x1 ($(g.refine_x1))"))
        g.transition_length >= 0.0 || throw(ArgumentError(
            "grid.transition_length must be ≥ 0"))
        c.grid.nl == 1 || throw(ArgumentError(
            "telescoping grid (dx_fine > 0) supports a single cross-shore line only (iline=1)"))
        c.user.initial.smooth_bottom && throw(ArgumentError(
            "InitialConditions.smooth_bottom (FORTRAN BOTTOM) smooths in node-index space and needs a uniform grid"))
        c.user.solver.smoothing_operator === :fortran_boxcar && throw(ArgumentError(
            "Solver.smoothing_operator = :fortran_boxcar (FORTRAN SMOOTH) works in node-index space and needs a uniform grid"))
    end
    c.grid.nl == size(c.bathymetry.xbinp, 2) ||
        throw(ArgumentError("iline mismatch with bathymetry.xbinp columns"))

    Int(has_porous(c.user)) in (0, 1) || throw(ArgumentError(
        "iperm must be 0 or 1 (got $(Int(has_porous(c.user))))"))
    if has_porous(c.user)
        porous(c.user) !== nothing || @warn "iperm=1 but no PorousInput provided — using default parameters (porosity=0.4, Dn50=0.02m). Pass porous= or porous_z= to configure for control."
    end
    if porous(c.user) !== nothing && !has_porous(c.user)
        @warn "PorousInput provided but iperm=0 — porous flow will NOT be computed. Set iperm=1 in OptionFlags to activate."
    end
    veg_mode(c.user) in (0, 1, 2, 3) || throw(ArgumentError(
        "iveg must be 0, 1, 2, or 3 (got $(veg_mode(c.user)))"))
    if veg_mode(c.user) > 0
        veg_drag(c.user) !== nothing || throw(ArgumentError(
            "iveg=$(veg_mode(c.user)) requires a VegetationInput — pass Vegetation(drag = ...) to configure"))
        vmode = veg_mode(c.user); vgi = veg_drag(c.user)
        if vmode in (1, 2) && (c.user.hydro.dissipation != 0 || something(c.user.hydro.fv, 0) != 0)
            @warn "Vegetation mode $vmode: Hydrodynamics.dissipation ($(c.user.hydro.dissipation)) and fv " *
                  "($(c.user.hydro.fv)) apply to mode 3 only and are ignored"
        end
        tracked = vmode == 1 || (vmode == 3 && !c.user.solver.fortran_numerics)
        if tracked && is_morphodynamic(c.user) && vgi.uproot && size(vgi.vegn, 1) > 0
            rh = size(vgi.vegrh, 1) > 0 ? vgi.vegrh : vgi.vegrd
            nz = count(j -> vgi.vegn[j, 1] > 0.0 && (size(rh, 1) < j || rh[j, 1] <= 0.0), 1:size(vgi.vegn, 1))
            nz > 0 && @warn "Vegetation: $nz vegetated node(s) have zero root depth (vegrd/vegrh) with uprooting " *
                            "on: the first millimetre of erosion uproots them. Give a root depth or " *
                            "VegetationInput(uproot = false)"
        end
        if veg_mode(c.user) == 3
            idiss = c.user.hydro.dissipation
            idiss in 0:3 || throw(ArgumentError("iveg=3: idiss must be 0-3, got $idiss"))
            veg_fv(c.user) in 0:3 || throw(ArgumentError("iveg=3: ifv must be 0-3, got $(c.user.hydro.fv)"))
            vg = veg_drag(c.user)
            if idiss == 2
                nt = length(c.boundary.timebc)
                (length(vg.freqmin) == nt && length(vg.freqmax) == nt && length(vg.freqnum) == nt) ||
                    throw(ArgumentError("iveg=3 with idiss=2 (JONSWAP) needs VegetationInput.freqmin/freqmax/freqnum, one value per BC record ($nt)"))
                all(>=(1), round.(Int, vg.freqnum)) || throw(ArgumentError("idiss=2: freqnum must be ≥ 1"))
            elseif idiss == 3
                length(vg.spec_omega) == length(vg.spec_se) == length(vg.spec_k) || throw(ArgumentError(
                    "iveg=3 with idiss=3: spec_omega, spec_se and spec_k must have equal length"))
            end
        end
    end
    if c.user.hydro.transmission
        c.user.solver.swash_zone || throw(ArgumentError(
            "Hydrodynamics.transmission (IWTRAN=1) needs the swash zone (swash_zone = true)"))
        st_t = c.user.structures === nothing ? Structures() : c.user.structures
        st_t.landward_swl_mode in (0, 1, 2) || throw(ArgumentError(
            "Structures.landward_swl_mode must be 0, 1 or 2, got $(st_t.landward_swl_mode)"))
        if st_t.landward_swl_mode == 1
            nw = length(c.user.forcing.time) - (c.user.forcing.lab_units ? 0 : 1)
            (st_t.landward_swl !== nothing && length(st_t.landward_swl) >= nw) || throw(ArgumentError(
                "Structures.landward_swl_mode = 1 needs `landward_swl` with one value per BC window ($nw)"))
        end
    end
    Int(c.user.hydro.roller) in (0, 1) || throw(ArgumentError(
        "iroll must be 0 or 1 (got $(Int(c.user.hydro.roller)))"))
    Int(c.user.hydro.wave_current) in (0, 1) || throw(ArgumentError(
        "iwcint must be 0 or 1 (got $(Int(c.user.hydro.wave_current)))"))
    Int(c.user.hydro.alongshore) in (0, 1) || throw(ArgumentError(
        "iwcint_along must be 0 or 1 (got $(Int(c.user.hydro.alongshore)))"))
    if c.user.hydro.alongshore
        c.user.hydro.wave_current || throw(ArgumentError(
            "iwcint_along=1 requires iwcint=1 (cross-shore WCI must be enabled too)"))
        c.user.hydro.angle || @warn(
            "iwcint_along=1 has no effect with iangle=0 (no oblique-wave projection of the alongshore current onto the wave-propagation direction)")
    end
    c.user.bed.slopes.min_thaw >= 0.0 || throw(ArgumentError(
        "slopes.min_thaw must be >= 0; got $(c.user.bed.slopes.min_thaw)"))
    c.user.bed.slopes.tanphi_dry >= 0.0 || throw(ArgumentError(
        "slopes.tanphi_dry must be >= 0 (0 = dry failure off); got $(c.user.bed.slopes.tanphi_dry)"))
    _validate_nonlinearity(c)
    c.user.hydro.breaking_fraction in (:battjes_janssen, :baldock) || throw(ArgumentError(
        "breaking_fraction must be :battjes_janssen or :baldock, got $(c.user.hydro.breaking_fraction)"))
    0.0 ≤ c.user.hydro.breaking.delay ≤ 1.0 || throw(ArgumentError(
        "breaker_delay must be in [0.0, 1.0], got $(c.user.hydro.breaking.delay)"))
    Int(has_infiltration(c.user)) in (0, 1) || throw(ArgumentError(
        "infilt must be 0 or 1 (got $(Int(has_infiltration(c.user))))"))
    if has_infiltration(c.user)
        !has_porous(c.user) || throw(ArgumentError(
            "infilt=1 requires iperm=0 (infiltration and porous layer are mutually exclusive)"))
        c.user.solver.swash_zone || throw(ArgumentError(
            "infilt=1 needs the swash zone (Solver.swash_zone = true; infiltration uses the overtopping flux qo)"))
    end
    if groundwater_model(c.user) !== nothing
        gw = groundwater_model(c.user)
        gw.K  > 0 || throw(ArgumentError("groundwater.K must be > 0"))
        gw.ne > 0 || throw(ArgumentError("groundwater.ne must be > 0"))
        gw.D  > 0 || throw(ArgumentError("groundwater.D must be > 0"))
        (0.0 < gw.theta_res < gw.theta_sat <= 1.0) ||
            throw(ArgumentError("groundwater: require 0 < theta_res < theta_sat ≤ 1"))
        gw.vg_n > 1.0 || throw(ArgumentError("groundwater.vg_n must be > 1"))
        gw.dt_gw > 0  || throw(ArgumentError("groundwater.dt_gw must be > 0"))
        if gw.infiltration_rate !== nothing && has_infiltration(c.user)
            @warn "groundwater.infiltration_rate is set explicitly while infilt=1. " *
                  "This may break mass conservation with the INFILT swash drain — the " *
                  "swash drains at wpm but the aquifer recharges at infiltration_rate. " *
                  "Leave infiltration_rate=nothing to auto-derive from wpm."
        end
        if gw.infiltration_rate !== nothing && gw.infiltration_rate < 0
            throw(ArgumentError("groundwater.infiltration_rate must be ≥ 0"))
        end
        if gw.rainfall_rate !== nothing
            nbc = length(c.user.forcing.time)
            if gw.rainfall_rate isa Float64
                gw.rainfall_rate < 0 &&
                    throw(ArgumentError("groundwater.rainfall_rate must be ≥ 0 (m/s)"))
            else
                length(gw.rainfall_rate) == nbc ||
                    throw(ArgumentError("groundwater.rainfall_rate vector length " *
                        "($(length(gw.rainfall_rate))) must equal length(boundary.timebc) ($nbc)"))
                any(<(0), gw.rainfall_rate) &&
                    throw(ArgumentError("all groundwater.rainfall_rate values must be ≥ 0"))
            end
        end
        if gw.rainfall_wet_theta !== nothing
            nbc = length(c.user.forcing.time)
            _check_theta = (θ, tag) -> begin
                (gw.theta_res ≤ θ ≤ gw.theta_sat) ||
                    throw(ArgumentError("groundwater.rainfall_wet_theta $tag must be " *
                        "in [theta_res, theta_sat] = [$(gw.theta_res), $(gw.theta_sat)]"))
            end
            if gw.rainfall_wet_theta isa Float64
                _check_theta(gw.rainfall_wet_theta, "")
            else
                length(gw.rainfall_wet_theta) == nbc ||
                    throw(ArgumentError("groundwater.rainfall_wet_theta vector length " *
                        "($(length(gw.rainfall_wet_theta))) must equal length(boundary.timebc) ($nbc)"))
                for (i, θ) in enumerate(gw.rainfall_wet_theta)
                    _check_theta(θ, "[$i]")
                end
            end
        end
    end
    if has_infiltration(c.user)
        (is_morphodynamic(c.user) && !is_dike_mode(c.user)) || throw(ArgumentError(
            "infilt=1 requires iprofl=1 (morphodynamic mode)"))
    end

    profile_mode(c.user) in (0, 1, 2) || throw(ArgumentError(
        "iprofl must be 0, 1, or 2 (got $(profile_mode(c.user)))"))
    if is_dike_mode(c.user)
        dike(c.user) !== nothing || throw(ArgumentError(
            "iprofl=2 (dike erosion) requires a DikeErosionInput — pass Structures(dike = ...) to configure"))
        !has_clay(c.user) || throw(ArgumentError(
            "iprofl=2 is incompatible with iclay=1"))
    end
    if has_clay(c.user)
        c.user.bed.clay !== nothing || throw(ArgumentError(
            "iclay=1 requires a ClayInput — pass Bed(clay = ...) to configure"))
        !has_porous(c.user) || throw(ArgumentError(
            "iclay=1 requires iperm=0 (cannot combine with porous layer)"))
        (is_morphodynamic(c.user) && !is_dike_mode(c.user)) || throw(ArgumentError(
            "iclay=1 requires iprofl=1 (morphodynamic sand bed)"))
        enforces_floor(c.user) || throw(ArgumentError(
            "iclay=1 requires an enforced floor (sand-over-hardbottom framework)"))
    end
    if c.user.groundwater !== nothing && c.user.groundwater.ponding
        c.user.hydro.transmission && throw(ArgumentError("ponding (IPOND=1) and transmission (IWTRAN=1) are exclusive"))
        c.user.solver.swash_zone || throw(ArgumentError("ponding (IPOND=1) needs the swash zone (swash_zone = true)"))
    end
    if has_tide(c.user)
        c.user.forcing.tide !== nothing || throw(ArgumentError(
            "itide=1 requires a TidalInput — pass Forcing(tide = ...) to configure"))
        c.user.hydro.angle || @warn(
            "itide=1 has no longshore effect with iangle=0 (normal incidence)")
        lab_units(c.user) && @warn(
            "itide=1 with ilab=1 (lab mode) skips the QTIDE cross-shore term")
    end
    if has_aeolian(c.user)
        has_wind(c.user) || throw(ArgumentError(
            "Aeolian needs Forcing.wind (w10); in a .cshore file that is [options] iwind = 1 " *
            "with w10 or a wind_file in [boundary]"))
        (is_morphodynamic(c.user) && !is_dike_mode(c.user)) || @warn(
            "Aeolian on a $(is_dike_mode(c.user) ? "dike-erosion" : "fixed") bed: the bed will not evolve from the aeolian flux")
        aeolian_kernel(c.user).deposition_shape in (:exponential, :triangular, :right_triangle, :gaussian) ||
            throw(ArgumentError(
                "AeolianConfig.deposition_shape must be one of (:exponential, :triangular, :right_triangle, :gaussian); got :$(aeolian_kernel(c.user).deposition_shape)"))
        aeolian_kernel(c.user).deposition_shape == :gaussian && aeolian_kernel(c.user).gaussian_smooth_sigma > 0 ||
            aeolian_kernel(c.user).deposition_shape != :gaussian || throw(ArgumentError(
                "AeolianConfig.gaussian_smooth_sigma must be > 0 when deposition_shape=:gaussian"))
        aeolian_kernel(c.user).veg_deposition_center >= 0.0 || throw(ArgumentError(
            "AeolianConfig.veg_deposition_center must be >= 0 (got $(aeolian_kernel(c.user).veg_deposition_center)); negative offsets aren't supported yet"))
    end
    if has_windshear(c.user)
        windshear(c.user).shear_method in (:duna_kroy, :aeolis_kroy) || throw(ArgumentError(
            "WindShearConfig.shear_method must be :duna_kroy or :aeolis_kroy (got :$(windshear(c.user).shear_method))"))
        if windshear(c.user).shear_method == :aeolis_kroy
            windshear(c.user).aeolis_length_scale > 0 || throw(ArgumentError(
                "aeolis_length_scale must be > 0 when shear_method=:aeolis_kroy"))
        end
        windshear(c.user).kroy_solver in (:direct, :fft) || throw(ArgumentError(
            "WindShearConfig.kroy_solver must be :direct or :fft (got :$(windshear(c.user).kroy_solver))"))
        windshear(c.user).tau_smooth_sigma >= 0 || throw(ArgumentError(
            "tau_smooth_sigma must be ≥ 0 (got $(windshear(c.user).tau_smooth_sigma))"))
    end
    (c.user.aeolian !== nothing && c.user.aeolian.wave_coupling) && @warn(
        "Aeolian.wave_coupling (.cshore iwave_aeolian_coupling) has no effect: the swash already resets " *
        "the aeolian moisture clock up to the wet/dry node every window; nothing else is coupled.")
    (c.user.aeolian !== nothing && c.user.aeolian.threshold_extras) && @warn(
        "Aeolian.threshold_extras (.cshore iwind_threshold_extras) has no effect: the threshold modifiers are " *
        "AeolianConfig.iuth_sheltering and iuth_bedslope (.cshore [aeolian] keys).")
    _reject_veg_dynamics(c.user)
    Int(c.user.hydro.v_transport) in (0, 1) || throw(ArgumentError(
        "iv_transport must be 0 or 1 (got $(Int(c.user.hydro.v_transport)))"))
    c.user.bed.transport.formula === :soulsby_vanrijn && c.user.hydro.angle && !c.user.hydro.v_transport &&
        throw(ArgumentError("transport formula :soulsby_vanrijn with oblique waves needs Hydrodynamics(v_transport = true) " *
                            "(.cshore [options] iv_transport = 1); without it the oblique kernel is cshore.f's SEDTRA"))
    if c.user.hydro.v_transport
        if !c.user.hydro.angle && !has_current(c.user) &&
           c.user.bed.transport.formula !== :size_adaptive
            @warn("iv_transport=1 has no effect with iangle=0 and icurrent=0 " *
                  "for transport_formula=$(c.user.bed.transport.formula) " *
                  "(vmean is not solved without oblique waves or imposed current). " *
                  "Set iangle=1 for wave-driven currents, or icurrent=1 for imposed current.")
        end
    end
    if has_current(c.user)
        c.user.forcing.current !== nothing || throw(ArgumentError(
            "icurrent=1 requires a CurrentInput — pass current=CurrentInput(time=..., vbc=...)"))
        length(c.user.forcing.current.time) == length(c.user.forcing.current.vbc) || throw(ArgumentError(
            "current.time and current.vbc must have equal length"))
        length(c.user.forcing.current.time) >= 1 || throw(ArgumentError(
            "current.time must have at least 1 element"))
        if !c.user.hydro.angle
            @warn("icurrent=1 with iangle=0: imposed current will affect sediment " *
                  "transport (via vmean when iv_transport=1) but NOT the longshore " *
                  "momentum balance (Sxy radiation stress requires oblique waves). " *
                  "Set iangle=1 for full wave-driven current dynamics.")
        end
    end
    if c.user.forcing.current !== nothing && !has_current(c.user)
        @warn "CurrentInput provided but icurrent=0 — imposed alongshore current will NOT be applied. Set icurrent=1 in OptionFlags to activate."
    end
    c.user.bed.alongshore_gradient && c.grid.nl < 3 && throw(ArgumentError(
        "Bed.alongshore_gradient (IQYDY) needs at least three cross-shore lines (cshore.f reads IQYDY only for ILINE > 2)"))

    return nothing
end

const GRAV  = 9.81
const SQR2  = sqrt(2.0)
const SQR8  = sqrt(8.0)
const PI2   = 2π
const _FORTRAN_NUM = Ref(false)
@inline pif() = _FORTRAN_NUM[] ? 3.1415926 : Float64(π)
const SQRG1 = sqrt(GRAV)
const SQRG2 = GRAV * sqrt(GRAV)


"""
    smoothing_passes(L, dx_ref, n_fallback) -> Int

Number of 1-2-1 passes with Gaussian-equivalent σ = `L` (m):
n = 2(L/dx_ref)². `L ≤ 0` returns the explicit pass count `n_fallback`.
"""
function smoothing_passes(L::Float64, dx_ref::Float64, n_fallback::Int)
    L > 0.0 || return n_fallback
    n = max(1, round(Int, 2.0 * (L / dx_ref)^2))
    n > 1000 && @warn "smoothing length $(L) m at dx_ref=$(dx_ref) m → $(n) passes (slow)" maxlog=1
    return n
end

_iasym_code(nl) = nl.enabled ? 1 : 0

"""
    legacy_option_flags(c::CshoreConfig) -> OptionFlags

The cshore.f-style i-flags derived from the categories (for the `cfg.options`
read shim and the NetCDF provenance attributes).
"""
function legacy_option_flags(c::CshoreConfig)
    u = getfield(c, :user); h = u.hydro; f = u.forcing; ic = u.initial
    st = u.structures === nothing ? Structures() : u.structures
    gw = u.groundwater === nothing ? Groundwater() : u.groundwater
    OptionFlags(iprofl = profile_mode(u), iangle = Int(h.angle), iroll = Int(h.roller),
        iwind = Int(has_wind(u)), iperm = Int(has_porous(u)), iover = Int(c.user.solver.swash_zone),
        iwcint = Int(h.wave_current),
        isedav = (u.structures !== nothing && u.structures.wire_mesh !== nothing) ? 2 :
                 (u.structures !== nothing && u.structures.stone_on_sand) ? 0 :
                 u.bed.floor_transport_limit ? -1 :
                 enforces_floor(u) ? (ic.hardbottom_z !== nothing || has_porous(u) ? 1 : -1) : 0,
        iwtran = Int(h.transmission), ivwall = st.wall ? [1] : Int[], ilab = Int(f.lab_units),
        infilt = Int(gw.infiltration), ipond = Int(gw.ponding), itide = Int(has_tide(u)),
        iline = getfield(c, :grid).nl, iqydy = Int(u.bed.alongshore_gradient), iveg = veg_mode(u), iclay = Int(has_clay(u)),
        ismooth = Int(u.solver.smoothing), idiss = h.dissipation, ifv = veg_fv(u), iweibull = 0,
        iasym = _iasym_code(nonlinearity(c)), iwcint_along = Int(h.alongshore), iv_transport = Int(h.v_transport),
        iwindshear = Int(has_windshear(u)),
        iwave_aeolian_coupling = Int(u.aeolian !== nothing && u.aeolian.wave_coupling),
        iwind_threshold_extras = Int(u.aeolian !== nothing && u.aeolian.threshold_extras),
        iveg_dynamics = Int(u.vegetation !== nothing && u.vegetation.dynamics),
        iaeolian = Int(has_aeolian(u)), icurrent = Int(has_current(u)),
        inl_dispersion = Int(h.nl_dispersion), ifriction_spatial = Int(u.bed.friction_regime))
end
