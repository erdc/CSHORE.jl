# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    ThermalState

Thermal submodel state: temperature `T` and ice fraction `ice_frac` (1 = frozen), one column
per node; active-layer thickness `ALT` (m); `deposit` (m) = unfrozen deposited sediment, part of `ALT`;
`zb_hard_init` = the floor without the thermal model (the hard bottom, lowered by clay erosion).
"""
mutable struct ThermalState
    T::Matrix{Float64}
    ice_frac::Matrix{Float64}
    ALT::Vector{Float64}
    nz_node::Vector{Int}
    z_top_last::Vector{Float64}
    R_insulation::Vector{Float64}
    Q_thermosyphon::Vector{Float64}
    snow_depth::Vector{Float64}
    R_sod_base::Vector{Float64}
    zb_hard_init::Vector{Float64}
    deposit::Vector{Float64}
end
