using CSHORE
const DM_x = collect(0.0:2.0:160.0)
const DM_z = [xi < 110 ? -4.0 + 4.0 * (xi / 110) : (xi - 110) * 0.12 for xi in DM_x]
const DM_nt = 5
const DM_t = collect(0.0:1800.0:(DM_nt - 1) * 1800.0)
dm_forcing(; kw...) = Forcing(; time = DM_t, hrms = [0.8, 1.0, 1.2, 1.0, 0.9], tp = fill(7.0, DM_nt),
                              swl = [0.3, 0.5, 0.7, 0.5, 0.3], kw...)
dm_sed() = SedimentConfig(d50 = 3.0e-4, wf = 0.04)
function dm_inputs(name::Symbol)
    if name === :sand
        return (initial = InitialConditions(x = DM_x, z = copy(DM_z), dx = 2.0, hardbottom_z = -8.0),
                forcing = dm_forcing(), bed = Bed(friction = 0.015, sediment = dm_sed()))
    elseif name === :sand_unbounded
        return (initial = InitialConditions(x = DM_x, z = copy(DM_z), dx = 2.0, allow_unbounded = true),
                forcing = dm_forcing(), bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = 0.3e-3, wf = 0.026)),
                hydro = Hydrodynamics(roller = true))
    elseif name === :thermal_mix
        return (initial = InitialConditions(x = DM_x, z = copy(DM_z), dx = 2.0, hardbottom_z = -8.0,
                                            composition = BedComposition(grain_sizes = [2.5e-4, 4.0e-3], fractions = [0.6, 0.4]),
                                            T_init = -3.0, T_lower = -2.0),
                forcing = dm_forcing(thermal = ThermalForcing(time = DM_t, T_air = fill(6.0, DM_nt), T_water = fill(3.0, DM_nt))),
                bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4),
                          slopes = SlopeRelaxationConfig(tanphi_dry = 0.7),
                          transport = TransportOptions(formula = :size_adaptive)),
                thermal = Thermal(moisture = 0.5))
    elseif name === :band
        return (initial = InitialConditions(x = DM_x, z = copy(DM_z), dx = 2.0, hardbottom_z = -8.0,
                                            dx_fine = 0.5, refine = :manual, refine_x0 = 90.0, refine_x1 = 140.0,
                                            transition_length = 10.0),
                forcing = dm_forcing(), bed = Bed(friction = 0.015, sediment = dm_sed(),
                                                  slopes = SlopeRelaxationConfig(tanphi_dry = 0.6)),
                hydro = Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = true)))
    elseif name === :porous
        por = CSHORE._rebuild(CSHORE.PorousInput(DM_x, DM_z .- 0.5; porosity = 0.4, stone_diameter = 2e-3); cstabn = 0.7)
        return (initial = InitialConditions(x = DM_x, z = copy(DM_z), dx = 2.0, hardbottom_z = DM_z .- 0.5),
                forcing = dm_forcing(), bed = Bed(friction = 0.01, sediment = SedimentConfig(d50 = 2e-3, blp = 0.002)),
                structures = Structures(porous = por))
    end
    error("unknown case $name")
end
dm_bits(st) = (jm = st.jmax[1]; (st.nsub, [bitstring(v) |> s -> string(parse(UInt64, s; base = 2); base = 16, pad = 16) for v in st.zb[1:jm, 1]]))
