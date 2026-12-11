using CSHORE

function gravel_reference_case(name::Symbol)
    dx = 0.5; x = collect(0.0:dx:60.0); z = [-3.0 + 0.075 * xi for xi in x]
    nt = 5; t = collect(0.0:1800.0:(nt - 1) * 1800.0)
    hrms = [0.5, 0.65, 0.8, 0.7, 0.6]; swl = [0.0, 0.1, 0.2, 0.1, 0.0]
    forcing = Forcing(time = t, tp = fill(7.0, nt), hrms = hrms, swl = swl, wang = zeros(nt))
    if name === :porous_original
        por = CSHORE._rebuild(CSHORE.PorousInput(x, z .- 0.5; porosity = 0.4, stone_diameter = 2e-3); cstabn = 0.7)
        return configure(
            initial = InitialConditions(dx = dx, x = x, z = copy(z), hardbottom_z = z .- 0.5,
                                        composition = BedComposition(grain_sizes = [2e-3], fractions = [1.0])),
            forcing = forcing,
            bed = Bed(friction = 0.01, sediment = SedimentConfig(d50 = 2e-3, blp = 0.002), seaward_sediment = :closed,
                      transport = TransportOptions(formula = :original, igmild = :off)),
            structures = Structures(porous = por), mode = :extended)
    end
    error("unknown reference case $name")
end

const GRAVEL_REFERENCE_CASES = (:porous_original,)
