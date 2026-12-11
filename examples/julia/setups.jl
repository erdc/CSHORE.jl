using CSHORE

function original_cshore_setup(ic::InitialConditions, f::Forcing; kw...)
    configure(; initial = CSHORE._rebuild(ic; allow_unbounded = true), forcing = f,
                bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = 0.3e-3, wf = 0.026)),
                kw...)
end

function arctic_gravel_beach_setup(ic::InitialConditions, f::Forcing; kw...)
    configure(; initial = ic, forcing = f,
                bed = Bed(friction = 0.14,
                          sediment = SedimentConfig(d50 = 5.0e-3, effb = 1.8e-5, efff = 9.0e-4),
                          slopes = SlopeRelaxationConfig(tanphi_dry = 0.70)),
                kw..., mode = :extended)
end

function sand_benchmark_setup(ic::InitialConditions, f::Forcing; kw...)
    configure(; initial = ic, forcing = f,
                bed = Bed(friction = 0.015,
                          sediment = SedimentConfig(d50 = 2.0e-4, effb = 1.8e-5, efff = 9.0e-4),
                          slopes = SlopeRelaxationConfig(tanphi_dry = 0.60)),
                kw..., mode = :extended)
end
