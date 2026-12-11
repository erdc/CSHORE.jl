using Test, CSHORE

@testset "physics gate" begin
    x = collect(0.0:5.0:300.0)
    z = [xi < 200 ? -6.0 + 6.0 * (xi / 200) : (xi - 200) * 0.05 for xi in x]
    nwin = 4; t = collect(0.0:3600.0:(nwin - 1) * 3600.0)
    ic(; kw...) = InitialConditions(x = x, z = z, dx = 5.0; kw...)
    f = Forcing(time = t, hrms = fill(1.0, nwin), tp = fill(6.0, nwin), swl = fill(0.2, nwin))
    sed = SedimentConfig(d50 = 2.5e-4)

    @test_throws UndefKeywordError Bed(sediment = sed)
    @test_throws ArgumentError configure(initial = ic(), forcing = f, bed = Bed(friction = 0.1, morphodynamic = true), mode = :extended)
    @test_throws ArgumentError configure(initial = ic(), forcing = f, bed = Bed(friction = 0.1, sediment = sed), mode = :extended)
    @test configure(initial = ic(hardbottom_z = -20.0), forcing = f, bed = Bed(friction = 0.1, sediment = sed), mode = :extended) isa CshoreConfig
    @test configure(initial = ic(hardbottom_z = z .- 1.0), forcing = f, bed = Bed(friction = 0.1, sediment = sed), mode = :extended) isa CshoreConfig
    @test configure(initial = ic(allow_unbounded = true), forcing = f, bed = Bed(friction = 0.1, sediment = sed), mode = :extended) isa CshoreConfig
    c = configure(initial = ic(), forcing = f, bed = Bed(friction = 0.1), mode = :extended)
    @test !CSHORE.is_morphodynamic(c.user) && CSHORE.sediment(c.user).wf == 0.026
    @test_throws MethodError configure(initial = ic(hardbottom_z = -20.0), forcing = f,
                                       bed = Bed(friction = 0.1, sediment = sed), physics = :legacy_defaults, mode = :extended)
end
