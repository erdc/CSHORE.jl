using Test, CSHORE

@testset "bed exchange / sediment constructor / ledger switch" begin
    x = collect(0.0:5.0:300.0)
    z = [xi < 200 ? -6.0 + 6.0 * (xi / 200) : (xi - 200) * 0.05 for xi in x]
    nwin = 6; t = collect(0.0:3600.0:(nwin - 1) * 3600.0)
    base = (dx = 5.0, bathymetry_x = x, bathymetry_z = copy(z), friction = 0.015,
            timebc = t, tpbc = fill(6.0, nwin), hrmsbc = fill(1.2, nwin), swlbc = fill(0.2, nwin),
            options = CSHORE.OptionFlags(iprofl = 1, iover = 1),
            sediment = SedimentConfig(d50 = 2.5e-4), allow_unbounded = true)

    @testset "SedimentConfig derives wf and the dependent fields from d50" begin
        s = SedimentConfig(d50 = 5.0e-3)
        @test s.wf ≈ CSHORE.soulsby_settling_velocity(5.0e-3, 2.65)
        @test s.wf > 0.25
        @test s.gsd50s ≈ 9.81 * 1.65 * 5.0e-3 * 0.05
        @test s.wfsgm1 ≈ s.wf * 1.65 && s.bld ≈ s.blp / s.gsgm1
        @test SedimentConfig(d50 = 5.0e-3, wf = 0.026).wf == 0.026
        @test SedimentConfig(wf = 0.026).gsd50s ≈ 9.81 * 1.65 * 0.3e-3 * 0.05
    end

    @testset "aeolian moves bed mass through the stack: totals invariant, composition responds" begin
        gs = [2.0e-4, 2.0e-3]
        cfg = configure(
            initial = InitialConditions(x = x, z = copy(z), dx = 5.0, allow_unbounded = true,
                                        composition = BedComposition(grain_sizes = gs, nlayers = 3, layer_thickness = 0.1, fractions = [0.7, 0.3])),
            forcing = Forcing(time = t, hrms = fill(1.2, nwin), tp = fill(6.0, nwin), swl = fill(0.2, nwin),
                              wind = WindForcing(time = t, w10 = fill(14.0, nwin), wangle = fill(10.0, nwin))),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.0e-4)),
            aeolian = Aeolian(kernel = AeolianConfig(vegetation = DensityVegetation(vegrho = fill(0.0, length(x))))), mode = :extended)
        st0 = initialize_state(cfg); jm = st0.jmax[1]
        nominal = sum(st0.bed_mass[1, :, :])
        f0 = st0.bed_mass[1:jm, 1, 1] ./ sum(st0.bed_mass[1:jm, 1, :], dims = 2)[:]
        st = run_simulation!(cfg)
        @test maximum(abs, st.qae[1:jm]) > 0
        tots = [sum(st.bed_mass[j, :, :]) for j in 1:jm]
        @test maximum(abs.(tots .- nominal)) < 1e-9 * nominal
        f1 = st.bed_mass[1:jm, 1, 1] ./ sum(st.bed_mass[1:jm, 1, :], dims = 2)[:]
        @test maximum(abs.(f1 .- f0)) > 1e-6
    end

    @testset "mass ledger is a config switch, not an environment variable" begin
        c = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4)),
            numerics = Numerics(mass_ledger = true), mode = :extended
        )
        @test c.user.numerics.mass_ledger
        initialize_state(c); @test CSHORE._ledger_on()
        initialize_state(configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4)), mode = :extended
        )); @test !CSHORE._ledger_on()
        @test !any(occursin("CSHORE_DISABLE", String(read(f))) for f in
                   filter(f -> endswith(f, ".jl"), [joinpath(r, f) for (r, _, fs) in walkdir(joinpath(@__DIR__, "..", "src")) for f in fs]))
    end
end
