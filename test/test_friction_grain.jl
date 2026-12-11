using Test, CSHORE

@testset "single-grain d50 and Swart friction" begin
    x = collect(0.0:1.0:300.0); z = [-6.0 + 8.0 * xi / 300 for xi in x]; t = [0.0, 3600.0, 7200.0]
    mk(d50; composition = BedComposition(), friction_model = :constant, friction_regime = false) = configure(
        initial = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true, composition = composition),
        forcing = Forcing(time = t, hrms = fill(0.6, 3), tp = fill(4.0, 3), swl = zeros(3), wang = zeros(3)),
        bed = Bed(friction = 0.02, sediment = SedimentConfig(d50 = d50), friction_model = friction_model, friction_regime = friction_regime), mode = :extended)

    @testset "the bed is made of the stated d50" begin
        for d in (1.75e-4, 5e-3)
            @test mk(d).user.initial.composition.grain_sizes == [d]
        end
        dz(d) = (st = run_simulation!(mk(d); outdir = mktempdir()); j = st.jmax[1];
                 maximum(abs.(st.zb[1:j, 1] .- z[1:j])))
        @test dz(5e-3) < 0.5 * dz(1.75e-4)
        comp = BedComposition(grain_sizes = [2e-4, 4e-4], fractions = [0.5, 0.5])
        @test mk(1e-3; composition = comp).user.initial.composition.grain_sizes == [2e-4, 4e-4]
    end

    @testset "Swart friction: fb2 = fw/2 from ks/A, swash carries the runup value" begin
        cfg = mk(5e-3; friction_model = :swart)
        st = CSHORE.initialize_state(cfg); CSHORE.step_bc_window!(st, cfg, 1)
        jr = st.jr; j = div(jr, 2)
        sigt = st.sigsta[j] * st.cp[j]; A = sqrt(2.0) * sigt * st.wt[j] / (2pi); r = 2.5 * 5e-3 / A
        fw = r >= 0.63 ? 0.3 : min(0.3, exp(5.213 * r^0.194 - 5.977))
        @test isapprox(st.fb2[j, 1], fw / 2; rtol = 0.05)
        @test all(st.fb2[(jr + 1):st.jmax[1], 1] .== st.fb2[jr, 1])
        fs = CSHORE.initialize_state(mk(1.75e-4; friction_model = :swart)); CSHORE.step_bc_window!(fs, mk(1.75e-4; friction_model = :swart), 1)
        @test st.fb2[j, 1] > 3 * fs.fb2[j, 1]
        @test_throws ArgumentError CSHORE.validate(mk(5e-3; friction_model = :bogus))
        @test_throws ArgumentError CSHORE.validate(mk(5e-3; friction_model = :swart, friction_regime = true))
    end
end
