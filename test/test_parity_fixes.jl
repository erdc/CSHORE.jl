using Test, CSHORE
using CSHORE: smooth_boxcar!, extrapo_taper!, ruessink_skewness_asymmetry, fortran_equivalent, _simpson

@testset "parity fixes" begin
    @testset "SMOOTH boxcar port" begin
        v = [1.0, 2.0, 6.0, 2.0, 1.0]
        smooth_boxcar!(v, 1)
        @test v ≈ [1.0, 3.0, 10 / 3, 3.0, 1.0]
        v = [1.0, 2.0, 6.0, 2.0, 1.0]
        smooth_boxcar!(v, 2)
        @test v ≈ [1.0, 3.0, 12 / 5, 3.0, 1.0]
    end

    @testset "EXTRAPO taper port" begin
        f = [5.0, 4.0, 9.0, 9.0, 9.0, 9.0, 9.0]
        extrapo_taper!(f, 3, 7, 2)
        @test f ≈ [5.0, 4.0, 4.0 * 2 / 3, 4.0 / 3, 0.0, 0.0, 0.0]
        g = [3.0, 3.0, 3.0]
        extrapo_taper!(g, 2, 3, 5)
        @test g == [3.0, 0.0, 0.0]
    end

    @testset "IOVER removed: the overtopping keyword is not accepted" begin
        xx = collect(0.0:2.0:60.0); zz = -3.0 .+ 0.08 .* xx
        ff = Forcing(time = [0.0, 900.0], hrms = fill(0.8, 2), tp = fill(6.0, 2), swl = zeros(2))
        mk(h) = configure(initial = InitialConditions(x = xx, z = zz, dx = 2.0, allow_unbounded = true), forcing = ff,
                          bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3, wf = 0.04)), hydro = h, mode = :extended)
        @test_throws MethodError Hydrodynamics(overtopping = true)
        @test mk(Hydrodynamics()).user.solver.swash_zone
    end

    @testset "FORTRAN BOTTOM segment mapping" begin
        x = [0.0, 1.0, 2.0, 3.0]; v = [10.0, 20.0, 30.0, 30.0]
        sv(xq) = CSHORE.segment_value(x, v, xq)
        @test sv(0.0) == 10.0
        @test sv(0.5) == 10.0 && sv(1.0) == 10.0
        @test sv(1.0001) == 20.0 && sv(2.0) == 20.0
        @test sv(5.0) == 30.0
    end

    @testset "FORTRAN NINT and COMPAR NPT/NPE" begin
        @test CSHORE._nint(2.5) == 3 && CSHORE._nint(-2.5) == -3 && CSHORE._nint(2.4) == 2
        xx = collect(0.0:1.0:40.0); zz = -3.0 .+ 0.1 .* xx
        ff = Forcing(time = [0.0, 900.0, 1800.0], hrms = [2.1, 2.6, 0.5], tp = fill(8.0, 3), swl = zeros(3))
        cfg = configure(initial = InitialConditions(x = xx, z = zz, dx = 1.0, allow_unbounded = true), forcing = ff,
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3, wf = 0.04), morphodynamic = true), mode = :extended)
        hmax = maximum(cfg.boundary.hrmsbc)
        @test CSHORE.fortran_npt(cfg, 1, 0.1) == 1 + CSHORE._nint(hmax)
        @test CSHORE.fortran_npe(cfg, 1, 0.1) == 1 + CSHORE._nint(hmax / 2)
        @test CSHORE.fortran_npt(cfg, 2, 2.5) == 4
        @test CSHORE.fortran_npe(cfg, 2, 2.5) == 2
    end

    @testset "INTGRL (Simpson) port" begin
        @test _simpson(fill(1.0, 5), 0.5) ≈ 2.0
        @test _simpson(collect(0.0:1.0:5.0), 1.0) ≈ 12.5
        @test _simpson([x^2 for x in 0.0:0.5:2.0], 0.5) ≈ 8 / 3
    end

    @testset "friction vector is spatial friction, not the Shields-regime model" begin
        xx = collect(0.0:2.0:100.0); zz = -3.0 .+ xx .* 0.04
        fr = [xi < 50 ? 0.01 : 0.03 for xi in xx]
        ff = Forcing(time = [0.0, 1800.0], hrms = fill(0.8, 2), tp = fill(6.0, 2), swl = zeros(2))
        cfg = configure(initial = InitialConditions(x = xx, z = zz, dx = 2.0, allow_unbounded = true), forcing = ff,
                        bed = Bed(friction = fr, sediment = SedimentConfig(d50 = 0.3e-3, wf = 0.026), morphodynamic = false), mode = :extended)
        @test !cfg.user.bed.friction_regime
        st = run_simulation!(cfg; outdir = mktempdir())
        @test st.fb2[5, 1] ≈ 0.005 && st.fb2[40, 1] ≈ 0.015
    end

    @testset "Ruessink B(Ur) uses log10" begin
        Sk, As = ruessink_skewness_asymmetry(10^(-0.471))
        @test hypot(Sk, As) ≈ 0.857 / 2 atol = 1e-12
        @test As < 0 && Sk > 0
    end

    x = collect(0.0:2.0:200.0); z = -4.0 .+ x .* (5.0 / 200.0)
    t = [0.0, 1800.0, 3600.0, 5400.0]
    sed = SedimentConfig(d50 = 0.3e-3, wf = 0.026)

    @testset "window-mean forcing (TSINTP)" begin
        f = Forcing(time = t, hrms = [1.0, 2.0, 3.0, 4.0], tp = fill(8.0, 4), swl = [0.0, 0.2, 0.4, 0.6], window_mean = true)
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 2.0, allow_unbounded = true), forcing = f,
                        bed = Bed(friction = 0.002, sediment = sed), mode = :extended)
        @test cfg.boundary.hrmsbc ≈ [1.5, 2.5, 3.5, 4.0]
        @test cfg.boundary.swlbc ≈ [0.1, 0.3, 0.5, 0.6]
        @test cfg.user.forcing.hrms == [1.0, 2.0, 3.0, 4.0]
    end

    @testset "lab-mode window end" begin
        f = Forcing(time = [0.0, 400.0, 1000.0], hrms = fill(0.3, 3), tp = fill(2.0, 3), swl = zeros(3),
                    lab_units = true, t_end = 1900.0)
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 2.0, allow_unbounded = true), forcing = f,
                        bed = Bed(friction = 0.002, sediment = sed, morphodynamic = false), mode = :extended)
        st = run_simulation!(cfg; outdir = mktempdir())
        @test st.time == 1900.0
    end

    @testset "vegetation active on a fixed bed (D1)" begin
        n = length(x); vegn = zeros(n, 1); vegb = zeros(n, 1); vegd = zeros(n, 1); vegh = zeros(n, 1)
        for i in 1:n
            if x[i] > 120; vegn[i, 1] = 400.0; vegb[i, 1] = 0.01; vegd[i, 1] = 0.3; vegh[i, 1] = 0.3; end
        end
        veg = VegetationInput(vegcd = 1.0, vegcdm = 1.0, vegn = vegn, vegb = vegb, vegd = vegd, vegh = vegh)
        f = Forcing(time = t[1:2], hrms = fill(1.0, 2), tp = fill(8.0, 2), swl = fill(0.5, 2))
        ic = InitialConditions(x = x, z = z, dx = 2.0, allow_unbounded = true)
        run(v) = run_simulation!(configure(initial = ic, forcing = f, bed = Bed(friction = 0.002, sediment = sed, morphodynamic = false),
                                           vegetation = v, mode = :extended); outdir = mktempdir()).hrms[1:n]
        @test maximum(abs.(run(Vegetation(drag = veg, mode = 1)) .- run(nothing))) > 0.05
    end

    @testset "closures off ⇒ Sk/As zero (D9)" begin
        f = Forcing(time = t[1:2], hrms = fill(1.0, 2), tp = fill(8.0, 2), swl = fill(0.5, 2))
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 2.0, allow_unbounded = true), forcing = f,
                        bed = Bed(friction = 0.002, sediment = sed, morphodynamic = false), mode = :extended)
        st = run_simulation!(cfg; outdir = mktempdir())
        @test all(iszero, st.skewness[1:st.jr]) && all(iszero, st.asymmetry[1:st.jr])
        @test any(>(0), st.ursell[1:st.jr])
    end

    @testset "fortran_equivalent" begin
        f = Forcing(time = t, hrms = fill(1.0, 4), tp = fill(8.0, 4), swl = zeros(4))
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 2.0, allow_unbounded = true), forcing = f,
                        bed = Bed(friction = 0.002, sediment = sed), mode = :extended)
        fe = fortran_equivalent(cfg)
        @test !fe.user.bed.transport.size_dependent_shields
        @test !fe.user.bed.slopes.underwater
        @test fe.user.solver.swash_hwdmin === :fortran && CSHORE.swash_hwdmin_term(fe) == 1e-3
        @test CSHORE.swash_hwdmin_term(cfg) == CSHORE.swash_hwdmin_term(fe)
        leg = CSHORE._construct(CSHORE._rebuild(cfg.user; solver = CSHORE._rebuild(cfg.user.solver; swash_hwdmin = nothing)))
        @test CSHORE.swash_hwdmin_term(leg) == 1e-6 && CSHORE.swash_hwdmin_floor(leg) == 1e-3
        @test fe.user.forcing.wset == zeros(4) && fe.user.forcing.window_mean
        st = run_simulation!(fe; outdir = mktempdir())
        @test st.time == t[end] && all(isfinite, st.zb[1:length(x)])
        @test fe.user.solver.swash_zone && st.jdry >= st.jr
        fe0 = CSHORE._construct(CSHORE._rebuild(fe.user; solver = CSHORE._rebuild(fe.user.solver; swash_zone = false)))
        st0 = run_simulation!(fe0; outdir = mktempdir())
        @test st0.jdry == st0.jr
        @test fe.user.solver.exner === :fortran_change && fe.user.initial.smooth_bottom
        @test !fe.user.bed.friction_regime
        tl = configure(initial = InitialConditions(x = x, z = z, dx = 2.0, allow_unbounded = true), forcing = f,
                       bed = Bed(friction = 0.002, sediment = sed), solver = Solver(fv_landward_tail = true), mode = :extended)
        st2 = run_simulation!(tl; outdir = mktempdir())
        @test st2.time == t[end] && all(isfinite, st2.zb[1:length(x)])
    end

    @testset "overtopping suspended load divides by max(h, HWDMIN)" begin
        p = joinpath(mktempdir(), "infile")
        write(p, """
        1
        lab gravel overtopping
        1
        1
        0
        0
        1
        0
        0
        0
        0
        0
        0
        0
        0
        0.02
        0.7
        3.0 0.03 2.65
        0.005 0.01 0.4 0.5
        0.63 0.002
        0.01
        1
        1
        1
        300.0 1.5 0.08 0.0 0.0 0.0
        5
        0.0 -0.30 0.01
        2.0 -0.10 0.01
        4.0 0.00 0.01
        4.6 0.01 0.01
        5.5 0.00 0.01
        """)
        cfg = read_infile(p; strict = false, fortran = true)
        hw = CSHORE.swash_hwdmin_floor(cfg)
        @test hw == 3e-3
        st = CSHORE.initialize_state(cfg)
        CSHORE.step_bc_window!(st, cfg, 1)
        j = findlast(i -> st.vs[i, 1] > 1e-8, 1:(st.jr - 2))
        st.h[j] = 2e-3
        qsx(q) = (st.qo[1] = q; CSHORE.sedtra!(st, cfg, 1); st.qsx[j, 1])
        q0 = qsx(0.0); q1 = qsx(1e-3)
        @test q1 - q0 ≈ st.slpot * st.vs[j, 1] * 1e-3 / hw
    end
end
