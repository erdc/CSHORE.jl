using CSHORE: ruessink_skewness_asymmetry, ursell_number, wave_shape

@testset "wave nonlinearity" begin
    @testset "Ruessink (2012) values" begin
        B(ur) = 0.857 / (1 + exp((-0.471 - log10(ur)) / 0.297))
        ψ(ur) = -π / 2 * (1 - tanh(0.815 / ur^0.672))
        for ur in (0.2, 1.0, 10.0)
            sk, as = ruessink_skewness_asymmetry(ur)
            @test sk ≈ B(ur) * cos(ψ(ur)) atol = 1e-12
            @test as ≈ B(ur) * sin(ψ(ur)) atol = 1e-12
        end
        sk, as = ruessink_skewness_asymmetry(1e-3)
        @test hypot(sk, as) < 0.01
        sk, as = ruessink_skewness_asymmetry(1e3)
        @test hypot(sk, as) ≈ 0.857 atol = 1e-3
        @test as < -0.8 && sk < 0.1
        @test ursell_number(1.0, 0.5, 2.0) ≈ 0.375 * sqrt(2) * 0.5 / 1.0^3
    end

    x = collect(0.0:1.0:200.0); z = @. -5.0 + 0.03 * x
    function hydro_cfg(nl; dx = 1.0, transport = TransportOptions())
        xx = collect(0.0:dx:200.0)
        configure(initial = InitialConditions(x = xx, z = @.(-5.0 + 0.03 * xx), dx = dx, allow_unbounded = true),
                  forcing = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0], wang = [0.0, 0.0]),
                  bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3, wf = 0.025), morphodynamic = false,
                            transport = transport),
                  hydro = Hydrodynamics(nonlinearity = nl), mode = :extended)
    end
    hydro(cfg) = run_simulation!(cfg; outdir = mktempdir(), outfile = "h.nc")

    @testset "transport sign: As < 0 is onshore" begin
        nlp(as) = WaveNonlinearityConfig(enabled = true, closure = :ruessink, skewness = 0.0, asymmetry = as)
        st = hydro(hydro_cfg(nlp(0.0)))
        j = findfirst(>(0.3), st.ustd)
        qb(cfg) = (s = deepcopy(st); s.skewness .= 0.0; s.asymmetry .= -0.3; s.supply_factor_applied = false;
                   CSHORE.sedtra!(s, cfg, 1); s.qbx[j, 1])
        @test qb(hydro_cfg(nlp(1.0))) > qb(hydro_cfg(nlp(0.0)))
    end

    @testset "the march stores the closure's values" begin
        nl = WaveNonlinearityConfig(enabled = true, closure = :ruessink)
        st = hydro(hydro_cfg(nl))
        j = findfirst(>(0.3), st.ustd)
        @test st.skewness[j] ≈ wave_shape(nl, st.hrms[j], st.wkp_arr[j], st.h[j])[1]
        @test wave_shape(WaveNonlinearityConfig(enabled = false), 1.0, 0.3, 3.0) == (0.0, 0.0)
    end

    @testset "removed values are refused" begin
        V = CSHORE.validate
        for cl in (:bogus, :linear, :stokes2, :boussinesq_diss, :rienecker_fenton)
            @test_throws ArgumentError V(hydro_cfg(WaveNonlinearityConfig(enabled = true, closure = cl)))
        end
        @test_throws MethodError WaveNonlinearityConfig(enabled = true, coupling = :ribberink)
        @test_throws MethodError Hydrodynamics(facSK = 0.5)
        base = read(joinpath(@__DIR__, "..", "examples", "inputs", "minimal_default.cshore"), String)
        for (sec, key) in (("transport", "suspension = \"vanrijn\""), ("wave_nonlinearity", "suspended_slope_diffusion = 5.0"))
            f = joinpath(mktempdir(), "case.cshore"); write(f, "mode = \"extended\"\n" * base * "\n[$sec]\n$key\n")
            @test_throws r"removed from the model" read_cshorejl(f)
        end
    end
end

@testset "Sk/As do not depend on the telescoping transition" begin
    xx = collect(0.0:2.0:200.0)
    mk(nl; kw...) = configure(
        initial = InitialConditions(x = xx, z = @.(-5.0 + 0.03 * xx), dx = 2.0, dx_fine = 0.0, refine = :manual, allow_unbounded = true; kw...),
        forcing = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0], wang = [0.0, 0.0]),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3, wf = 0.025), morphodynamic = false),
        hydro = Hydrodynamics(nonlinearity = nl), mode = :extended)
    for cl in (:ruessink,)
        let
            nl = WaveNonlinearityConfig(enabled = true, closure = cl)
            a = run_simulation!(mk(nl); outdir = mktempdir(), outfile = "h.nc")
            b = run_simulation!(mk(nl; dx_fine = 0.2, refine_x0 = 80.0, refine_x1 = 140.0, transition_length = 20.0);
                                outdir = mktempdir(), outfile = "h.nc")
            @test b.jmax[1] > 3 * a.jmax[1]
            ja = 1:a.jmax[1]; jb = 1:b.jmax[1]; xa = a.xb[ja]
            m = findall(x -> 10 < x < 150, xa)
            g(v) = [CSHORE.interp1(b.xb[jb], v[jb], xa[i]) for i in m]
            @test maximum(abs.(a.skewness[ja][m] .- g(b.skewness))) < 0.01
            @test maximum(abs.(a.asymmetry[ja][m] .- g(b.asymmetry))) < 0.01
        end
    end
end

@testset "amplitude dispersion with a current is Doppler-shifted, cp·wt = wavelength" begin
    x = collect(0.0:1.0:100.0); z = @. -4.0 + 0.05 * x; t = [0.0, 3600.0]
    mk(nl) = configure(initial = InitialConditions(x = x, z = z, dx = 1.0),
                       forcing = Forcing(time = t, hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
                       bed = Bed(friction = 0.015), hydro = Hydrodynamics(nl_dispersion = nl), mode = :extended)
    cfg = mk(true); st = initialize_state(cfg); lin = initialize_state(mk(false))
    wave = CSHORE._current_wave_params(cfg, 1); wd = 3.0; hr = 1.0; ω = 2 * CSHORE.pif() / 8.0
    for q in (0.0, 0.6, -0.6)
        CSHORE.lwave!(st, cfg, 1, 1, wd, wave; qdisp = q, hrms_j = hr)
        CSHORE.lwave!(lin, mk(false), 1, 1, wd, wave; qdisp = q, hrms_j = hr)
        k = st.wkp; kh = k * wd; σ = ω - k * q / wd
        f = (8.0 + cosh(4kh) - 2tanh(kh)^2) / (8sinh(kh)^4)
        @test k < lin.wkp
        @test CSHORE.GRAV * k * tanh(kh) * (1 + (k * hr / sqrt(2.0))^2 * f) ≈ σ^2 rtol = 1e-5
        @test st.cp[1] * st.wt[1] ≈ 2π / k rtol = 1e-10
        @test st.wt[1] ≈ 2π / σ rtol = 1e-10
    end
end
