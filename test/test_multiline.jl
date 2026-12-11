using Test, CSHORE

@testset "multi-line runs" begin
    x = collect(0.0:1.0:80.0)
    zf(dz) = [-3.0 + 4.0 * xi / 80 + dz * xi / 80 for xi in x]
    t = collect(0.0:1800.0:6 * 3600.0); nt = length(t)
    f = Forcing(time = t, hrms = fill(0.6, nt), tp = fill(6.0, nt), swl = zeros(nt), wang = fill(15.0, nt))
    sed = SedimentConfig(d50 = 2.5e-4)
    ic(lines; kw...) = InitialConditions(x = lines[1].x, z = lines[1].z, dx = 1.0, hardbottom_z = -3.5,
                                         lines = lines; kw...)
    mk(lines; along = false, kw...) = configure(initial = ic(lines; kw...), forcing = f,
        bed = Bed(friction = 0.015, sediment = sed, alongshore_gradient = along),
        hydro = Hydrodynamics(angle = true), numerics = Numerics(mass_budget_check = :error), mode = :extended)
    L3 = [CrossShoreLine(x = x, z = zf(0.0), y = 0.0, angle = 0.0),
          CrossShoreLine(x = x, z = zf(0.3), y = 30.0, angle = 5.0),
          CrossShoreLine(x = x[1:end-3], z = zf(-0.2)[1:end-3], y = 70.0, angle = -5.0)]

    @testset "three lines with IQYDY: per-line budgets close exactly" begin
        cfg = mk(L3; along = true)
        @test cfg.grid.nl == 3
        st = run_simulation!(cfg; outdir = mktempdir())
        for l in 1:3
            b = CSHORE.mass_budget_terms(st, cfg, l)
            @test abs(b.residual) < 1e-9
        end
        @test any(abs.(st.line_budget[3, :]) .> 1e-6)
        @test maximum(abs.(st.zb[1:st.jmax[1], 1] .- st.zb[1:st.jmax[1], 2])) > 1e-3
    end

    @testset "extended infile run with IQYDY: still-water swash nodes carry no longshore NaN" begin
        dir = joinpath(@__DIR__, "data", "fortran_flags")
        for (case, along) in (("ml3", false), ("ml3_iqydy", true))
            cfg = read_infile(joinpath(dir, case * ".infile"); strict = false, mode = :extended)
            @test cfg.user.bed.alongshore_gradient == along
            st = run_simulation!(cfg; outdir = mktempdir())
            for l in 1:3
                jm = st.jmax[l]
                @test !any(isnan, st.zb[1:jm, l]) && !any(isnan, st.vby[1:jm, l])
                @test abs(CSHORE.mass_budget_terms(st, cfg, l).residual) < 1e-9
            end
            @test any(abs.(st.line_budget[3, :]) .> 1e-3) == along
        end
    end

    @testset "identical lines reproduce the single-line run" begin
        one = configure(initial = InitialConditions(x = x, z = zf(0.0), dx = 1.0, hardbottom_z = -3.5),
                        forcing = f, bed = Bed(friction = 0.015, sediment = sed), hydro = Hydrodynamics(angle = true), mode = :extended)
        s1 = run_simulation!(one; outdir = mktempdir())
        L2 = [CrossShoreLine(x = x, z = zf(0.0)), CrossShoreLine(x = x, z = zf(0.0), y = 10.0)]
        s2 = run_simulation!(mk(L2); outdir = mktempdir())
        j = s1.jmax[1]
        @test maximum(abs.(s2.zb[1:j, 1] .- s1.zb[1:j, 1])) < 1e-9
        @test maximum(abs.(s2.zb[1:j, 2] .- s1.zb[1:j, 1])) < 1e-5
    end

    @testset "restrictions" begin
        @test_throws ArgumentError mk([L3[1]])
        @test_throws ArgumentError configure(initial = InitialConditions(x = x, z = zf(0.0), dx = 1.0,
            hardbottom_z = -3.5, lines = [CrossShoreLine(x = x, z = zf(0.1)), L3[2]]), forcing = f,
            bed = Bed(friction = 0.015, sediment = sed), mode = :extended)
        @test_throws ArgumentError CSHORE.validate(mk(L3[1:2]; along = true))
        @test_throws ArgumentError mk(L3; dx_fine = 0.5, refine = :manual, refine_x0 = 40.0, refine_x1 = 70.0)
        @test_throws ArgumentError configure(initial = ic(L3), forcing = f,
            bed = Bed(friction = 0.015, sediment = sed), groundwater = Groundwater(iqydy = true), mode = :extended)
    end
end
