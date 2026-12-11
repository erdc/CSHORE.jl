@testset "fixed bed: the swash does not cross the lagoon behind an emergent sill" begin
    x = collect(0.0:1.0:400.0)
    z = map(x) do xi
        xi < 150 ? -4.0 + 2.5 * xi / 150 : xi < 160 ? -1.5 + 1.7 * (xi - 150) / 10 : xi < 166 ? 0.2 :
        xi < 172 ? 0.2 - 1.4 * (xi - 166) / 6 : xi < 240 ? -1.2 : xi < 300 ? -1.2 + 3.2 * (xi - 240) / 60 :
        xi < 309 ? 2.0 + (xi - 300) / 3 : 5.0
    end
    run(fortran) = run_simulation!(configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0),
        forcing = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.015, morphodynamic = false), solver = Solver(fortran_numerics = fortran), mode = :extended))
    st = run(false)
    @test st.xb[st.jr] < 166.0
    @test st.xb[st.jdry] < 240.0
    sf = run(true)
    @test sf.xb[sf.jdry] > 290.0
end

@testset "submerged_transmission carries on only from a physical depth" begin
    x = collect(0.0:1.0:650.0)
    z0 = map(x) do xi
        xi < 200 ? -8.0 + 3.0 * xi / 200 : xi < 410 ? -5.0 + (xi - 200) / 30 : xi < 440 ? 2.0 :
        xi < 450.5 ? 2.0 + (xi - 440) / 3 : xi < 465 ? 5.5 : xi < 479 ? 5.5 - (xi - 465) / 4 :
        2.0 - 0.8 * (xi - 479) / (650 - 479)
    end
    a, b = 317.0, 327.0
    z = max.(z0, [-0.3 - max(max(a - xi, xi - b), 0.0) * 0.5 for xi in x])
    zh = [a - 1.6 <= xi <= b + 1.6 ? zi : -100.0 for (xi, zi) in zip(x, z)]
    veg = CSHORE._make_range_veg(x; x_start = 329.0, x_end = 365.0, cd = 1.0, n = 300.0, dia = 0.006, ht = 0.6, root_depth = 0.3)
    th = collect(0.0:1.0:48.0); env = @. sin(pi * th / 48)^2
    swl = @. 1.0 * env + 0.6 * cos(2pi * (th - 24) / 12.42)
    cfg = configure(initial = InitialConditions(x = x, z = z, dx = 1.0, dx_fine = 0.0, hardbottom_z = zh),
                    forcing = Forcing(time = th .* 3600, hrms = (0.8 .+ 1.7 .* env) ./ sqrt(2), tp = 7.0 .+ 3.0 .* env, swl = swl),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3)),
                    hydro = Hydrodynamics(submerged_transmission = true), vegetation = Vegetation(drag = veg, mode = 1), mode = :extended)
    st = run_simulation!(cfg)
    @test st.time ≈ 48 * 3600.0
    @test all(isfinite, st.zb[1:st.jmax[1], 1]) && all(>(0.0), st.h[1:st.jr])
    @test abs(CSHORE.mass_budget_terms(st, cfg, 1).residual) <= 1e-10
end
