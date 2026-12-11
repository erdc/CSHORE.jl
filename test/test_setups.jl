using Test, CSHORE

@testset "setup recipes" begin
    x = collect(0.0:5.0:300.0)
    z = [xi < 200 ? -6.0 + 6.0 * (xi / 200) : (xi - 200) * 0.05 for xi in x]
    nwin = 4; t = collect(0.0:3600.0:(nwin - 1) * 3600.0)
    f = Forcing(time = t, hrms = fill(1.0, nwin), tp = fill(6.0, nwin), swl = fill(0.2, nwin))
    include(joinpath(@__DIR__, "..", "examples", "julia", "setups.jl"))

    c0 = original_cshore_setup(InitialConditions(x = x, z = z, dx = 5.0), f)
    @test c0.bathymetry.fbinp[1] == 0.002 && CSHORE.sediment(c0.user).wf == 0.026 && CSHORE.is_morphodynamic(c0.user)
    @test !c0.user.bed.transport.size_dependent_shields && !c0.user.bed.slopes.underwater
    @test c0.user.solver.smoothing_operator === :fortran_boxcar && c0.user.solver.half_window_cap
    @test c0.user.forcing.window_mean && c0.user.solver.swash_hwdmin === :fortran
    @test c0.user.solver.swash_zone
    @test isinf(c0.user.numerics.max_dzb_per_step) && !c0.user.numerics.dzb_dt_control
    @test c0.boundary.hrmsbc[1] == 1.0
    @test run_simulation!(c0).time == t[end]

    ic = InitialConditions(x = x, z = z, dx = 5.0, hardbottom_z = -20.0)
    c1 = arctic_gravel_beach_setup(ic, f)
    @test c1.bathymetry.fbinp[1] == 0.14 && CSHORE.sediment(c1.user).d50 == 5.0e-3 && c1.user.bed.slopes.tanphi_dry == 0.70
    @test CSHORE.sediment(c1.user).wf ≈ CSHORE.soulsby_settling_velocity(5.0e-3, 2.65)
    @test run_simulation!(c1).time == t[end]
    @test_throws ArgumentError arctic_gravel_beach_setup(InitialConditions(x = x, z = z, dx = 5.0), f)

    c2 = sand_benchmark_setup(ic, f; hydro = Hydrodynamics(angle = true))
    @test c2.bathymetry.fbinp[1] == 0.015 && c2.user.hydro.angle && c2.user.bed.slopes.tanphi_dry == 0.60
    @test run_simulation!(c2).time == t[end]
end
