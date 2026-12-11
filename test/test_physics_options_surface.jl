@testset "physics options reachable from configure and .cshore" begin
    x = collect(0.0:1.0:100.0); z = @. -3.0 + 0.04 * x
    c = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.0, allow_unbounded = true),
        forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3),
                  transport = TransportOptions(xbeach_facsl = 0.15)),
        hydro = Hydrodynamics(breaking_fraction = :baldock, longshore_mixing_M = 1.0),
        solver = Solver(roller_beta = 0.05, eps1 = 2e-3, maxite = 30), mode = :extended)
    @test c.user.hydro.breaking_fraction === :baldock && c.user.solver.roller_beta == 0.05 && c.user.hydro.longshore_mixing_M == 1.0
    @test c.user.bed.transport.xbeach_facsl == 0.15
    @test c.user.solver.eps1 == 2e-3 && c.user.solver.maxite == 30
    @test CSHORE._construct(c.user).user.hydro.breaking_fraction === :baldock
    d = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0),
        forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.015, morphodynamic = false), mode = :extended)
    @test d.user.hydro.breaking_fraction === :battjes_janssen && d.user.bed.transport.xbeach_facsl == 0.0 && d.user.solver.eps1 == 1e-3 && d.user.solver.roller_beta == 0.1
    src = joinpath(@__DIR__, "..", "examples", "benchmarks", "erdc_usace", "cases")
    dir = mktempdir()
    for n in ("lstf.cshore", "lstf_bathy.csv", "lstf_waves.csv"); cp(joinpath(src, n), joinpath(dir, n)); end
    f = joinpath(dir, "lstf.cshore")
    open(f, "a") do io
        println(io, "\n[hydrodynamics]\nbreaking_fraction = \"baldock\"\nsubmerged_transmission = true")
        println(io, "\n[transport]\nxbeach_facsl = 0.15")
        println(io, "\n[numerics]\ncalm_window_hrms = 0.01")
    end
    r = read_cshorejl(f; mode = :extended)
    @test r.user.hydro.breaking_fraction === :baldock && r.user.hydro.submerged_transmission
    @test r.user.bed.transport.xbeach_facsl == 0.15 && r.user.numerics.calm_window_hrms == 0.01
    g = joinpath(dir, "typo.cshore"); cp(joinpath(src, "lstf.cshore"), g)
    open(g, "a") do io; println(io, "\n[numerics]\nepsl = 2e-3"); end
    err = try read_cshorejl(g; mode = :extended); nothing catch e; e end
    @test err isa ArgumentError && occursin("unknown key `epsl` in [numerics]", err.msg)
end
