using Test, CSHORE

@testset "hiding/exposure" begin
    H = CSHORE.hiding_multiplier
    θ = 0.045
    @test H(:egiazaroff, 1e-3, θ, 1e-3, 1e-3, 0.5) ≈ 1.0
    @test H(:egiazaroff, 3.9999e-4, θ, 1e-3, 1e-3, 0.5) ≈ 0.85 / 0.39999 atol = 1e-9
    @test isapprox(H(:egiazaroff, 4e-4, θ, 1e-3, 1e-3, 0.5), (log10(19) / log10(19 * 0.4))^2; rtol = 1e-9)
    @test H(:egiazaroff, 1e-4, θ, 1e-3, 1e-3, 0.5) ≈ 8.5
    @test H(:egiazaroff, 4e-3, θ, 1e-3, 1e-3, 0.5) < 1.0
    @test H(:wilcock_crowe, 1e-3, θ, 1e-3, 1e-3, 0.0) * θ ≈ 0.036
    @test H(:wilcock_crowe, 1e-3, θ, 1e-3, 1e-3, 1.0) * θ ≈ 0.021 + 0.015 * exp(-20.0)
    @test H(:wilcock_crowe, 2e-4, θ, 1e-3, 1e-3, 0.3) > H(:wilcock_crowe, 1e-3, θ, 1e-3, 1e-3, 0.3)
    @test H(:wilcock_crowe, 4e-3, θ, 1e-3, 1e-3, 0.3) < H(:wilcock_crowe, 1e-3, θ, 1e-3, 1e-3, 0.3)
    @test_throws ArgumentError H(:bogus, 1e-3, θ, 1e-3, 1e-3, 0.5)

    x = collect(0.0:1.0:80.0); z = -3.0 .+ 0.05 .* x
    nt = 7; t = collect(0.0:1800.0:(nt - 1) * 1800.0)
    mk(h; gs = [0.3e-3, 5e-3], fr = [0.4, 0.6], method = :egiazaroff) = configure(
        initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z),
                                    composition = BedComposition(grain_sizes = gs, fractions = fr)),
        forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(0.8, nt), swl = fill(0.0, nt)),
        bed = Bed(friction = 0.05, sediment = SedimentConfig(d50 = 5e-3),
                  transport = TransportOptions(formula = :size_adaptive, hiding_exposure = h, hiding_method = method)),
        hydro = Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = true, closure = :ruessink)), mode = :extended)
    run(c) = run_simulation!(c; outdir = mktempdir(), outfile = "h.nc")
    a = run(mk(false; gs = [0.3e-3], fr = [1.0])); b = run(mk(true; gs = [0.3e-3], fr = [1.0]))
    @test a.zb[1:a.jmax[1], 1] == b.zb[1:b.jmax[1], 1]
    on = run(mk(true)); wc = run(mk(true; method = :wilcock_crowe))
    jm = on.jmax[1]
    @test maximum(abs.(on.zb[1:jm, 1] .- on.zb0[1:jm, 1])) > 0
    @test all(on.hiding[1:jm, 1] .>= 1.0) && all(on.hiding[1:jm, 2] .<= 1.0)
    θ1, θ2 = wc.theta_cr_fractions
    @test all((wc.hiding[1:jm, 1] .* θ1) ./ (wc.hiding[1:jm, 2] .* θ2) .> 1.0)
    @test all(wc.hiding[1:jm, 2] .<= 1.0)
    for (st, c) in ((on, mk(true)), (wc, mk(true; method = :wilcock_crowe)))
        bt = CSHORE.mass_budget_terms(st, c, 1); @test isapprox(bt.residual, 0.0; atol = 1e-9)
    end
end
