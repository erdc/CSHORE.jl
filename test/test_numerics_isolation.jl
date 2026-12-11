using Test, CSHORE
import BasicModelInterface as BMI

@testset "per-run numerics flags" begin
    x = collect(0.0:2.0:300.0); z = @. -6.0 + 0.03x
    t = collect(0.0:3600.0:6 * 3600.0); n = length(t)
    ic = InitialConditions(x = x, z = z, dx = 2.0, hardbottom_z = -9.0)
    fo = Forcing(time = t, hrms = fill(1.2, n), tp = fill(8.0, n), swl = zeros(n))
    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3))
    A = configure(initial = ic, forcing = fo, bed = bed)
    B = configure(initial = ic, forcing = fo, bed = bed, mode = :extended)
    @test A.user.solver.fortran_numerics && !B.user.solver.fortran_numerics
    RA = run_simulation!(A); RB = run_simulation!(B); j = RA.jmax[1]
    zA = RA.zb[1:j, 1]; zB = RB.zb[1:j, 1]
    yld = (_...) -> yield()

    @testset "stepping after another config's initialize_state" begin
        sA = initialize_state(A); sB = initialize_state(B)
        for it in 1:n-1; step_bc_window!(sA, A, it); end
        @test sA.zb[1:j, 1] == zA
        for it in 1:n-1; step_bc_window!(sB, B, it); end
        @test sB.zb[1:j, 1] == zB
    end

    @testset "BMI models of both modes stepped in turn" begin
        mA = CSHORE.CshoreBMI(A); mB = CSHORE.CshoreBMI(B)
        for _ in 1:n-1; BMI.update(mA); BMI.update(mB); end
        @test mA.state.zb[1:j, 1] == zA
        @test mB.state.zb[1:j, 1] == zB
    end

    @testset "runs interleaved on one thread" begin
        r = fetch.([@async run_simulation!(c; progress_callback = yld) for c in (A, B, A, B)])
        @test r[1].zb[1:j, 1] == zA && r[3].zb[1:j, 1] == zA
        @test r[2].zb[1:j, 1] == zB && r[4].zb[1:j, 1] == zB
    end

    @testset "mixed-mode ensemble (threaded when Julia has threads)" begin
        r = ensemble_run([A, B, A, B, A, B]; threaded = true)
        @test all(r.succeeded)
        @test all(r.results[i].zb[1:j, 1] == (isodd(i) ? zA : zB) for i in 1:6)
    end

    @testset "mass ledger of one run is not switched off by another" begin
        L = configure(initial = ic, forcing = fo, bed = bed, numerics = Numerics(mass_ledger = true), mode = :extended)
        empty!(CSHORE.MASS_LEDGER); run_simulation!(L); ref = copy(CSHORE.MASS_LEDGER)
        @test !isempty(ref)
        empty!(CSHORE.MASS_LEDGER)
        fetch.([@async run_simulation!(c; progress_callback = yld) for c in (L, B)])
        @test CSHORE.MASS_LEDGER == ref
        sB = initialize_state(B); empty!(CSHORE.MASS_LEDGER)
        configure(initial = ic, forcing = fo, bed = bed, numerics = Numerics(mass_ledger = true), mode = :extended)
        step_bc_window!(sB, B, 1)
        @test isempty(CSHORE.MASS_LEDGER)
    end

    @testset "a run cannot nest a run of other numerics" begin
        @test_throws ArgumentError CSHORE._with_numerics(() -> initialize_state(B), A)
        @test CSHORE._with_numerics(() -> initialize_state(A), A).zb[1:j, 1] == initialize_state(A).zb[1:j, 1]
    end
end
