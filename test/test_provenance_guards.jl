using Test, CSHORE

@testset "provenance guards" begin
    x = collect(0.0:2.0:300.0); z = @. -6.0 + 0.03x
    t = collect(0.0:3600.0:3 * 3600.0); n = length(t)
    fo = Forcing(time = t, hrms = fill(1.0, n), tp = fill(8.0, n), swl = zeros(n))
    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3))
    ext = configure(initial = InitialConditions(x = x, z = z, dx = 2.0, hardbottom_z = -9.0,
                                                dx_fine = 0.5, refine_x0 = 180.0, refine_x1 = 260.0),
                    forcing = fo, bed = bed, mode = :extended)

    @testset "source_mask must cover every grid node" begin
        st = initialize_state(ext); jm = st.jmax[1]
        @test jm > length(x)
        short = ProvenanceConfig(["off", "on"], [xi < 150 ? 1 : 2 for xi in x])
        err = try init_provenance(short, st, ext); nothing catch e; e end
        @test err isa ArgumentError && occursin("$jm", err.msg)
        @test_throws ArgumentError run_simulation!(ext; provenance = short)
        full = ProvenanceConfig(["off", "on"], [xi < 150 ? 1 : 2 for xi in st.xb[1:jm]])
        p = init_provenance(full, st, ext)
        @test_throws ArgumentError step_provenance!(p, short, st.bed_mass[1:jm, 1, :], st, ext, 1)
        @test run_simulation!(ext; provenance = full).jmax[1] == jm
    end

    @testset "default mode is refused" begin
        cf = configure(initial = InitialConditions(x = x, z = z, dx = 2.0, hardbottom_z = -9.0),
                       forcing = fo, bed = bed)
        @test cf.user.mode === :cshore_f
        st = initialize_state(cf)
        pc = ProvenanceConfig(["all"], ones(Int, cf.grid.nn))
        @test_throws ArgumentError init_provenance(pc, st, cf)
        @test_throws ArgumentError run_simulation!(cf; provenance = pc)
    end

    @testset "multi-line runs are refused" begin
        xl = collect(0.0:1.0:80.0); zl(dz) = [-3.0 + (4.0 + dz) * xi / 80 for xi in xl]
        L = [CrossShoreLine(x = xl, z = zl(0.0)), CrossShoreLine(x = xl, z = zl(0.3), y = 30.0)]
        ml = configure(initial = InitialConditions(x = xl, z = zl(0.0), dx = 1.0, hardbottom_z = -3.5, lines = L),
                       forcing = fo, bed = bed, mode = :extended)
        pc = ProvenanceConfig(["all"], ones(Int, ml.grid.nn))
        @test_throws ArgumentError init_provenance(pc, initialize_state(ml), ml)
        @test_throws ArgumentError run_simulation!(ml; provenance = pc)
    end
end
