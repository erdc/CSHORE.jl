using Test, CSHORE

@testset "driver structure" begin
    x = collect(0.0:5.0:400.0)
    z = [xi < 250 ? -8.0 + 8.0 * (xi / 250) : (xi - 250) * 0.06 for xi in x]
    nwin = 12; dtb = 3 * 3600.0
    t = collect(0.0:dtb:(nwin - 1) * dtb)
    base = (dx = 5.0, bathymetry_x = x, bathymetry_z = copy(z), friction = 0.015,
            timebc = t, tpbc = fill(6.0, nwin), swlbc = fill(0.3, nwin),
            options = CSHORE.OptionFlags(iprofl = 1, iover = 1, isedav = -1),
            sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4),
            hardbottom_z = -12.0, allow_unbounded = true )

    @testset "the wet/dry march reads no environment switch" begin
        @test !any(d -> d.name == "CSHORE_WETDRY_DEBUG", CSHORE.DIAGNOSTIC_ENV)
        @test !occursin("CSHORE_WETDRY_DEBUG", sprint(diagnostics_help))
        @test count("ENV", read(joinpath(pkgdir(CSHORE), "src", "hydrodynamics", "wetdry.jl"), String)) == 0
    end

    @testset "hillslope diffusion still runs on calm windows" begin
        calm = fill(0.0, nwin)
        st_d = run_simulation!(configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), hardbottom_z = -12.0, allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), swl = fill(0.3, nwin), hrms = calm),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4), slopes = SlopeRelaxationConfig(creep = DiffusionConfig())), mode = :extended
        ))
        st_0 = run_simulation!(configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), hardbottom_z = -12.0, allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), swl = fill(0.3, nwin), hrms = calm),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4)), mode = :extended
        ))
        jm = st_d.jmax[1]
        dz_d = st_d.zb[1:jm, 1] .- st_0.zb[1:jm, 1]
        @test maximum(abs.(dz_d)) > 1e-6
        zb0 = initialize_state(configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), hardbottom_z = -12.0, allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), swl = fill(0.3, nwin), hrms = calm),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4)), mode = :extended
        )).zb[1:jm, 1]
        @test st_0.zb[1:jm, 1] == zb0
    end

    @testset "initialize_state is the whole setup (BMI parity)" begin
        th = ThermalConfig(nz = 40, dz = 0.05, T_init = -3.0, T_lower = -2.0,
                           moisture = 0.5)
        Ta = fill(5.0, nwin); Tw = fill(2.0, nwin)
        cfg = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), hardbottom_z = -12.0, allow_unbounded = true, T_init = -3.0, T_lower = -2.0),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), swl = fill(0.3, nwin), hrms = fill(1.0, nwin), thermal = ThermalForcing(time = t, T_air = Ta, T_water = Tw)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4)),
            thermal = Thermal(moisture = 0.5),
            numerics = Numerics(thermal_nz = 40, thermal_dz = 0.05), mode = :extended
        )
        st = initialize_state(cfg)
        jm = st.jmax[1]
        @test st.thermal !== nothing
        @test all(isfinite.(st.zb_hard[1:jm, 1]))
        @test all(st.zb_hard[1:jm, 1] .<= st.zb[1:jm, 1])
        @test any(st.bslope[1:jm-1, 1] .!= 0)
        m = CshoreBMI(cfg)
        @test m.state.zb[1:jm, 1] == st.zb[1:jm, 1]
        @test m.state.zb_hard[1:jm, 1] == st.zb_hard[1:jm, 1]
        @test m.state.thermal !== nothing
    end
end
