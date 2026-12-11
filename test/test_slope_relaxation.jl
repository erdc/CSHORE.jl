using Test, CSHORE

@testset "slope relaxation" begin
    x = collect(0.0:5.0:300.0)
    z = [xi < 200 ? -6.0 + 6.0 * (xi / 200) : (xi - 200) * 0.05 for xi in x]
    nwin = 10; t = collect(0.0:3600.0:(nwin - 1) * 3600.0)
    base = (dx = 5.0, bathymetry_x = x, bathymetry_z = copy(z), friction = 0.015,
            timebc = t, tpbc = fill(6.0, nwin), hrmsbc = fill(1.2, nwin),
            swlbc = fill(0.2, nwin), options = CSHORE.OptionFlags(iprofl = 1, iover = 1),
            sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4),
            allow_unbounded = true )
    dc = DiffusionConfig(D_base = 2.0)

    @testset "the alias layers are gone" begin
        @test_throws MethodError Bed(friction = 0.015, diffusion = dc)
        @test_throws MethodError SlopeRelaxationConfig(avalanche_per_window = true)
        @test !(:instant_cadence in fieldnames(SlopeRelaxationConfig))
        @test !(:thermal_control in fieldnames(DiffusionConfig)) && !(:thaw_threshold in fieldnames(DiffusionConfig))
        @test !(:tanphi_dry in fieldnames(SedimentConfig)) && (:tanphi in fieldnames(SedimentConfig))
        @test !isdefined(CSHORE, :make_sediment)
        d = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4)), mode = :extended
        )
        @test d.user.bed.slopes.creep === nothing && d.user.bed.slopes.tanphi_dry == 0.5 && d.user.bed.slopes.min_thaw == 0.01
    end

    @testset "creep swash_pwet_max is gone" begin
        @test !(:swash_pwet_max in fieldnames(DiffusionConfig))
        e = try DiffusionConfig(swash_pwet_max = 0.5); "" catch err; err.msg end
        @test occursin("swash_pwet_max", e) && occursin("removed", e)
        dir = mktempdir(); p = joinpath(dir, "creep.cshore")
        write(p, """
        mode = "extended"
        [options]
        iprofl = 1
        icreep = 1
        [grid]
        dx = 5.0
        dx_fine = 0.0
        [bathymetry]
        x = [0.0, 200.0, 300.0]
        z = [-6.0, 0.0, 5.0]
        friction = 0.015
        hardbottom_z = -9.0
        [sediment]
        d50 = 2.5e-4
        [slopes.creep]
        D_base = 2.0
        swash_pwet_max = 0.5
        [boundary]
        timebc = [0.0, 3600.0]
        hrmsbc = [1.0, 1.0]
        tpbc = [8.0, 8.0]
        swlbc = [0.0, 0.0]
        """)
        e = try read_config(p); "" catch err; err.msg end
        @test occursin("[slopes.creep] swash_pwet_max -> nothing", e)
        write(p, replace(read(p, String), "swash_pwet_max = 0.5\n" => ""))
        @test read_config(p).user.bed.slopes.creep.D_base == 2.0
    end

    @testset "validate rejects nonsense" begin
        bad = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4), slopes = SlopeRelaxationConfig(tanphi_dry = -0.5)), mode = :extended
        )
        @test_throws ArgumentError initialize_state(bad)
    end

    function step_state(; tanphi = 0.63, tanphi_dry = 0.0, wet::Bool)
        cfg = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, tanphi = tanphi), slopes = SlopeRelaxationConfig(tanphi_dry = tanphi_dry)), mode = :extended
        )
        st = initialize_state(cfg)
        jm = st.jmax[1]
        st.zb[1:jm, 1] .= 0.0
        st.zb[21:jm, 1] .= 4.0
        st.bed_mass[1:jm, 1, :] .= 1.0e3
        st.swldep[1:jm, 1] .= wet ? 1.0 : -1.0
        cfg, st, jm
    end
    vol(st, jm) = sum(st.zb[1:jm, 1] .* st.dxc[1:jm])
    maxslope(st, jm) = maximum(abs.(diff(st.zb[1:jm, 1])) ./ st.dxf[1:jm-1])

    @testset "underwater pass limits slope to tanphi and conserves volume" begin
        cfg, st, jm = step_state(tanphi = 0.63, wet = true)
        v0 = vol(st, jm); @test maxslope(st, jm) > 0.63
        CSHORE.apply_underwater_avalanche!(st, cfg, 1)
        @test maxslope(st, jm) <= 0.63 + 1e-9
        @test isapprox(vol(st, jm), v0; atol = 1e-9)
    end

    @testset "underwater pass does nothing in the air; dry pass does nothing when off" begin
        cfg, st, jm = step_state(tanphi = 0.63, wet = false)
        zb0 = copy(st.zb[1:jm, 1])
        CSHORE.apply_underwater_avalanche!(st, cfg, 1)
        @test st.zb[1:jm, 1] == zb0
        CSHORE.apply_subaerial_avalanche!(st, cfg, 1)
        @test st.zb[1:jm, 1] == zb0
    end

    @testset "dry pass limits slope to tanphi_dry" begin
        cfg, st, jm = step_state(tanphi_dry = 0.5, wet = false)
        v0 = vol(st, jm)
        CSHORE.apply_subaerial_avalanche!(st, cfg, 1)
        @test maxslope(st, jm) <= 0.5 + 1e-9
        @test isapprox(vol(st, jm), v0; atol = 1e-9)
    end

    @testset "a face on the floor relaxes PARTIALLY, conserving volume" begin
        cfg, st, jm = step_state(tanphi = 0.63, wet = true)
        st.zb_hard[1:jm, 1] .= st.zb[1:jm, 1] .- 0.3
        v0 = vol(st, jm); s0 = maxslope(st, jm)
        CSHORE.apply_underwater_avalanche!(st, cfg, 1)
        @test maxslope(st, jm) < s0
        @test maxslope(st, jm) > 0.63
        @test isapprox(vol(st, jm), v0; atol = 1e-9)
        @test all(st.zb[1:jm, 1] .>= st.zb_hard[1:jm, 1] .- 1e-12)
        @test st.zb[21, 1] ≈ st.zb_hard[21, 1] atol = 1e-12
        zb1 = copy(st.zb[1:jm, 1])
        CSHORE.apply_underwater_avalanche!(st, cfg, 1)
        @test st.zb[1:jm, 1] == zb1
    end

    @testset "one thaw gate: a frozen source cannot fail, a frozen receiver can still receive" begin
        nw = 4; tt = collect(0.0:3600.0:(nw - 1) * 3600.0)
        cfg = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = tt, tp = fill(6.0, nw), hrms = fill(1.2, nw), swl = fill(0.2, nw), thermal = ThermalForcing(time = tt, T_air = fill(5.0, nw), T_water = fill(4.0, nw))),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4), slopes = SlopeRelaxationConfig(min_thaw = 0.5)),
            thermal = Thermal(), mode = :extended
        )
        st = initialize_state(cfg); jm = st.jmax[1]
        st.zb[1:jm, 1] .= 0.0; st.zb[21:jm, 1] .= 4.0
        st.bed_mass[1:jm, 1, :] .= 1.0e3
        st.swldep[1:jm, 1] .= 1.0
        st.zb_hard[1:jm, 1] .= -100.0
        st.thermal.ALT .= 2.0
        st.thermal.ALT[21] = 0.1
        zb0 = copy(st.zb[1:jm, 1])
        CSHORE.apply_underwater_avalanche!(st, cfg, 1)
        @test st.zb[1:jm, 1] == zb0
        st.thermal.ALT[21] = 2.0; st.thermal.ALT[20] = 0.1
        CSHORE.apply_underwater_avalanche!(st, cfg, 1)
        @test st.zb[20, 1] > 0.0
        @test maxslope(st, jm) <= 0.63 + 1e-9
    end

    @testset "min_thaw is the one gate" begin
        c = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4), slopes = SlopeRelaxationConfig(min_thaw = 0.05, creep = DiffusionConfig(D_base = 1.0))), mode = :extended
        )
        @test c.user.bed.slopes.min_thaw == 0.05
        @test_throws ArgumentError initialize_state(configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4), slopes = SlopeRelaxationConfig(min_thaw = -1.0)), mode = :extended
        ))
    end

    @testset "one zone classifier" begin
        cfg = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4), slopes = SlopeRelaxationConfig(min_thaw = 0.0, creep = DiffusionConfig(
                        wet_critical_angle_deg = rad2deg(0.3), swash_buffer_cells = 2))), mode = :extended
        )
        st = initialize_state(cfg); jm = st.jmax[1]
        st.swldep[1:jm, 1] .= -1.0; st.swldep[1:10, 1] .= 1.0
        st.pwet .= 0.0; st.pwet[11:14] .= 0.5
        zones = Vector{CSHORE.SlopeZone}(undef, jm)
        CSHORE.classify_slope_zones!(zones, st, cfg, 1)
        @test all(zones[1:10] .== CSHORE.ZONE_SUBMERGED)
        @test all(zones[11:16] .== CSHORE.ZONE_SWASH)
        @test all(zones[17:jm] .== CSHORE.ZONE_DRY)
        cfg2 = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4), slopes = SlopeRelaxationConfig()), mode = :extended
        )
        CSHORE.classify_slope_zones!(zones, st, cfg2, 1)
        @test all(zones[11:jm] .== CSHORE.ZONE_DRY)
    end
    @testset "bed mass moves through the stack: totals invariant, source composition delivered" begin
        gs = [2.5e-4, 1.0e-2]
        mf = MultifractionConfig(grain_sizes = gs, nlayers = 3, layer_thickness = 0.1,
                                 initial_fractions = [0.5, 0.5])
        cfg = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), allow_unbounded = true, composition = BedComposition(grain_sizes = gs, nlayers = 3, layer_thickness = 0.1, fractions = [0.5, 0.5])),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, tanphi = 0.63), slopes = SlopeRelaxationConfig()), mode = :extended
        )
        st = initialize_state(cfg); jm = st.jmax[1]
        st.zb[1:jm, 1] .= 0.0; st.zb[21:jm, 1] .= 4.0
        st.swldep[1:jm, 1] .= 1.0
        nominal = sum(st.bed_mass[1, :, :])
        st.bed_mass[21:jm, :, 1] .= 0.0; st.bed_mass[21:jm, :, 2] .= nominal / 3
        st.bed_mass[1:20, :, 2]  .= 0.0; st.bed_mass[1:20, :, 1]  .= nominal / 3
        CSHORE.apply_underwater_avalanche!(st, cfg, 1)
        tots = [sum(st.bed_mass[j, :, :]) for j in 1:jm]
        @test maximum(abs.(tots .- nominal)) < 1e-9 * nominal
        @test st.bed_mass[20, 1, 2] > 0.5 * sum(st.bed_mass[20, 1, :])
        @test st.zb[20, 1] > 0.0 && st.zb[21, 1] < 4.0
    end

    @testset "a full run with failures keeps the stack invariant (was ~700 kg/m2 drift)" begin
        x2 = collect(0.0:5.0:300.0)
        stepz = [xi < 100 ? -6.0 : (xi < 200 ? -2.0 + 2.0 * ((xi - 100) / 100) : (xi - 200) * 0.05) for xi in x2]
        cfg = configure(
            initial = InitialConditions(dx = 5.0, x = x, allow_unbounded = true, z = stepz, hardbottom_z = -50.0),
            forcing = Forcing(time = t, tp = fill(6.0, nwin), hrms = fill(1.2, nwin), swl = fill(0.2, nwin)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4)), mode = :extended
        )
        st = run_simulation!(cfg); jm = st.jmax[1]
        tots = [sum(st.bed_mass[j, :, :]) for j in 1:jm]
        @test maximum(abs.(tots .- tots[1])) < 1e-9 * tots[1]
        t = CSHORE.mass_budget_terms(st, cfg, 1)
        @test t.stack_drift < 1e-9
    end
end

@testset "creep angles are in degrees; radian names rejected" begin
    d = DiffusionConfig()
    @test d.critical_angle_deg ≈ rad2deg(0.7)
    @test deg2rad(d.critical_angle_deg) == 0.7
    err = try DiffusionConfig(critical_slope = 1.0); nothing catch e; e end
    @test err isa ArgumentError && occursin("critical_angle_deg", err.msg) && occursin("57.2958", err.msg)
    @test_throws ArgumentError DiffusionConfig(wet_critical_slope = 0.3)
    @test_throws ArgumentError CSHORE._build_diffusion_config(Dict{String,Any}("critical_slope" => 1.0))
    @test CSHORE._build_diffusion_config(Dict{String,Any}("critical_angle_deg" => 35.0)).critical_angle_deg == 35.0
end
