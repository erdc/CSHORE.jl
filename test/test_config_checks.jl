using Test, CSHORE

@testset "configure input checks" begin
    x = collect(0.0:2.0:300.0); z = @. -6.0 + 0.03x
    t = collect(0.0:3600.0:6 * 3600.0); n = length(t)
    ic = InitialConditions(x = x, z = z, dx = 2.0, hardbottom_z = -9.0)
    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3))
    fo(; kw...) = Forcing(; time = t, hrms = fill(1.2, n), tp = fill(8.0, n), swl = zeros(n), kw...)
    msg(f) = try f(); "" catch e; e isa ArgumentError ? e.msg : rethrow() end

    @testset "fortran_equivalent refuses what cshore.f does not have" begin
        ext = configure(initial = ic, forcing = fo(), bed = bed, mode = :extended,
                        hydro = Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = true),
                                              face_reflect = FaceReflectConfig()),
                        numerics = Numerics(min_substep_s = 5.0, calm_window_hrms = 0.3))
        m = msg(() -> fortran_equivalent(ext))
        for k in ("Hydrodynamics.nonlinearity", "Hydrodynamics.face_reflect", "Numerics.min_substep_s",
                  "Numerics.calm_window_hrms")
            @test occursin(k, m)
        end
        @test_throws ArgumentError fortran_equivalent(ext.user)
        mapped = configure(initial = ic, forcing = fo(), bed = bed, mode = :extended,
                           hydro = Hydrodynamics(breaking = Breaking(method = :ruessink2003, delay = 0.2)),
                           numerics = Numerics(max_dzb_per_step = 0.05),
                           solver = Solver(implicit_slope = false))
        fe = fortran_equivalent(mapped)
        @test fe.user.mode === :cshore_f && fe.user.hydro.breaking.method === :constant
        @test fe.grid == configure(initial = ic, forcing = fo(), bed = bed).grid
    end

    @testset "default mode: no field-mode wset, no windcd" begin
        @test occursin("Forcing.wset", msg(() -> configure(initial = ic, forcing = fo(wset = fill(0.3, n)), bed = bed)))
        @test_throws ArgumentError fortran_equivalent(configure(initial = ic, forcing = fo(wset = fill(0.3, n)), bed = bed,
                                                                mode = :extended))
        @test configure(initial = ic, forcing = fo(wset = zeros(n)), bed = bed).boundary.wsetbc == zeros(n)
        lab = configure(initial = ic, forcing = fo(wset = fill(0.05, n), lab_units = true), bed = bed)
        @test lab.user.mode === :cshore_f && lab.boundary.wsetbc == fill(0.05, n)
        w = WindForcing(time = t, w10 = fill(15.0, n), wangle = zeros(n), windcd = zeros(n))
        @test occursin("WindForcing.windcd", msg(() -> configure(initial = ic, forcing = fo(wind = w), bed = bed)))
        @test configure(initial = ic, forcing = fo(wind = w), bed = bed, mode = :extended).boundary.windcd == zeros(n)
        w0 = WindForcing(time = t, w10 = fill(15.0, n), wangle = zeros(n))
        @test isempty(configure(initial = ic, forcing = fo(wind = w0), bed = bed).boundary.windcd)
    end

    @testset "forcing series are checked when the run is built" begin
        for (k, v) in ((:hrms, fill(1.2, n - 2)), (:hrms, fill(1.2, n + 1)), (:tp, fill(8.0, n - 1)),
                       (:swl, zeros(n + 1)), (:wang, [10.0]), (:wset, zeros(n - 1)))
            for mode in (:cshore_f, :extended)
                m = msg(() -> configure(initial = ic, forcing = fo(; k => v), bed = bed, mode = mode))
                @test occursin("Forcing.$k has $(length(v)) values", m)
            end
        end
        h = fill(1.2, n); h[3] = NaN
        @test occursin("Forcing.hrms must be finite", msg(() -> configure(initial = ic, forcing = fo(hrms = h), bed = bed)))
        @test occursin("Forcing.time must not decrease", msg(() -> configure(initial = ic, forcing = fo(time = reverse(t)), bed = bed)))
        tz = copy(t); tz[2] = tz[1]
        @test configure(initial = ic, forcing = fo(time = tz), bed = bed).user.mode === :cshore_f
        single(; kw...) = Forcing(; time = [0.0], hrms = [1.2], tp = [8.0], swl = [0.0], kw...)
        @test occursin("at least two", msg(() -> configure(initial = ic, forcing = single(), bed = bed)))
        @test occursin("t_end", msg(() -> configure(initial = ic, forcing = single(lab_units = true), bed = bed)))
        st = run_simulation!(configure(initial = ic, forcing = single(lab_units = true, t_end = 1800.0), bed = bed))
        @test st.time == 1800.0
        @test occursin("t_end", msg(() -> configure(initial = ic, forcing = fo(lab_units = true, t_end = 3600.0), bed = bed)))
        thf(; kw...) = ThermalForcing(; time = t, T_air = fill(2.0, n), T_water = fill(1.0, n), kw...)
        ext(; kw...) = msg(() -> configure(; initial = ic, bed = bed, mode = :extended, kw...))
        @test occursin("ThermalForcing.T_air must be finite",
                       ext(forcing = fo(thermal = thf(T_air = [i == 2 ? NaN : 2.0 for i in 1:n])), thermal = Thermal()))
        @test occursin("ThermalForcing.time must not decrease",
                       ext(forcing = fo(thermal = thf(time = reverse(t))), thermal = Thermal()))
        @test occursin("ThermalForcing.T_water has", ext(forcing = fo(thermal = thf(T_water = zeros(2))), thermal = Thermal()))
        @test occursin("TidalInput.detady has", ext(forcing = fo(tide = TidalInput(time = t, detady = zeros(n - 1)))))
        @test occursin("CurrentInput.vbc must be finite",
                       ext(forcing = fo(current = CurrentInput(time = t, vbc = fill(NaN, n)))))
        @test occursin("Structures.landward_swl has",
                       ext(forcing = fo(), hydro = Hydrodynamics(transmission = true),
                           structures = Structures(landward_swl_mode = 1, landward_swl = zeros(n - 1))))
    end

    @testset "the automatic face band keeps a band the user placed" begin
        band(; kw...) = InitialConditions(; x = x, z = z, dx = 2.0, hardbottom_z = -9.0, kw...)
        cfg(i; b = bed) = configure(initial = i, forcing = fo(), bed = b, mode = :extended)
        old = CSHORE.DEFAULT_FACE_BAND[]; CSHORE.DEFAULT_FACE_BAND[] = true
        try
            for kw in ((; refine = :manual, refine_x0 = 150.0, refine_x1 = 250.0, transition_length = 20.0),
                       (; refine = :elevation, refine_z0 = 0.0, transition_length = 20.0),
                       (; refine = :elevation, refine_z0 = 0.0, refine_margin_landward = 2.0))
                @test cfg(band(; kw...)).grid == cfg(band(; dx_fine = 0.1, kw...)).grid
            end
            g = cfg(band(refine = :manual, refine_x0 = 150.0, refine_x1 = 250.0, transition_length = 20.0)).grid
            @test (g.dx_fine, g.refine_x0, g.refine_x1, g.transition_length) == (0.1, 150.0, 250.0, 20.0)
            a = cfg(band()).grid
            @test a.dx_fine == 0.1 && a.transition_length == 10.0 && a.refine_x1 == x[end]
            @test cfg(band(transition_length = 20.0)).grid.transition_length == 20.0
            @test cfg(band(transition_length = 20.0)).grid.refine_x0 == a.refine_x0 + 10.0 - 20.0
            @test occursin("dx_fine", msg(() -> cfg(band(refine = :manual, refine_x0 = 150.0, refine_x1 = 250.0);
                                                    b = Bed(friction = 0.015))))
        finally
            CSHORE.DEFAULT_FACE_BAND[] = old
        end
    end

    @testset "the node arrays are sized from the grid" begin
        xl = collect(0.0:10.0:2500.0); zl = @. -10.0 + 0.0048xl
        il(; kw...) = InitialConditions(; x = xl, z = zl, dx = 0.1, hardbottom_z = -12.0, kw...)
        f2 = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0])
        c = configure(initial = il(dx_fine = 0.0), forcing = f2, bed = Bed(friction = 0.015), mode = :extended)
        @test c.grid.nn >= length(CSHORE.generate_grid_nodes(c.grid, xl[1], xl[end])) == 25001
        st = run_simulation!(c)
        @test st.jmax[1] == 25001 && st.time == 3600.0
        @test occursin("mode = :extended", msg(() -> configure(initial = il(), forcing = f2, bed = Bed(friction = 0.015))))
        @test configure(initial = InitialConditions(x = xl, z = zl, dx = 1.0, hardbottom_z = -12.0), forcing = f2,
                        bed = Bed(friction = 0.015)).grid.nn == 20000
    end

    @testset "Output has no lab_units switch" begin
        @test :lab_units ∉ fieldnames(Output)
        @test occursin("Forcing(lab_units", msg(() -> Output(lab_units = true)))
        o = Output(outdir = "o", interval_s = 60.0, composition = false)
        @test (o.outdir, o.outfile, o.interval_s, o.composition, o.T_profile, o.transport) == ("o", nothing, 60.0, false, true, true)
    end

    @testset "Breaking.method is checked" begin
        brk(m) = msg(() -> configure(initial = ic, forcing = fo(), bed = bed, mode = :extended,
                                     hydro = Hydrodynamics(breaking = Breaking(method = m))))
        m = brk(:ruessink)
        @test occursin(":ruessink2003", m) && occursin(":steepness_sr", m) && occursin(":constant", m)
        @test all(isempty(brk(k)) for k in (:constant, :ruessink2003, :steepness_sr))
    end

    @testset "command line: output name and option values" begin
        @test CSHORE._default_outfile("cases/DUROS_7000308/") == "DUROS_7000308.nc"
        @test CSHORE._default_outfile("cases/DUROS_7000308") == "DUROS_7000308.nc"
        @test CSHORE._default_outfile("cases/case.cshore") == "case.nc"
        @test CSHORE._default_outfile(".") == basename(pwd()) * ".nc"
        @test_throws ArgumentError CSHORE._default_outfile("/")
        for opt in ("--outdir", "--outfile", "--interval")
            @test occursin("$opt needs a value", msg(() -> CSHORE._parse_cli_args(["case.cshore", opt])))
        end
        @test CSHORE._parse_cli_args(["case.cshore", "--outdir", "o", "--interval", "60"]) == ("case.cshore", "o", nothing, 60.0)
    end

    @testset "extended mode: wind directions across ±180°" begin
        alt = WindForcing(time = t, w10 = fill(15.0, n), wangle = [isodd(i) ? 170.0 : -170.0 for i in 1:n])
        e = configure(initial = ic, forcing = fo(wind = alt, window_mean = true), bed = bed, mode = :extended)
        @test all(cosd(a) ≈ -1.0 for a in e.boundary.wangle[1:n-1])
        own = WindForcing(time = [0.0, t[end]], w10 = fill(15.0, 2), wangle = [170.0, -160.0])
        e2 = configure(initial = ic, forcing = fo(wind = own), bed = bed, mode = :extended)
        @test cosd(e2.boundary.wangle[4]) ≈ cosd(185.0) && sind(e2.boundary.wangle[4]) ≈ sind(185.0)
        same = WindForcing(time = t, w10 = fill(15.0, n), wangle = [10.0 + 7.3i for i in 1:n])
        @test configure(initial = ic, forcing = fo(wind = same, window_mean = true), bed = bed, mode = :extended).boundary.wangle ==
              configure(initial = ic, forcing = fo(wind = same), bed = bed).boundary.wangle
        @test configure(initial = ic, forcing = fo(wind = alt), bed = bed).boundary.wangle[1:n-1] == zeros(n - 1)
    end
    @testset "one porosity: SedimentConfig.sporo1 and BedComposition.porosity" begin
        s7 = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3, sporo1 = 0.7))
        @test occursin("two porosities", msg(() -> configure(initial = ic, forcing = fo(), bed = s7, mode = :extended)))
        ic3 = InitialConditions(x = x, z = z, dx = 2.0, hardbottom_z = -9.0, composition = BedComposition(porosity = 0.3))
        @test configure(initial = ic3, forcing = fo(), bed = s7, mode = :extended) isa CSHORE.CshoreConfig
        @test configure(initial = ic, forcing = fo(), bed = s7) isa CSHORE.CshoreConfig
        dir = mktempdir()
        function rd(sed, mf)
            p = joinpath(dir, "por.cshore")
            write(p, """
            mode = "extended"
            [options]
            iprofl = 1
            [grid]
            dx = 2.0
            dx_fine = 0.0
            [bathymetry]
            x = [0.0, 200.0, 260.0, 300.0]
            z = [-6.0, 0.0, 3.0, 3.0]
            friction = 0.015
            hardbottom_z = -9.0
            [sediment]
            d50 = 3.0e-4
            $sed
            [multifraction]
            grain_sizes = [1.5e-4, 6.0e-4]
            initial_fractions = [0.5, 0.5]
            $mf
            [boundary]
            timebc = [0.0, 3600.0]
            hrmsbc = [1.0, 1.0]
            tpbc = [8.0, 8.0]
            swlbc = [0.0, 0.0]
            """)
            return read_config(p)
        end
        for (sed, mf) in (("porosity = 0.3", ""), ("", "porosity = 0.3"), ("porosity = 0.3", "porosity = 0.3"))
            c = rd(sed, mf)
            @test c.user.initial.composition.porosity == 0.3
            @test CSHORE.sediment(c.user).sporo1 ≈ 0.7
        end
        c = rd("", "")
        @test c.user.initial.composition.porosity == 0.4 && CSHORE.sediment(c.user).sporo1 == 0.6
        @test_throws ArgumentError rd("porosity = 0.3", "porosity = 0.4")
    end
    @testset "Vegetation.dynamics has no effect and is refused" begin
        cov = DensityVegetation(vegrho = fill(0.5, length(x)), alpha = 3.0)
        for mode in (:extended, :cshore_f)
            e = msg(() -> configure(initial = ic, forcing = fo(), bed = bed, mode = mode,
                                    vegetation = Vegetation(dynamics = true, cover = cov)))
            @test occursin("Vegetation.dynamics", e)
        end
        @test configure(initial = ic, forcing = fo(), bed = bed, mode = :extended,
                        vegetation = Vegetation(cover = cov)) isa CSHORE.CshoreConfig
        p = joinpath(mktempdir(), "vd.cshore")
        write(p, """
        mode = "extended"
        [options]
        iprofl = 0
        iveg_dynamics = 1
        [grid]
        dx = 2.0
        [bathymetry]
        x = [0.0, 200.0, 300.0]
        z = [-6.0, 0.0, 3.0]
        friction = 0.015
        [boundary]
        timebc = [0.0, 3600.0]
        hrmsbc = [1.0, 1.0]
        tpbc = [8.0, 8.0]
        swlbc = [0.0, 0.0]
        """)
        @test occursin("Vegetation.dynamics", msg(() -> read_config(p)))
        @test occursin("refused", msg(() -> configure(initial = ic, forcing = fo(), bed = bed, mode = :extended,
                                                      vegetation = Vegetation(dynamics = true, cover = cov))))
        @test occursin("refused", msg(() -> CSHORE._flat_to_categories(dx = 2.0, bathymetry_x = x, bathymetry_z = z,
                                       friction = 0.015, timebc = t, hrmsbc = fill(1.2, n), tpbc = fill(8.0, n),
                                       swlbc = zeros(n), options = CSHORE.OptionFlags(iprofl = 0, iveg_dynamics = 1))))
    end
    @testset "Thermal properties are checked" begin
        x = collect(0.0:2.0:100.0); z = [-3.0 + 0.08 * xi for xi in x]; t = [0.0, 3600.0, 7200.0]
        f = Forcing(time = t, hrms = fill(0.5, 3), tp = fill(6.0, 3), swl = zeros(3),
                    thermal = ThermalForcing(time = t, T_air = fill(5.0, 3), T_water = fill(2.0, 3)))
        mk(th) = configure(initial = InitialConditions(x = x, z = z, dx = 1.0), forcing = f,
                           bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)), thermal = th, mode = :extended)
        @test mk(Thermal()) isa CSHORE.CshoreConfig
        @test_throws ArgumentError mk(Thermal(moisture = -0.1))
        @test_throws ArgumentError mk(Thermal(moisture = 1.5))
        @test_throws ArgumentError mk(Thermal(k_frozen = 0.0))
    end
end

