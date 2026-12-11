using Test, CSHORE

@testset "configure" begin
    x = collect(0.0:5.0:300.0)
    z = [xi < 200 ? -6.0 + 6.0 * (xi / 200) : (xi - 200) * 0.05 for xi in x]
    nwin = 8; t = collect(0.0:3600.0:(nwin - 1) * 3600.0)
    hr = fill(1.2, nwin); tp = fill(6.0, nwin); swl = fill(0.2, nwin)
    Ta = fill(6.0, nwin); Tw = fill(3.0, nwin); vbc = fill(0.3, nwin)
    sed = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4)
    creep = DiffusionConfig(D_base = 0.5, critical_angle_deg = rad2deg(1.0))
    gs = [2.5e-4, 2.0e-3]; fr = [0.6, 0.4]
    res(cfg) = (st = run_simulation!(cfg); jm = st.jmax[1]; (st.zb[1:jm, 1], st.bed_mass[1:jm, :, :], st.zb_hard[1:jm, 1]))
    feq(a, b) = typeof(a) == typeof(b) && all(getfield(a, f) == getfield(b, f) for f in fieldnames(typeof(a)))
    function deq(a, b)
        a === b && return true
        (a === nothing && b isa AbstractVector && all(iszero, b)) && return true
        (b === nothing && a isa AbstractVector && all(iszero, a)) && return true
        typeof(a) == typeof(b) || return false
        a isa Number && return isequal(a, b)
        a isa AbstractArray && return size(a) == size(b) && all(deq(x, y) for (x, y) in zip(a, b))
        a isa Symbol && return a == b
        isstructtype(typeof(a)) && !isempty(fieldnames(typeof(a))) && return all(deq(getfield(a, f), getfield(b, f)) for f in fieldnames(typeof(a)))
        return isequal(a, b)
    end
    function same_categories(legacy, new; skip_initial = Symbol[])
        ok = true
        for c in (:forcing, :bed, :hydro, :thermal, :vegetation, :aeolian, :groundwater, :structures, :numerics)
            deq(getfield(legacy.user, c), getfield(new.user, c)) || (println("  category mismatch in ", c); ok = false)
        end
        for f in fieldnames(InitialConditions)
            f in skip_initial && continue
            deq(getfield(legacy.user.initial, f), getfield(new.user.initial, f)) || (println("  mismatch in initial.", f); ok = false)
        end
        ok
    end

    @testset "full-feature run: thermal + current + creep + 2 fractions" begin
        legacy = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), hardbottom_z = -20.0, composition = BedComposition(grain_sizes = gs, fractions = fr), T_init = -3.0, T_lower = -2.0),
            forcing = Forcing(time = t, hrms = hr, tp = tp, swl = swl, current = CurrentInput(time = t, vbc = vbc), thermal = ThermalForcing(time = t, T_air = Ta, T_water = Tw)),
            bed = Bed(friction = 0.03, sediment = sed, slopes = SlopeRelaxationConfig(tanphi_dry = 0.7, min_thaw = 0.05, creep = creep), transport = TransportOptions(formula = :soulsby_vanrijn, svr_scale = 0.5)),
            hydro = Hydrodynamics(breaking = Breaking(method = :ruessink2003, a = 0.76, b = 0.29, min = 0.35, max = 0.90), angle = true, v_transport = true),
            thermal = Thermal(moisture = 0.5),
            numerics = Numerics(max_dzb_per_step = 0.005, n_composition_smooth = 4, thermal_nz = 40, thermal_dz = 0.05), mode = :extended
        )
        new = configure(
            initial = InitialConditions(x = x, z = z, dx = 5.0, hardbottom_z = -20.0,
                        composition = BedComposition(grain_sizes = gs, fractions = fr),
                        T_init = -3.0, T_lower = -2.0),
            forcing = Forcing(time = t, hrms = hr, tp = tp, swl = swl,
                        current = CurrentInput(time = t, vbc = vbc),
                        thermal = ThermalForcing(time = t, T_air = Ta, T_water = Tw)),
            bed = Bed(friction = 0.03, sediment = sed,
                      transport = TransportOptions(formula = :soulsby_vanrijn, svr_scale = 0.5),
                      slopes = SlopeRelaxationConfig(tanphi_dry = 0.7, min_thaw = 0.05, creep = creep)),
            hydro = Hydrodynamics(breaking = Breaking(method = :ruessink2003), angle = true, v_transport = true),
            thermal = Thermal(moisture = 0.5),
            numerics = Numerics(thermal_nz = 40, thermal_dz = 0.05, max_dzb_per_step = 0.005,
                                n_composition_smooth = 4), mode = :extended)
        @test feq(CSHORE.legacy_option_flags(new), CSHORE.legacy_option_flags(legacy))
        @test feq(CSHORE.multifraction(new.user), CSHORE.multifraction(legacy.user))
        @test feq(CSHORE.thermal_config(new.user), CSHORE.thermal_config(legacy.user))
        @test feq(new.user.bed.slopes, legacy.user.bed.slopes)
        a = res(legacy); b = res(new)
        @test a[1] == b[1] && a[2] == b[2] && a[3] == b[3]
        @test same_categories(legacy, new)
    end

    @testset "fixed bed is Bed(friction) with no sediment" begin
        legacy = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z)),
            forcing = Forcing(time = t, hrms = hr, tp = tp, swl = swl),
            bed = Bed(friction = 0.14, morphodynamic = false), mode = :extended
        )
        new = configure(initial = InitialConditions(x = x, z = z, dx = 5.0),
                        forcing = Forcing(time = t, hrms = hr, tp = tp, swl = swl), bed = Bed(friction = 0.14), mode = :extended)
        @test !CSHORE.is_morphodynamic(new.user)
        @test res(legacy)[1] == res(new)[1]
        @test same_categories(legacy, new)
    end

    @testset "the arctic recipe file equals the explicit call" begin
        include(joinpath(@__DIR__, "..", "examples", "julia", "setups.jl"))
        ic = InitialConditions(x = x, z = z, dx = 5.0, hardbottom_z = -20.0)
        f = Forcing(time = t, hrms = hr, tp = tp, swl = swl)
        new = arctic_gravel_beach_setup(ic, f)
        legacy = configure(
            initial = InitialConditions(dx = 5.0, x = x, z = copy(z), hardbottom_z = -20.0),
            forcing = Forcing(time = t, hrms = hr, tp = tp, swl = swl),
            bed = Bed(friction = 0.14, sediment = SedimentConfig(d50 = 5.0e-3, effb = 1.8e-5, efff = 9.0e-4), slopes = SlopeRelaxationConfig(tanphi_dry = 0.70)), mode = :extended
        )
        @test feq(CSHORE.sediment(new.user), CSHORE.sediment(legacy.user)) && feq(new.user.bed.slopes, legacy.user.bed.slopes)
        @test res(legacy)[1] == res(new)[1]
    end

    @testset "what used to be silent is now an error" begin
        ic = InitialConditions(x = x, z = z, dx = 5.0, hardbottom_z = -20.0)
        f = Forcing(time = t, hrms = hr, tp = tp, swl = swl)
        @test_throws ArgumentError configure(initial = ic, forcing = f, mode = :extended)
        @test_throws ArgumentError configure(initial = ic, forcing = f, bed = Bed(friction = 0.03, sediment = sed),
                                             thermal = Thermal(), mode = :extended)
        @test_throws ArgumentError configure(initial = ic, forcing = f, bed = Bed(friction = 0.03),
                                             aeolian = Aeolian(kernel = AeolianConfig(vegetation = DensityVegetation(vegrho = zeros(length(x))))), mode = :extended)
        @test_throws ArgumentError CSHORE._with(configure(initial = ic, forcing = f, bed = Bed(friction = 0.03), mode = :extended); nonsense = 1)
    end

    @testset "auto refine band and Output" begin
        ic = InitialConditions(x = x, z = z, dx = 5.0, dx_fine = 1.0, hardbottom_z = -20.0)
        f = Forcing(time = t, hrms = hr, tp = tp, swl = swl)
        x0, x1 = auto_refine_band(ic, f)
        @test x[1] <= x0 < x1 <= x[end]
        @test z[findfirst(>=(x0 + ic.transition_length), x)] >= minimum(swl) - sqrt(2) * 1.2 / 0.78 - 1e-9
        cfg = configure(initial = ic, forcing = f, bed = Bed(friction = 0.03, sediment = sed), mode = :extended)
        @test cfg.grid.dx_fine == 1.0 && isfinite(cfg.grid.refine_x0)
        st = run_simulation!(cfg, Output(interval_s = 7200.0))
        @test st.time == t[end]
        @test_throws ArgumentError configure(initial = InitialConditions(x = x, z = z, dx = 5.0, dx_fine = 1.0,
                                             refine = :manual), forcing = f, bed = Bed(friction = 0.03), mode = :extended)
    end
    @testset "Aeolian() is a runnable default" begin
        @test AeolianConfig().vegetation isa ContourVegetation
        ic = InitialConditions(x = x, z = z, dx = 5.0, hardbottom_z = -20.0)
        f = Forcing(time = t, hrms = hr, tp = tp, swl = swl,
                    wind = WindForcing(time = t, w10 = fill(12.0, nwin), wangle = fill(15.0, nwin)))
        cfg = configure(initial = ic, forcing = f, bed = Bed(friction = 0.03, sediment = sed), aeolian = Aeolian(),
                        numerics = Numerics(mass_budget_check = :error), mode = :extended)
        @test CSHORE.has_aeolian(cfg.user) && cfg.user.forcing.wind !== nothing
        @test cfg.user.aeolian !== nothing
        st = run_simulation!(cfg)
        @test st.time == t[end]
        b = CSHORE.mass_budget_terms(st, cfg, 1)
        @test b.export_aeolian ≈ st.ae_loss_landward / sed.sporo1 rtol = 1e-12
        @test b.export_aeolian > 0.05 && abs(b.residual) < 1e-9
    end
    @testset "vegetation is stated once: Vegetation.cover feeds the aeolian kernel" begin
        ic = InitialConditions(x = x, z = z, dx = 5.0, hardbottom_z = -20.0)
        f = Forcing(time = t, hrms = hr, tp = tp, swl = swl,
                    wind = WindForcing(time = t, w10 = fill(12.0, nwin), wangle = fill(15.0, nwin)))
        cov = DensityVegetation(vegrho = fill(0.4, length(x)))
        cfg = configure(initial = ic, forcing = f, bed = Bed(friction = 0.03, sediment = sed),
                        vegetation = Vegetation(cover = cov), aeolian = Aeolian(), mode = :extended)
        @test CSHORE.aeolian_kernel(cfg.user).vegetation === cfg.user.vegetation.cover
        @test CSHORE.aeolian_kernel(cfg.user).vegetation isa DensityVegetation && all(==(0.4), CSHORE.aeolian_kernel(cfg.user).vegetation.vegrho)
        @test CSHORE.veg_mode(cfg.user) == 0
        @test !isdefined(CSHORE, :SwashPatchConfig)
        @test_throws ArgumentError configure(initial = ic, forcing = f, bed = Bed(friction = 0.03, sediment = sed),
                        vegetation = Vegetation(cover = cov),
                        aeolian = Aeolian(kernel = AeolianConfig(vegetation = DensityVegetation(vegrho = zeros(length(x))))), mode = :extended)
    end

    @testset ".cshore [wave_nonlinearity] section turns nonlinearity on" begin
        dir = mktempdir()
        xs = collect(0.0:5.0:200.0)
        open(joinpath(dir, "bathy.csv"), "w") do io
            println(io, "x,z"); for x in xs; println(io, x, ",", -4.0 + 5.0 * x / 200); end
        end
        open(joinpath(dir, "bc.csv"), "w") do io
            println(io, "time,hrms,tp,swl"); for t in (0.0, 3600.0); println(io, t, ",0.8,8.0,0.0"); end
        end
        base = """
        [grid]
        dx = 5.0
        [bathymetry]
        file = "bathy.csv"
        friction = 0.015
        hardbottom_z = -10.0
        [boundary]
        bc_file = "bc.csv"
        [options]
        iprofl = 1
        [sediment]
        d50 = 0.0003
        """
        rd(extra) = (p = joinpath(dir, "c.cshore"); write(p, base * extra); CSHORE.read_cshorejl(p; mode = :extended))
        rdf(v, extra) = (p = joinpath(dir, "c.cshore"); write(p, replace(base, "iprofl = 1" => "iprofl = 1\niasym = $v") * extra); CSHORE.read_cshorejl(p; mode = :extended))
        nl_on  = CSHORE.nonlinearity(rdf(1, "[wave_nonlinearity]\nclosure = \"ruessink\"\nskewness = 0.3\n"))
        nl_off = CSHORE.nonlinearity(rdf(0, "[wave_nonlinearity]\nskewness = 0.3\n"))
        @test nl_on.enabled && nl_on.skewness == 0.3 && nl_on.closure === :ruessink
        @test !nl_off.enabled
        @test_throws ArgumentError rd("[wave_nonlinearity]\nskewness = 0.3\n")
        @test_throws ArgumentError rdf(1, "")
        @test_throws ArgumentError rdf(1, "[wave_nonlinearity]\nenabled = true\n")
        p2 = joinpath(dir, "legacy.cshore")
        write(p2, "facSK = 0.3\n" * replace(base, "iprofl = 1" => "iprofl = 1\niasym = 1"))
        err = try CSHORE.read_cshorejl(p2; mode = :extended); nothing catch e; e end
        @test err isa ArgumentError && occursin("[wave_nonlinearity] skewness", err.msg) &&
              occursin("migrate_cshore_config", err.msg)
        @test Base.CoreLogging.with_logger(() -> CSHORE.migrate_cshore_config(p2; backup = false),
                                           Base.CoreLogging.NullLogger())
        @test CSHORE.nonlinearity(CSHORE.read_cshorejl(p2; mode = :extended)) == nl_on
    end

    @testset ".cshore [breaking] section" begin
        dir = mktempdir()
        xs = collect(0.0:5.0:200.0)
        open(joinpath(dir, "bathy.csv"), "w") do io
            println(io, "x,z"); for x in xs; println(io, x, ",", -4.0 + 5.0 * x / 200); end
        end
        open(joinpath(dir, "bc.csv"), "w") do io
            println(io, "time,hrms,tp,swl"); for t in (0.0, 3600.0); println(io, t, ",0.8,8.0,0.0"); end
        end
        base = "[grid]\ndx = 5.0\n[bathymetry]\nfile = \"bathy.csv\"\nfriction = 0.015\nhardbottom_z = -10.0\n" *
               "[boundary]\nbc_file = \"bc.csv\"\n[options]\niprofl = 1\n[sediment]\nd50 = 0.0003\n"
        rd(txt) = (p = joinpath(dir, "c.cshore"); write(p, txt); CSHORE.read_cshorejl(p; mode = :extended))
        b = rd(base * "[breaking]\ngamma = 0.8\nmethod = \"ruessink2003\"\nmin = 0.4\nsr_slope = 4.2\ndelay = 0.5\n").user.hydro.breaking
        @test b.gamma == 0.8 && b.method === :ruessink2003 && b.min == 0.4 && b.sr_slope == 4.2 && b.delay == 0.5
        @test rd(base).user.hydro.breaking == CSHORE.Breaking()
        @test_throws ArgumentError rd("gamma = 0.8\n" * base)
        mig(txt) = (p = joinpath(dir, "m.cshore"); write(p, txt);
                    Base.CoreLogging.with_logger(() -> CSHORE.migrate_cshore_config(p; backup = false),
                                                 Base.CoreLogging.NullLogger());
                    CSHORE.read_cshorejl(p; mode = :extended).user.hydro.breaking)
        m1 = mig("gamma = 0.8\ngamma_method = \"ruessink2003\"\nbreaker_delay = 0.5\n" * base)
        @test m1.gamma == 0.8 && m1.method === :ruessink2003 && m1.delay == 0.5
        @test mig("gamma = 0.8\n" * base * "[breaking]\ngamma = 0.7\n").gamma == 0.7
    end

    @testset "retired .cshore spellings: refused, and migrated to the same config" begin
        dir = mktempdir()
        open(joinpath(dir, "bathy.csv"), "w") do io
            println(io, "x,z"); for x in 0.0:5.0:200.0; println(io, x, ",", -4.0 + 5.0 * x / 200); end
        end
        open(joinpath(dir, "bc.csv"), "w") do io
            println(io, "time,hrms,tp,swl"); for t in (0.0, 3600.0); println(io, t, ",0.8,8.0,0.0"); end
        end
        common = "[bathymetry]\nfile = \"bathy.csv\"\nfriction = 0.015\n[boundary]\nbc_file = \"bc.csv\"\n" *
                 "[sediment]\nd50 = 0.0003\n"
        old = "scour_floor_z = -10.0\nfacSK = 0.4\nfacAS = 0.2\ngamma_method = \"ruessink2003\"\ngamma_min = 0.4\n" *
              "breaker_delay = 0.3\nmax_dzb_per_step = 0.05\ndzb_dt_control = false\nmin_substep_s = 2.0\n" *
              "morph_diffusion = 0.01\nswash_taper_h = 0.0\n[grid]\ndx = 5.0\ngamma = 0.7\n" *
              "[options]\niprofl = 1\niasym = 1\n" * common
        new = "[grid]\ndx = 5.0\n[options]\niprofl = 1\niasym = 1\n" * replace(common, "friction = 0.015\n" => "friction = 0.015\nhardbottom_z = -10.0\n") *
              "[wave_nonlinearity]\nclosure = \"ruessink\"\nskewness = 0.4\nasymmetry = 0.2\n" *
              "[breaking]\ngamma = 0.7\nmethod = \"ruessink2003\"\nmin = 0.4\ndelay = 0.3\n" *
              "[limiters]\ndzb = 0.05\ndzb_mode = \"clip\"\nmin_substep_s = 2.0\n"
        po = joinpath(dir, "old.cshore"); pn = joinpath(dir, "new.cshore")
        write(po, old); write(pn, new)
        err = try CSHORE.read_cshorejl(po; mode = :extended); nothing catch e; e end
        @test err isa ArgumentError
        for k in ("facSK", "facAS", "gamma_method", "gamma_min", "breaker_delay", "[grid] gamma",
                  "max_dzb_per_step", "dzb_dt_control", "min_substep_s", "morph_diffusion", "swash_taper_h")
            @test occursin(k, err.msg)
        end
        @test Base.CoreLogging.with_logger(() -> CSHORE.migrate_cshore_config(po), Base.CoreLogging.NullLogger())
        @test isfile(po * ".bak")
        a = CSHORE.read_cshorejl(po; mode = :extended); b = CSHORE.read_cshorejl(pn; mode = :extended)
        @test same_categories(a, b)
        @test CSHORE.nonlinearity(a) == CSHORE.nonlinearity(b)
        @test !occursin("morph_diffusion", read(po, String))
        pl = joinpath(dir, "lim.cshore"); write(pl, "[limiters]\nmorph_diffusion = 0.01\n" * common)
        e2 = try CSHORE.read_cshorejl(pl; mode = :extended); nothing catch e; e end
        @test e2 isa ArgumentError && occursin("morph_diffusion -> nothing (removed)", e2.msg)
        @test_throws MethodError Numerics(morph_diffusion = 0.01)
        th = Dict{String,Any}("thermal" => Dict{String,Any}("alt_slope_projection" => true, "alt_slope_factor_max" => 4.0))
        CSHORE._move_retired_keys!(th)
        @test th["thermal"] == Dict("alt_lateral_max" => 4.0)
        sw = Dict{String,Any}("thermal" => Dict{String,Any}("active" => false, "moisture" => 0.5),
                              "face_reflect" => Dict{String,Any}("enabled" => true),
                              "wave_nonlinearity" => Dict{String,Any}("skewness" => 0.3),
                              "boundary" => Dict{String,Any}("wind_file" => "w.csv"),
                              "diffusion" => Dict{String,Any}("active" => true, "D_base" => 0.03, "critical_slope" => 1.0, "thermal_control" => true),
                              "sediment" => Dict{String,Any}("d50" => 3e-4, "tanphi_dry" => 1.0),
                              "hydrodynamics" => Dict{String,Any}("swash_zone" => false))
        CSHORE._move_retired_keys!(sw)
        @test sw["options"] == Dict("ithermal" => 0, "iface_reflect" => 1, "iasym" => 1, "iwind" => 1, "icreep" => 1, "iover" => 0)
        @test sw["thermal"] == Dict("moisture" => 0.5) && !haskey(sw["face_reflect"], "enabled")
        @test !haskey(sw, "diffusion") && !haskey(sw["sediment"], "tanphi_dry")
        @test sw["slopes"]["tanphi_dry"] == 1.0 && sw["slopes"]["creep"]["D_base"] == 0.03 &&
              sw["slopes"]["creep"]["critical_angle_deg"] ≈ rad2deg(1.0) && !haskey(sw["slopes"]["creep"], "thermal_control")
        @test !Base.CoreLogging.with_logger(() -> CSHORE.migrate_cshore_config(pn), Base.CoreLogging.NullLogger())
    end
end
