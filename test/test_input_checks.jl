using Test, CSHORE, NCDatasets

const _IC_BATHY = """
    x = [0.0, 120.0, 215.0, 251.0, 300.0]
    z = [-7.0, -3.4, -1.0, 2.0, 5.5]
    friction = 0.015
    hardbottom_z = -12.0"""

const _IC_WAVES = """
    timebc = [0.0, 3600.0, 7200.0]
    hrmsbc = [1.0, 1.2, 1.0]
    tpbc = [8.0, 9.0, 8.0]"""

function _ic_case(body::AbstractString; files = Pair{String,String}[])
    d = mktempdir()
    for (n, s) in files
        write(joinpath(d, n), s)
    end
    p = joinpath(d, "case.cshore")
    write(p, body)
    return p
end

_ic_err(f) = try f(); nothing catch e; e end

function _ic_text(; options = "iprofl = 1", grid = "dx = 1.0", bathymetry = _IC_BATHY,
                  sediment = "d50 = 3.0e-4", boundary = _IC_WAVES, extra = "", root = "")
    return """
        $root
        [options]
        $options
        [grid]
        $grid
        [bathymetry]
        $bathymetry
        [sediment]
        $sediment
        [boundary]
        $boundary
        $extra
        """
end

@testset "CSV readers drop a UTF-8 byte-order mark" begin
    bom = "﻿"
    rows = "0,-7\r\n120,-3.4\r\n215,-1\r\n251,2\r\n300,5.5\r\n"
    waves = "0,0.8,7,0.3\r\n3600,1.3,8,0.8\r\n7200,1.0,8,0.5\r\n"
    bth = "file = \"b.csv\"\nfriction = 0.015\nhardbottom_z = -12.0"
    for (b, w) in (("x,z\r\n" * rows, "time,hrms,tp,swl\r\n" * waves), (rows, waves))
        p = _ic_case(_ic_text(bathymetry = bth, boundary = "bc_file = \"w.csv\"");
                     files = ["b.csv" => bom * b, "w.csv" => bom * w])
        u = read_config(p).user
        @test u.initial.x == [0.0, 120.0, 215.0, 251.0, 300.0]
        @test u.initial.z[1] == -7.0
        @test u.forcing.time == [0.0, 3600.0, 7200.0] && u.forcing.swl == [0.3, 0.8, 0.5]
    end
    d = mktempdir()
    write(joinpath(d, "params.txt"), bom * "nx = 10\n")
    @test CSHORE._parse_xbeach_params(joinpath(d, "params.txt"))["nx"] == "10"
end

@testset "CSV readers refuse empty fields and short rows" begin
    for (w, row) in (("time,hrms,tp,swl,wangle\n0,0.8,7,0.3,0\n3600,1.3,8,,10\n7200,1.8,9,1.4,0\n", "3600,1.3,8,,10"),
                     ("time,hrms,tp,swl\n0,0.8,7,0.3\n3600,1.3,8,0.8\n7200,1.8,9\n", "7200,1.8,9"),
                     ("time,hrms,tp,swl\n0,0.8,7,0.3\n3600,1.3,8,0.8\n7200,1.8,9,x\n", "7200,1.8,9,x"))
        p = _ic_case(_ic_text(boundary = "bc_file = \"w.csv\""); files = ["w.csv" => w])
        e = _ic_err(() -> read_config(p))
        @test e isa ArgumentError && occursin("w.csv", e.msg) && occursin(row, e.msg)
    end
    p = _ic_case(_ic_text(boundary = "bc_file = \"w.csv\"");
                 files = ["w.csv" => "time, hrms, tp\n0, 0.8, 7\n3600 , 1.3 ,8\n"])
    @test read_config(p).user.forcing.hrms == [0.8, 1.3]
end

@testset "bathymetry file columns by header; friction given once, >= 0, > 0 on a movable bed" begin
    xs = [0.0, 120.0, 215.0, 251.0, 300.0]; zs = [-7.0, -3.4, -1.0, 2.0, 5.5]
    csv(h, f) = (h === nothing ? "" : h * "\n") * join([f(i) for i in 1:5], "\n") * "\n"
    case(b; fr = "friction = 0.015") = _ic_case(_ic_text(bathymetry = "file = \"b.csv\"\n$fr\nhardbottom_z = -12.0");
                                                files = ["b.csv" => b])
    for (h, f) in (("x,z,d50_mm", i -> "$(xs[i]),$(zs[i]),0.3"), ("x,z,hardbottom", i -> "$(xs[i]),$(zs[i]),-12"),
                   ("x,y,z", i -> "$(xs[i]),5000,$(zs[i])"))
        e = _ic_err(() -> read_config(case(csv(h, f))))
        @test e isa ArgumentError && occursin("is not a bathymetry column", e.msg)
    end
    u = read_config(case(csv("z,x", i -> "$(zs[i]),$(xs[i])"))).user
    @test u.initial.x == xs && u.initial.z == zs && u.bed.friction == 0.015
    u = read_config(case(csv("x,z,friction", i -> "$(xs[i]),$(zs[i]),0.02"); fr = "")).user
    @test u.bed.friction == fill(0.02, 5)
    u = read_config(case(csv(nothing, i -> "$(xs[i]),$(zs[i]),0.02"); fr = "")).user
    @test u.bed.friction == fill(0.02, 5)
    e = _ic_err(() -> read_config(case(csv("x,z,friction", i -> "$(xs[i]),$(zs[i]),0.02"))))
    @test e isa ArgumentError && occursin("friction twice", e.msg)
    e = _ic_err(() -> read_config(case(csv(nothing, i -> "$(xs[i]),5000,$(zs[i])"); fr = "")))
    @test e isa ArgumentError && occursin("friction must be finite and >= 0", e.msg)
    e = _ic_err(() -> read_config(case(csv(nothing, i -> "$(xs[i]),$(zs[i]),0.01,4"))))
    @test e isa ArgumentError && occursin("no header", e.msg)
    zero_fric = _ic_case(_ic_text(bathymetry = replace(_IC_BATHY, "0.015" => "0.0")))
    e = _ic_err(() -> read_config(zero_fric; mode = :extended))
    @test e isa ArgumentError && occursin("friction must be finite and > 0 on a movable bed", e.msg)
    @test read_config(zero_fric).user.bed.friction == 0.0
    fixed(f) = read_config(_ic_case(_ic_text(options = "iprofl = 0", bathymetry = replace(_IC_BATHY, "0.015" => f))))
    @test fixed("0.0").user.bed.friction == 0.0
    e = _ic_err(() -> fixed("-0.01"))
    @test e isa ArgumentError && occursin("friction must be finite and >= 0", e.msg)
end

@testset ".cshore: unknown sections and keys are errors" begin
    rd(txt; kw...) = read_config(_ic_case(txt); kw...)
    err(txt; kw...) = _ic_err(() -> rd(txt; kw...))
    @test rd(_ic_text()).user.bed.sediment.d50 == 3.0e-4
    for (txt, key, sec) in ((_ic_text(sediment = "d50 = 3.0e-4\neff_b = 0.02"), "eff_b", "sediment"),
                            (_ic_text(sediment = "D50 = 1e-3"), "D50", "sediment"),
                            (_ic_text(extra = "[breaking]\ngama = 0.6"), "gama", "breaking"),
                            (_ic_text(grid = "dx = 1.0\ndx_fien = 0.1"), "dx_fien", "grid"),
                            (_ic_text(bathymetry = _IC_BATHY * "\nhardbotom_file = \"x.csv\""), "hardbotom_file", "bathymetry"),
                            (_ic_text(extra = "[limiters]\nseaward_sedimnt = \"closed\""), "seaward_sedimnt", "limiters"),
                            (_ic_text(extra = "[overtopping]\nrcrst = 3.0"), "rcrst", "overtopping"),
                            (_ic_text(extra = "[swash]\nfoo = 3.0"), "foo", "swash"),
                            (_ic_text(extra = "[tidal]\ntimes = [0.0]"), "times", "tidal"),
                            (_ic_text(extra = "[current]\nvbcc = [0.0]"), "vbcc", "current"),
                            (_ic_text(extra = "[solver]\nepsl = 2e-3"), "epsl", "solver"),
                            (_ic_text(extra = "[slopes.creep]\nD_bse = 0.1"), "D_bse", "slopes.creep"),
                            (_ic_text(options = "iprofl = 1\niover = 1\niovr = 0"), "iovr", "options"))
        for mode in (:cshore_f, :extended)
            e = err(txt; mode)
            @test e isa ArgumentError && occursin("`$key`", e.msg) && occursin("[$sec]", e.msg)
        end
    end
    e = err(_ic_text(options = "iprofl = 1\niveg = 1", extra = "[vegetation]\nvegcd = 1.0\nvegnn = 1.0"))
    @test e isa ArgumentError && occursin("`vegnn`", e.msg) && occursin("vegn", e.msg)
    e = err(_ic_text(options = "iprofl = 1\niperm = 1", extra = "[porous]\nporosty = 0.3"))
    @test e isa ArgumentError && occursin("`porosty`", e.msg)
    e = err(_ic_text(extra = "[sedimnt]\nd50 = 1e-3"))
    @test e isa ArgumentError && occursin("unknown section [sedimnt]", e.msg)
    e = err(_ic_text(root = "dx = 2.0"))
    @test e isa ArgumentError && occursin("unknown top-level key `dx`", e.msg)
    e = err(_ic_text(sediment = "d50 = 3.0e-4\nmode = \"extended\""))
    @test e isa ArgumentError && occursin("`mode = \"extended\"` is inside [sediment]", e.msg) &&
          occursin("top of the file", e.msg)
    e = err(_ic_text(bathymetry = _IC_BATHY * "\nseaward_sediment = \"outflow\""))
    @test e isa ArgumentError && occursin("is inside [bathymetry]", e.msg)
    @test rd(_ic_text(root = "mode = \"extended\"\nseaward_sediment = \"closed\"")).user.mode === :extended
    @test rd(_ic_text(extra = "[limiters]\nseaward_sediment = \"closed\""); mode = :extended).user.bed.seaward_sediment === :closed
    @test rd(_ic_text(extra = "[swash]\ntaper_h = 0.0")).user.mode === :cshore_f
end

@testset ".cshore values are coerced to the field types or refused" begin
    rd(txt) = read_config(_ic_case(txt); mode = :extended)
    u = rd(_ic_text(extra = "[solver]\nswash_hwdmin = \"fortran\"")).user
    @test u.solver.swash_hwdmin === :fortran
    @test rd(_ic_text(extra = "[solver]\nswash_hwdmin = 0.002")).user.solver.swash_hwdmin === 0.002
    @test rd(_ic_text(extra = "[hydrodynamics]\nfv = 2")).user.hydro.fv === 2
    @test rd(_ic_text(extra = "[slopes]\nwet_face_repose = 0")).user.bed.slopes.wet_face_repose === false
    clim = "time,T_air,T_water\n0,-5,0\n3600,-5,0\n7200,-5,0\n"
    th(extra) = _ic_case(_ic_text(options = "iprofl = 1\nithermal = 1",
                                  extra = "[thermal]\nthermal_bc_file = \"c.csv\"\n$extra"); files = ["c.csv" => clim])
    u = read_config(th("T_init_profile = [[0.0, 2.0], [1.0, -5.0]]\nR_insulation = 0.5"); mode = :extended).user
    @test u.initial.T_init_profile == [(0.0, 2.0), (1.0, -5.0)]
    @test !isempty(u.thermal.R_insulation) && all(==(0.5), u.thermal.R_insulation)
    for (sec, kv, words) in (("slopes", "wet_face_repose = \"yes\"", "true or false"),
                             ("slopes", "wet_face_repose = 2", "true or false"),
                             ("solver", "maxite = 2.5", "a whole number"),
                             ("solver", "eps1 = \"small\"", "a number"),
                             ("solver", "swash_hwdmin = true", "a number or a text value"))
        e = _ic_err(() -> rd(_ic_text(extra = "[$sec]\n$kv")))
        @test e isa ArgumentError && occursin("must be $words", e.msg)
    end
    e = _ic_err(() -> read_config(th("T_init_profile = [0.0, 2.0]"); mode = :extended))
    @test e isa ArgumentError && occursin("T_init_profile", e.msg)
end

@testset "migrate_cshore_config clears every retired key" begin
    base = _ic_text(options = "iprofl = 1\nithermal = 1",
                    extra = "[thermal]\nthermal_bc_file = \"c.csv\"\n[wave_nonlinearity]\nskewness = 1.0")
    clim = "time,T_air,T_water\n0,-5,0\n3600,-5,0\n7200,-5,0\n"
    val(v) = v isa AbstractString ? repr(v) : string(v)
    sample(k) = k in ("smoothing_operator",) ? "fortran_boxcar" : k in ("exner",) ? "finite_volume" :
                k in ("wave_current_flux", "swash_hwdmin") ? "fortran" : k == "sediment_scheme" ? "exact" :
                k in ("smoothing", "half_window_cap", "fv_landward_tail", "seaward_decay_padding", "fortran_numerics",
                      "exact_mass", "mass_adjust", "dzb_dt_control", "swash_zone", "enabled", "active", "weibull",
                      "alt_slope_projection", "fraction_conservation", "pickup_smoother", "pickup_wetgate",
                      "process_mixtoplayer") ? true :
                k == "gravel_direction" ? "energetics" : k in ("maxite", "iwcint_along_maxite", "n_rep", "n_pickup_smooth") ? 2 :
                k in ("gamma",) ? 0.78 : k == "gamma_method" ? "constant" : 0.5
    for ((k, sec), _) in CSHORE.RETIRED_CSHORE_KEYS
        sec === :aeolian && continue
        txt = sec === :root ? "$k = $(val(sample(k)))\n" * base :
              occursin("[$sec]", base) ? replace(base, "[$sec]" => "[$sec]\n$k = $(val(sample(k)))") :
              base * "\n[$sec]\n$k = $(val(sample(k)))\n"
        p = _ic_case(txt; files = ["c.csv" => clim])
        @test_throws ArgumentError read_config(p)
        @test CSHORE.migrate_cshore_config(p; backup = false)
        e = _ic_err(() -> read_config(p; mode = :extended))
        e === nothing || @info "after migrate" k sec e
        @test e === nothing
    end
end

@testset "Symbol options name one of their choices" begin
    rd(extra) = read_config(_ic_case(_ic_text(extra = extra)); mode = :extended)
    for (sec, kv, name) in (("solver", "smoothing_operator = \"boxcar\"", "Solver.smoothing_operator"),
                            ("solver", "wave_current_flux = \"bogus\"", "Solver.wave_current_flux"),
                            ("solver", "swash_hwdmin = \"bogus\"", "Solver.swash_hwdmin"),
                            ("solver", "swash_hwdmin = -1.0", "Solver.swash_hwdmin"),
                            ("hydrodynamics", "breaker_delay_mode = \"bogus\"", "Hydrodynamics.breaker_delay_mode"),
                            ("hydrodynamics", "breaking_fraction = \"bogus\"", "Hydrodynamics.breaking_fraction"),
                            ("transport", "formula = \"bogus\"", "TransportOptions.formula"),
                            ("solver", "exner = \"bogus\"", "Solver.exner"))
        e = _ic_err(() -> rd("[$sec]\n$kv"))
        @test e isa ArgumentError && occursin(name, e.msg)
    end
    @test rd("[hydrodynamics]\nbreaker_delay_mode = \"full\"").user.hydro.breaker_delay_mode === :full
    @test rd("[solver]\nwave_current_flux = \"undertow\"").user.solver.wave_current_flux === :undertow
    e = _ic_err(() -> configure(initial = InitialConditions(x = [0.0, 100.0, 200.0], z = [-5.0, 0.0, 3.0], dx = 1.0,
                                                           refine = :band, hardbottom_z = -10.0),
                                forcing = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
                                bed = Bed(friction = 0.015, sediment = SedimentConfig()), mode = :extended))
    @test e isa ArgumentError && occursin("InitialConditions.refine", e.msg)
end

@testset "forcing: Hrms >= 0, Tp > 0, |wave angle| < 90" begin
    wv(h, t, a) = "timebc = [0.0, 3600.0, 7200.0]\nhrmsbc = $h\ntpbc = $t\nwangbc = $a"
    ok = ("[1.0, 1.2, 1.0]", "[8.0, 9.0, 8.0]", "[0.0, 0.0, 0.0]")
    for (h, t, a, what) in (("[1.0, -1.2, 1.0]", ok[2], ok[3], "Forcing.hrms"), (ok[1], "[8.0, 0.0, 8.0]", ok[3], "Forcing.tp"),
                            (ok[1], ok[2], "[250.0, 250.0, 250.0]", "Forcing.wang"), (ok[1], ok[2], "[0.0, -90.0, 0.0]", "Forcing.wang"))
        e = _ic_err(() -> read_config(_ic_case(_ic_text(boundary = wv(h, t, a)))))
        @test e isa ArgumentError && occursin(what, e.msg)
    end
    @test read_config(_ic_case(_ic_text(boundary = wv("[0.0, 1.2, 1.0]", ok[2], "[-89.0, 45.0, 0.0]")))).user.forcing.wang[1] == -89.0
end

@testset "fractions_file rows are fractions >= 0 that sum to 1" begin
    mf = "[multifraction]\ngrain_sizes = [2.0e-4, 5.0e-4]\ninitial_fractions = [0.7, 0.3]\nfractions_file = \"f.csv\""
    case(row) = _ic_case(_ic_text(root = "mode = \"extended\"", extra = mf); files = ["f.csv" => "f1,f2\n" * join(fill(row, 5), "\n")])
    for (row, what) in (("70,30", "sums to 100"), ("-0.5,1.5", ">= 0"), ("0.5,0.4", "sums to 0.9"))
        e = _ic_err(() -> read_config(case(row)))
        @test e isa ArgumentError && occursin(what, e.msg)
    end
    @test read_config(case("0.7,0.3")).user.initial.composition.spatial[1, :] == [0.7, 0.3]
    @test read_config(case("0.3333,0.6667")).user.initial.composition.spatial[1, :] == [0.3333, 0.6667]
    e = _ic_err(() -> MultifractionConfig(grain_sizes = [2e-4, 5e-4], initial_fractions = [1.2, -0.2]) |> CSHORE.validate)
    @test e isa ArgumentError && occursin(">= 0", e.msg)
end

@testset "grid: dx finite and > 0, at least 3 nodes" begin
    for (dx, what) in (("inf", "finite and > 0"), ("nan", "finite and > 0"), ("-1.0", "finite and > 0"), ("0.0", "finite and > 0"),
                       ("400.0", "1 node"), ("200.0", "2 nodes"))
        for mode in (:cshore_f, :extended)
            e = _ic_err(() -> read_config(_ic_case(_ic_text(grid = "dx = $dx")); mode))
            @test e isa ArgumentError && occursin(what, e.msg)
        end
    end
    @test CSHORE.initialize_state(read_config(_ic_case(_ic_text(grid = "dx = 100.0")))).jmax[1] == 4
end

@testset "[boundary] t_end needs ilab = 1" begin
    e = _ic_err(() -> read_config(_ic_case(_ic_text(boundary = _IC_WAVES * "\nt_end = 1.0e9"))))
    @test e isa ArgumentError && occursin("t_end", e.msg) && occursin("ilab = 1", e.msg)
    lab = "timebc = [0.0]\nhrmsbc = [1.0]\ntpbc = [8.0]\nt_end = 5400.0"
    c = read_config(_ic_case(_ic_text(options = "iprofl = 1\nilab = 1", boundary = lab)))
    @test CSHORE._run_end_time(c) == 5400.0
end

@testset "read_config and the command line read a .txt the same way" begin
    D = joinpath(@__DIR__, "..", "examples", "benchmarks", "xbeach", "data", "GWK98_F1")
    p = joinpath(D, "params_F1.txt")
    for f in (q -> read_config(q; mode = :extended), CSHORE._load_config)
        c = @test_logs (:warn, r"using all of them") match_mode = :any f(p)
        @test c.bathymetry.nbinp[1] == 234
    end
    d = mktempdir()
    cp(joinpath(@__DIR__, "data", "fortran_output", "base", "infile"), joinpath(d, "case.txt"))
    ref = read_infile(joinpath(@__DIR__, "data", "fortran_output", "base", "infile"))
    for f in (read_config, CSHORE._load_config)
        @test f(joinpath(d, "case.txt")).bathymetry.zbinp == ref.bathymetry.zbinp
    end
end

@testset "run_simulation! time_limit_s stops the run and closes the output" begin
    c = read_config(_ic_case(_ic_text(boundary = "timebc = [0.0, 3600.0, 7200.0, 10800.0]\nhrmsbc = [1.0, 1.0, 1.0, 1.0]\n" *
                                                  "tpbc = [8.0, 8.0, 8.0, 8.0]\nswlbc = [0.0, 0.0, 0.0, 0.0]")))
    d = mktempdir()
    e = _ic_err(() -> run_simulation!(c; outdir = d, outfile = "t.nc", time_limit_s = 1e-9))
    @test e isa CSHORE.RunTimeLimit && e.limit_s == 1e-9 && occursin("wall time", sprint(showerror, e))
    @test NCDataset(ds -> ds["time"][1] == 0.0, joinpath(d, "t.nc"))
    @test _ic_err(() -> run_simulation!(c; time_limit_s = 0)) isa ArgumentError
    a = run_simulation!(c); b = run_simulation!(c; time_limit_s = 3600.0)
    @test a.zb == b.zb && a.hrms == b.hrms
end
