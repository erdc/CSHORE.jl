using Test, CSHORE, Logging

const _AR_X = collect(0.0:1.0:200.0)
const _AR_Z = [xi < 80 ? -3.0 + 4.0 * xi / 80 : xi < 120 ? 1.0 + 0.03 * (xi - 80) :
               xi < 140 ? 2.2 + 0.15 * (xi - 120) : 5.2 for xi in _AR_X]
_ar_vec(v) = "[" * join(string.(Float64.(v)), ", ") * "]"
_ar_val(v) = v isa AbstractString ? "\"$v\"" : v isa Bool ? string(v) : v isa AbstractVector ? _ar_vec(v) :
             (v isa Real && isinf(v)) ? (v > 0 ? "inf" : "-inf") : string(v)

function _ar_text(; options = Dict{String,Any}(), aeolian = Dict{String,Any}(), boundary = Dict{String,Any}(),
                    wind::Bool = true, w10 = 15.0, extra = "", root = "", bathy = nothing, bc = nothing)
    t = [3600.0 * i for i in 0:3]; nt = length(t)
    opts = Dict{String,Any}("iprofl" => 1, "iwind" => (wind || haskey(boundary, "wind_file") || haskey(boundary, "w10")) ? 1 : 0)
    aeolian === nothing || (opts["iaeolian"] = 1)
    merge!(opts, options)
    io = IOBuffer()
    println(io, "allow_unbounded = true\n", root, "[options]")
    for k in sort(collect(keys(opts))); println(io, k, " = ", _ar_val(opts[k])); end
    println(io, "[grid]\ndx = 1.0\ndx_fine = 0.0\n[bathymetry]")
    bathy === nothing ? println(io, "x = ", _ar_vec(_AR_X), "\nz = ", _ar_vec(_AR_Z)) : println(io, "file = \"$bathy\"")
    println(io, "friction = 0.015\n[boundary]")
    if bc === nothing
        println(io, "timebc = ", _ar_vec(t), "\nhrmsbc = ", _ar_vec(fill(0.4, nt)), "\ntpbc = ", _ar_vec(fill(8.0, nt)),
                "\nswlbc = ", _ar_vec(zeros(nt)))
    else
        println(io, "bc_file = \"$bc\"")
    end
    wind && println(io, "w10 = ", _ar_vec(fill(w10, nt)), "\nwangle = ", _ar_vec(zeros(nt)))
    for k in sort(collect(keys(boundary))); println(io, k, " = ", _ar_val(boundary[k])); end
    println(io, "[sediment]\nd50 = 0.00025")
    if aeolian !== nothing
        println(io, "[aeolian]")
        for k in sort(collect(keys(aeolian))); println(io, k, " = ", _ar_val(aeolian[k])); end
    end
    print(io, extra)
    return String(take!(io))
end
function _ar_write(text; dir = mktempdir(), files = Dict{String,String}())
    for (n, s) in files; write(joinpath(dir, n), s); end
    p = joinpath(dir, "case.cshore"); write(p, text); return p
end
_ar_read(text; kw...) = CSHORE.read_cshorejl(_ar_write(text; kw...); mode = :extended)
function _ar_warnings(f)
    lg = Test.TestLogger(min_level = Logging.Warn)
    r = with_logger(f, lg)
    return r, [string(l.message) for l in lg.logs]
end
function _ar_run(cfg)
    st = CSHORE.initialize_state(cfg)
    qmax = 0.0
    for it in 1:length(cfg.boundary.timebc) - 1
        CSHORE.step_bc_window!(st, cfg, it)
        qmax = max(qmax, maximum(abs, st.qae))
    end
    return st, qmax
end

@testset "aeolian reader and configuration" begin

    @testset "a .cshore with [aeolian] + wind reads and runs (effective config, nonzero transport)" begin
        cfg = _ar_read(_ar_text(aeolian = Dict("z_contour" => 2.5, "decay_length" => 1.0, "Ck" => 2.0,
                                                "deposition_shape" => "triangular", "dry_time" => 7200.0)))
        k = CSHORE.aeolian_kernel(cfg.user)
        @test CSHORE.has_aeolian(cfg.user) && CSHORE.has_wind(cfg.user)
        @test k.vegetation == ContourVegetation(z_contour = 2.5, decay_length = 1.0)
        @test k.Ck == 2.0 && k.deposition_shape === :triangular && k.dry_time == 7200.0
        @test cfg.boundary.w10 == fill(15.0, 4) && isempty(cfg.boundary.windcd)
        st, qmax = _ar_run(cfg)
        @test qmax > 1e-6
        @test maximum(abs, st.zb[1:st.jmax[1], 1] .- _AR_Z) > 1e-3
        @test abs(CSHORE.mass_budget_terms(st, cfg, 1).residual) <= 1e-10
    end

    @testset "[aeolian]: every AeolianConfig field reaches the kernel; unknown keys are errors" begin
        alt = Dict("Ck" => 2.2, "z_meas" => 8.0, "karman" => 0.41, "z0_factor" => 0.05, "rho_air" => 1.3,
                   "moisture" => 0.02, "dry_time" => 3600.0, "moisture_dry" => 0.01, "iuth_sheltering" => true,
                   "iuth_bedslope" => true, "sheltering_msigma" => 2.0, "fetch_critical_a" => 20.0,
                   "fetch_critical_b" => 30.0, "runup_buffer" => 0.1, "saturation_length" => 7.0,
                   "dune_decay_length" => 6.0, "deposition_shape" => "gaussian", "gaussian_smooth_sigma" => 1.5,
                   "veg_deposition_center" => 3.0, "dt_aeolian_max" => Inf)
        @test Set(keys(alt)) == Set(string.(setdiff(fieldnames(AeolianConfig), (:vegetation,))))
        k = CSHORE.aeolian_kernel(_ar_read(_ar_text(aeolian = merge(alt, Dict("z_contour" => 3.0)))).user)
        for (f, v) in alt
            @test getfield(k, Symbol(f)) == (v isa AbstractString ? Symbol(v) : v)
        end
        base = _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0)))
        file = _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0, "fetch_critical_a" => 20.0)))
        u = base.user
        api = CSHORE._construct(CSHORE._rebuild(u; aeolian = CSHORE._rebuild(u.aeolian;
                  kernel = CSHORE._rebuild(u.aeolian.kernel; fetch_critical_a = 20.0))))
        sb, _ = _ar_run(base); sf, _ = _ar_run(file); sa, _ = _ar_run(api)
        @test sf.zb == sa.zb && sf.zb != sb.zb
        err = try _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0, "saturaton_length" => 2.0))); nothing catch e; e end
        @test err isa ArgumentError && occursin("unknown key `saturaton_length` in [aeolian]", err.msg)
        err = try _ar_read(_ar_text(aeolian = Dict("vegrho" => 0.5))); nothing catch e; e end
        @test err isa ArgumentError && occursin("Vegetation(cover", err.msg)
    end

    @testset "wind_file: its own time axis and header names" begin
        tw = collect(0.0:1800.0:10800.0)
        rows = ["$(t),$(t >= 7200 ? 20.0 : 0.0),0.0" for t in tw]
        cfg = _ar_read(_ar_text(wind = false, aeolian = Dict("z_contour" => 3.0), boundary = Dict("wind_file" => "wind.csv"));
                       files = Dict("wind.csv" => "time,w10,wangle\n" * join(rows, "\n")))
        @test cfg.boundary.w10 == [0.0, 0.0, 20.0, 20.0]
        u = cfg.user
        api = CSHORE._construct(CSHORE._rebuild(u; forcing = CSHORE._rebuild(u.forcing;
                  wind = WindForcing(time = tw, w10 = [t >= 7200 ? 20.0 : 0.0 for t in tw], wangle = zeros(length(tw))))))
        @test api.boundary.w10 == cfg.boundary.w10 && api.boundary.wangle == cfg.boundary.wangle
        cfg2 = _ar_read(_ar_text(wind = false, aeolian = Dict("z_contour" => 3.0), boundary = Dict("wind_file" => "wind.csv"));
                        files = Dict("wind.csv" => "time,wangle,w10\n0,15,12\n3600,15,12\n7200,15,12\n10800,15,12"))
        @test cfg2.boundary.w10 == fill(12.0, 4) && cfg2.boundary.wangle == fill(15.0, 4)
        @test isempty(cfg2.boundary.windcd)
        cfg3 = _ar_read(_ar_text(wind = false, aeolian = Dict("z_contour" => 3.0), boundary = Dict("wind_file" => "wind.csv"));
                        files = Dict("wind.csv" => "time w10\n3600 0\n7200 0\n10800 20\n14400 20"))
        @test cfg3.boundary.w10 == [0.0, 0.0, 0.0, 20.0]
    end

    @testset "[boundary] wind: inline lengths, inline next to a file, unknown keys" begin
        err = try _ar_read(_ar_text(wind = false, aeolian = Dict("z_contour" => 3.0),
                                    boundary = Dict("w10" => [15.0, 15.0, 15.0]))); nothing catch e; e end
        @test err isa DimensionMismatch
        err = try _ar_read(_ar_text(wind = false, aeolian = Dict("z_contour" => 3.0),
                                    boundary = Dict("wind_file" => "wind.csv", "wangle" => fill(170.0, 4)));
                           files = Dict("wind.csv" => "0 10\n3600 10\n7200 10\n10800 10")); nothing catch e; e end
        @test err isa ArgumentError && occursin("both in wind_file and inline", err.msg)
        err = try _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0), boundary = Dict("wind_dir" => fill(170.0, 4))))
              nothing catch e; e end
        @test err isa ArgumentError && occursin("unknown key `wind_dir` in [boundary]", err.msg)
    end

    @testset "headerless comma CSVs keep their first row" begin
        bathy = join(["$(x),$(z)" for (x, z) in zip(_AR_X, _AR_Z)], "\n")
        waves = "0,0.4,8,0\n3600,0.4,8,0\n7200,0.4,8,0\n10800,0.4,8,0"
        wind = "0,5,0\n3600,15,0\n7200,15,0\n10800,15,0"
        fr = join(["0.5,0.5" for _ in _AR_X], "\n")
        cfg = _ar_read(_ar_text(wind = false, aeolian = Dict("z_contour" => 3.0), bathy = "b.csv", bc = "w.csv",
                                boundary = Dict("wind_file" => "wind.csv"),
                                extra = "[multifraction]\ngrain_sizes = [0.0002, 0.0004]\nfractions_file = \"f.csv\"\n");
                       files = Dict("b.csv" => bathy, "w.csv" => waves, "wind.csv" => wind, "f.csv" => fr))
        @test cfg.user.initial.x == _AR_X
        @test cfg.boundary.timebc == [0.0, 3600.0, 7200.0, 10800.0]
        @test cfg.boundary.w10 == [5.0, 15.0, 15.0, 15.0]
        @test size(cfg.user.initial.composition.spatial) == (length(_AR_X), 2)
        err = try _ar_read(_ar_text(aeolian = nothing, extra = "[multifraction]\ngrain_sizes = [0.0002, 0.0004]\nfractions_file = \"f.csv\"\n");
                           files = Dict("f.csv" => "f1,f2\n" * join(["0.5,0.5" for _ in 1:length(_AR_X) - 1], "\n"))); nothing catch e; e end
        @test err isa DimensionMismatch
    end

    @testset "[options]: misspelt flags are errors, values are checked" begin
        err = try _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0), options = Dict("iovr" => 0))); nothing catch e; e end
        @test err isa ArgumentError && occursin("`iovr`", err.msg) && occursin("[options]", err.msg)
        @test_throws ArgumentError _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0), options = Dict("iwind" => 2)))
        @test_throws ArgumentError _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0), options = Dict("iaeolian" => 2)))
        @test_throws ArgumentError _ar_read(_ar_text(aeolian = nothing, options = Dict("iasym" => 2)))
        cfg = _ar_read(_ar_text(aeolian = nothing, options = Dict("isedav" => -1, "iover" => 0)))
        @test cfg.user.bed.floor_transport_limit && !cfg.user.solver.swash_zone
        err = try _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0), options = Dict("iwind" => 0))); nothing catch e; e end
        @test err isa ArgumentError && occursin("needs iwind = 1", err.msg)
    end

    @testset "iwindshear and [windshear]" begin
        ws = "[windshear]\nkroy_alpha = 4.0\nkroy_solver = \"fft\"\n"
        cfg = _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0), options = Dict("iwindshear" => 1), extra = ws))
        @test CSHORE.has_windshear(cfg.user)
        @test CSHORE.windshear(cfg.user) == WindShearConfig(kroy_alpha = 4.0, kroy_solver = :fft)
        u = CSHORE._rebuild(cfg.user; aeolian = CSHORE._rebuild(cfg.user.aeolian; windshear = nothing))
        api = CSHORE._construct(CSHORE._rebuild(u; aeolian = CSHORE._rebuild(u.aeolian;
                  windshear = WindShearConfig(kroy_alpha = 4.0, kroy_solver = :fft))))
        s1, _ = _ar_run(cfg); s2, _ = _ar_run(api); s0, _ = _ar_run(CSHORE._construct(u))
        @test s1.zb == s2.zb && s1.zb != s0.zb && maximum(abs.(s1.tau_perturbation .- 1)) > 0.1
        @test_throws ArgumentError _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0), options = Dict("iwindshear" => 1)))
        @test_throws ArgumentError _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0), extra = ws))
        @test_throws ArgumentError _ar_read(_ar_text(aeolian = nothing, options = Dict("iwindshear" => 1), extra = ws))
        @test_throws ArgumentError CSHORE._flat_to_categories(; dx = 1.0, bathymetry_x = _AR_X, bathymetry_z = _AR_Z,
            friction = 0.015, timebc = [0.0, 3600.0], hrmsbc = [0.4, 0.4], tpbc = [8.0, 8.0], swlbc = [0.0, 0.0],
            options = CSHORE.OptionFlags(iprofl = 0, iaeolian = 1, iwindshear = 1),
            aeolian = AeolianConfig(), w10 = [10.0, 10.0])
    end

    @testset "unknown sections are errors" begin
        err = try _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0), extra = "[aeolain]\nCk = 5.0\n")); nothing catch e; e end
        @test err isa ArgumentError && occursin("unknown section [aeolain]", err.msg)
    end

    @testset "[groundwater]: read with igroundwater = 1, every field by name" begin
        gwtxt = "[groundwater]\nK = 5e-4\nne = 0.25\nD = 5.0\ngw_eta_landward = 2.6\nrainfall_rate = [0.0, 1e-6, 0.0, 0.0]\n"
        rd(; kw...) = _ar_read(_ar_text(; aeolian = nothing, wind = false, kw...))
        cfg = rd(options = Dict("igroundwater" => 1), extra = gwtxt)
        gw = CSHORE.groundwater_model(cfg.user)
        @test gw.K == 5e-4 && gw.ne == 0.25 && gw.D == 5.0 && gw.gw_eta_landward == 2.6
        @test gw.rainfall_rate == [0.0, 1e-6, 0.0, 0.0] && gw.vg_n == GroundwaterConfig().vg_n
        st, _ = _ar_run(cfg)
        @test maximum(abs, st.gw_eta[1:st.jmax[1], 1]) > 0 && all(isfinite, st.gw_eta[1:st.jmax[1], 1])
        @test CSHORE.groundwater_model(rd(options = Dict("igroundwater" => 0), extra = gwtxt).user) === nothing
        @test_throws ArgumentError rd(extra = gwtxt)
        @test_throws ArgumentError rd(options = Dict("igroundwater" => 1))
        @test_throws ArgumentError rd(options = Dict("igroundwater" => 1), extra = "[groundwater]\nKsat = 1e-4\n")
        err = try CSHORE.read_cshorejl(_ar_write(_ar_text(aeolian = nothing, wind = false,
            options = Dict("igroundwater" => 1), extra = gwtxt)); mode = :cshore_f); nothing catch e; e end
        @test err isa ArgumentError && occursin("Groundwater.model", err.msg)
    end

    @testset "command line: a .cshore file goes to the native reader" begin
        mktempdir() do dir
            f = joinpath(dir, "case.cshore")
            write(f, _ar_text(aeolian = nothing, wind = false, root = "mode = \"extended\"\n"))
            @test CSHORE._load_config(f) isa CSHORE.CshoreConfig
        end
    end

    @testset "windcd: the .cshore default is configure()'s (Large & Pond)" begin
        cfg = _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0)))
        u = cfg.user
        @test u.forcing.wind.windcd === nothing
        api = CSHORE._construct(CSHORE._rebuild(u; forcing = CSHORE._rebuild(u.forcing;
                  wind = WindForcing(time = u.forcing.time, w10 = fill(15.0, 4), wangle = zeros(4)))))
        s1, _ = _ar_run(cfg); s2, _ = _ar_run(api)
        @test s1.zb == s2.zb && s1.twxsta == s2.twxsta
    end

    @testset "migrate_cshore_config keeps a B1-template aeolian run on" begin
        p = _ar_write(_ar_text(aeolian = nothing, options = Dict("iwind" => 0, "iaeolian" => 0),
                               extra = "[aeolian]\nactive = true\nz_contour = 2.5\n"))
        @test_throws ArgumentError CSHORE.read_cshorejl(p; mode = :extended)
        _, w = _ar_warnings(() -> CSHORE.migrate_cshore_config(p; backup = false))
        @test any(occursin("overridden by [aeolian] active", m) for m in w)
        cfg = CSHORE.read_cshorejl(p; mode = :extended)
        @test CSHORE.has_aeolian(cfg.user) && CSHORE.has_wind(cfg.user)
        @test cfg.boundary.windcd == zeros(4)
        st, qmax = _ar_run(cfg)
        @test qmax > 1e-6 && st.twxsta == 0.0
        p2 = _ar_write(_ar_text(aeolian = nothing, options = Dict("iaeolian" => 0), root = "gamma = 0.78\n",
                                extra = "[aeolian]\nz_contour = 2.5\n"))
        _, w2 = _ar_warnings(() -> CSHORE.migrate_cshore_config(p2; backup = false))
        @test any(occursin("iaeolian = 0 is kept", m) for m in w2)
        @test !CSHORE.has_aeolian(CSHORE.read_cshorejl(p2; mode = :extended).user)
    end

    @testset "DensityVegetation: length checked; mapped again on a uniform grid" begin
        t = [0.0, 3600.0, 7200.0]
        f = Forcing(time = t, hrms = fill(0.4, 3), tp = fill(8.0, 3), swl = zeros(3),
                    wind = WindForcing(time = t, w10 = fill(15.0, 3), wangle = zeros(3)))
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4))
        veg(n) = Vegetation(cover = DensityVegetation(vegrho = [xi > 165 ? 0.5 : 0.0 for xi in _AR_X][1:n]))
        ic(dxf) = InitialConditions(x = _AR_X, z = _AR_Z, dx = 1.0, dx_fine = dxf, allow_unbounded = true)
        @test_throws DimensionMismatch configure(initial = ic(0.0), forcing = f, bed = bed, vegetation = veg(120), aeolian = Aeolian(), mode = :extended)
        old = CSHORE.DEFAULT_FACE_BAND[]; CSHORE.DEFAULT_FACE_BAND[] = true
        cfg = try
            configure(initial = ic(NaN), forcing = f, bed = bed, vegetation = veg(length(_AR_X)), aeolian = Aeolian(), mode = :extended)
        finally
            CSHORE.DEFAULT_FACE_BAND[] = old
        end
        @test length(CSHORE.aeolian_kernel(cfg.user).vegetation.vegrho) > length(_AR_X)
        @test_throws ArgumentError fortran_equivalent(cfg)
        u2 = CSHORE._rebuild(cfg.user; initial = CSHORE._rebuild(cfg.user.initial; dx_fine = 0.0))
        v2 = CSHORE.aeolian_kernel(CSHORE._construct(u2).user).vegetation.vegrho
        @test v2 == [xi > 165 ? 0.5 : 0.0 for xi in _AR_X]
        @test v2 !== CSHORE.aeolian_kernel(cfg.user).vegetation.source.vegrho
    end

    @testset "aeolian inputs are checked when the run is built" begin
        t = [0.0, 3600.0, 7200.0]
        f(w) = Forcing(time = t, hrms = fill(0.4, 3), tp = fill(8.0, 3), swl = zeros(3), wind = w)
        w0 = WindForcing(time = t, w10 = fill(15.0, 3), wangle = zeros(3))
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4))
        ic = InitialConditions(x = _AR_X, z = _AR_Z, dx = 1.0, dx_fine = 0.0, allow_unbounded = true)
        mk(; w = w0, kw...) = configure(initial = ic, forcing = f(w), bed = bed, aeolian = Aeolian(kernel = AeolianConfig(; kw...)), mode = :extended)
        @test mk() isa CSHORE.CshoreConfig
        @test_throws ArgumentError mk(saturation_length = -5.0)
        @test_throws ArgumentError mk(dune_decay_length = 0.0)
        @test_throws ArgumentError mk(Ck = -1.0)
        @test_throws ArgumentError mk(z_meas = 1e-7)
        @test_throws ArgumentError mk(moisture = 5.0)
        @test mk(dt_aeolian_max = 60.0) isa CSHORE.CshoreConfig
        @test_throws ArgumentError mk(dt_aeolian_max = 0.0)
        @test_throws DimensionMismatch mk(w = WindForcing(time = t, w10 = fill(15.0, 2), wangle = zeros(3)))
        @test_throws ArgumentError configure(initial = ic, forcing = f(w0), bed = bed, aeolian = Aeolian(),
                                             vegetation = Vegetation(cover = DensityVegetation(vegrho = fill(2.0, length(_AR_X)))), mode = :extended)
        @test_throws ArgumentError _ar_read(_ar_text(aeolian = Dict("z_contour" => 3.0, "saturation_length" => -5.0)))
    end

    @testset "the template's [aeolian] and [windshear] blocks read as written" begin
        tpl = read(joinpath(dirname(dirname(pathof(CSHORE))), "examples", "benchmarks", "template.cshore"), String)
        out = String[]; on = false
        for ln in split(tpl, '\n')
            if occursin(r"^# \[(aeolian|windshear)\]", ln); on = true; end
            occursin(r"^# ───", ln) && (on = false)
            push!(out, on && startswith(ln, "# ") ? ln[3:end] : ln)
        end
        txt = join(out, '\n')
        txt = replace(txt, r"^iwind\s*=\s*0"m => "iwind = 1", r"^iaeolian\s*=\s*0"m => "iaeolian = 1",
                      r"^iwindshear\s*=\s*0"m => "iwindshear = 1",
                      r"^wangbc = .*$"m => "wangbc = [0.0, 0.0, 0.0]\nw10 = [15.0, 15.0, 15.0]\nwangle = [0.0, 0.0, 0.0]")
        cfg, w = _ar_warnings(() -> _ar_read(txt))
        @test CSHORE.has_aeolian(cfg.user) && CSHORE.has_windshear(cfg.user)
        @test isempty(filter(m -> occursin("unknown", m), w))
        @test CSHORE.aeolian_kernel(cfg.user).vegetation.z_contour == 2.5
    end
end
