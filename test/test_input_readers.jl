using Test, CSHORE

function _ir_case(; bc_csv = nothing, options = "iprofl = 0", boundary = "", sediment = "")
    d = mktempdir()
    bc_csv === nothing || write(joinpath(d, "waves.csv"), bc_csv)
    p = joinpath(d, "case.cshore")
    write(p, """
        [options]
        $options
        [grid]
        dx = 1.0
        [bathymetry]
        x = [0.0, 120.0, 215.0, 251.0, 300.0]
        z = [-7.0, -3.4, -1.0, 2.0, 5.5]
        friction = 0.015
        hardbottom_z = -12.0
        [sediment]
        d50 = 3.0e-4
        $sediment
        [boundary]
        $(bc_csv === nothing ? "" : "bc_file = \"waves.csv\"")
        $boundary
        """)
    return p
end

@testset "bc_file columns" begin
    rows = "0,1.0,8,1.5\n3600,1.2,9,1.6\n7200,1.0,8,1.5\n"
    for hdr in ("time,hrms,tp,swl", "t,h,period,eta")
        f = read_config(_ir_case(bc_csv = "$hdr\n$rows"); mode = :extended).user.forcing
        @test f.hrms == [1.0, 1.2, 1.0] && f.tp == [8.0, 9.0, 8.0] && f.swl == [1.5, 1.6, 1.5]
    end
    for h in ("hs", "Hm0")
        p = _ir_case(bc_csv = "time,$h,tp,swl\n$rows")
        f = (@test_logs (:info, r"Hrms = Hs/sqrt\(2\)") read_config(p; mode = :extended)).user.forcing
        @test f.hrms ≈ [1.0, 1.2, 1.0] ./ sqrt(2) && f.swl == [1.5, 1.6, 1.5]
    end
    f = read_config(_ir_case(bc_csv = "time,swl,hrms,tp\n0,0.5,1.0,8\n3600,0.5,1.1,8\n"); mode = :extended).user.forcing
    @test f.hrms == [1.0, 1.1] && f.tp == [8.0, 8.0] && f.swl == [0.5, 0.5]
    f = read_config(_ir_case(bc_csv = rows); mode = :extended).user.forcing
    @test f.hrms == [1.0, 1.2, 1.0] && f.swl == [1.5, 1.6, 1.5]
    f = read_config(_ir_case(bc_csv = "0 1.0 8 1.5 10\n3600 1.2 9 1.6 10\n")).user.forcing
    @test f.hrms == [1.0, 1.2] && f.wang == [10.0, 10.0]
    for bad in ("time_s,hrms_m,tp_s,swl_m,wangle_deg", "time,hrms,tp,level", "time,hrms,swl,wangle",
                "time,hrms,hs,tp,swl")
        err = try read_config(_ir_case(bc_csv = "$bad\n0,1.0,8,1.5,0\n3600,1.0,8,1.5,0\n"); mode = :extended); nothing
              catch e; e end
        @test err isa ArgumentError
    end
    err = try read_config(_ir_case(bc_csv = "time_s,hrms_m,tp_s,swl_m\n$rows"); mode = :extended); nothing catch e; e end
    @test err isa ArgumentError && occursin("time_s", err.msg) && occursin("hrms", err.msg) && occursin("swl", err.msg)
end

@testset ".cshore wave angle switches oblique waves on" begin
    inline(a) = "timebc = [0.0, 3600.0, 7200.0]\nhrmsbc = [1.0, 1.0, 1.0]\ntpbc = [8.0, 8.0, 8.0]\nwangbc = $a"
    for mode in (:cshore_f, :extended)
        @test read_config(_ir_case(boundary = inline("[30.0, 30.0, 30.0]")); mode).user.hydro.angle
        @test read_config(_ir_case(boundary = inline("[0.0, 10.0, 0.0]"), options = "iprofl = 0\niangle = 1"); mode).user.hydro.angle
        @test !read_config(_ir_case(boundary = inline("[0.0, 0.0, 0.0]")); mode).user.hydro.angle
        @test !read_config(_ir_case(boundary = inline("[0.0, 0.0, 0.0]"), options = "iprofl = 0\niangle = 0"); mode).user.hydro.angle
        @test read_config(_ir_case(boundary = inline("[0.0, 0.0, 0.0]"), options = "iprofl = 0\niangle = 1"); mode).user.hydro.angle
        @test read_config(_ir_case(bc_csv = "time,hrms,tp,swl,wangle\n0,1,8,0,-15\n3600,1,8,0,-15\n"); mode).user.hydro.angle
        @test_throws ArgumentError read_config(_ir_case(boundary = inline("[30.0, 30.0, 30.0]"), options = "iprofl = 0\niangle = 0"); mode)
    end
    ex = joinpath(@__DIR__, "..", "examples", "inputs", "minimal_default.cshore")
    src = replace(read(ex, String), r"^wangbc = .*$"m => "wangbc = [30.0, 30.0, 30.0, 30.0, 30.0, 30.0, 30.0]",
                  r"^iprofl = 1"m => "iprofl = 0")
    p = joinpath(mktempdir(), "angle.cshore"); write(p, src)
    cfg = read_config(p)
    @test cfg.user.hydro.angle && cfg.boundary.wangbc[1:6] == fill(30.0, 6)
    st = run_simulation!(cfg; outdir = mktempdir())
    @test maximum(abs, st.vmean[1:st.jr]) > 0.05
end

@testset ".cshore isedav = -1 sets BEDLM = 0 (cshore.f INPUT 1709-1710)" begin
    inline = "timebc = [0.0, 3600.0]\nhrmsbc = [1.0, 1.0]\ntpbc = [8.0, 8.0]"
    bedlm(opts, sed = "") = [CSHORE.sediment(read_config(_ir_case(boundary = inline, options = "iprofl = 1\n" * opts,
                                                                    sediment = sed); mode).user).bedlm
                             for mode in (:cshore_f, :extended)]
    @test bedlm("isedav = -1") == [0.0, 0.0]
    @test bedlm("isedav = 1") == [1.0, 1.0]
    @test bedlm("") == [1.0, 1.0]
    @test bedlm("isedav = -1", "bedlm = 0.5") == [0.5, 0.5]
end

@testset "XBeach sea states hold for their own duration" begin
    function xb_case(lines; files...)
        dir = mktempdir()
        x = collect(0.0:2.0:300.0)
        write(joinpath(dir, "x.grd"), join(x, " "))
        write(joinpath(dir, "bed.dep"), join(-8.0 .+ 0.04 .* x, " "))
        write(joinpath(dir, "params.txt"), join(vcat(["nx = 150", "ny = 0", "vardx = 1", "xfile = x.grd", "depfile = bed.dep",
              "posdwn = -1", "tstop = 10800", "morphology = 0", "sedtrans = 0"], lines), "\n"))
        for (name, text) in files
            write(joinpath(dir, replace(String(name), "_" => ".")), text)
        end
        return dir
    end
    table = "1.0 8.0 270 3.3 10 3600 1\n2.0 10.0 270 3.3 10 3600 1\n1.5 9.0 270 3.3 10 3600 1\n"
    d = xb_case(["wbctype = jonstable", "bcfile = jonswap.txt"]; jonswap_txt = table)
    dt = xb_case(["wbctype = jonstable", "bcfile = jonswap.txt", "zs0file = tide.txt", "tideloc = 1"];
                 jonswap_txt = table, tide_txt = "0 0.0\n5400 1.0\n10800 0.0\n")
    for mode in (:cshore_f, :extended)
        b = read_xbeach_params(d; mode).boundary
        @test b.timebc == [0.0, 3600.0, 7200.0, 10800.0]
        @test b.hrmsbc[1:3] .* sqrt(2) ≈ [1.0, 2.0, 1.5] && b.tpbc[1:3] == [8.0, 10.0, 9.0]
        b = read_xbeach_params(dt; mode).boundary
        @test b.timebc == [0.0, 3600.0, 5400.0, 7200.0, 10800.0]
        @test b.hrmsbc[1:4] .* sqrt(2) ≈ [1.0, 2.0, 2.0, 1.5] && b.tpbc[1:4] == [8.0, 10.0, 10.0, 9.0]
        @test b.swlbc[1:4] ≈ [1 / 3, 5 / 6, 5 / 6, 1 / 3]
        b = read_xbeach_params(d; mode, dt_bc = 1800.0).boundary
        @test b.timebc == 0.0:1800.0:10800.0 && b.hrmsbc[1:6] .* sqrt(2) ≈ [1.0, 1.0, 2.0, 2.0, 1.5, 1.5]
        b = read_xbeach_params(d; mode, dt_bc = 2700.0).boundary
        @test b.hrmsbc[1:4] .* sqrt(2) ≈ [1.0, sqrt((1.0 + 2 * 4.0) / 3), sqrt((2 * 4.0 + 2.25) / 3), 1.5]
    end

    rows = join(("$(t) 0.0 $(isodd(t) ? 2.0 : 0.0) 0 0" for t in 0:1199), "\n")
    de = xb_case(["wbctype = ts_1", "Trep = 4", "tstop = 1000"]; gen_ezs = "*  t eta E\n" * rows)
    for mode in (:cshore_f, :extended)
        b = read_xbeach_params(de; mode).boundary
        @test b.timebc[1] == 0.0 && b.timebc[end] == 1000.0 && length(b.timebc) > 50
        @test all(h -> h ≈ sqrt(8 * 1.0 / (1025 * 9.81)), b.hrmsbc) && all(==(4.0), b.tpbc)
    end
    boers = joinpath(@__DIR__, "..", "examples", "benchmarks", "xbeach", "data", "Boers_1C")
    te, he = CSHORE._parse_gen_ezs_bc(joinpath(boers, "bc", "gen.ezs"), 3.05, 0.0, false)
    h = read_xbeach_params(boers; params_file = "params_BOI.txt", mode = :extended).boundary.hrmsbc
    @test sqrt(sum(abs2, h[1:end-1]) / (length(h) - 1)) ≈ sqrt(sum(abs2, he[te .< 1729]) / count(<(1729), te)) rtol = 0.02
    @test 0.03 < minimum(h) && maximum(h) < 0.09
end

@testset ".cshore refine band without dx_fine" begin
    d = mktempdir()
    x = collect(0.0:2.0:300.0); z = [xi < 215 ? -7 + 6xi / 215 : -1 + (xi - 215) * 0.075 for xi in x]
    open(joinpath(d, "b.csv"), "w") do io; println(io, "x,z"); foreach(((a, b),) -> println(io, a, ",", b), zip(x, z)); end
    open(joinpath(d, "w.csv"), "w") do io; println(io, "time,hrms,tp,swl"); foreach(t -> println(io, t, ",1.0,8.0,0.0"), 0:3600:7200); end
    body = "[options]\niprofl = 1\n[bathymetry]\nfile = \"b.csv\"\nfriction = 0.015\nhardbottom_z = -10.0\n" *
           "[sediment]\nd50 = 0.0003\n[boundary]\nbc_file = \"w.csv\"\n[grid]\ndx = 1.0\nrefine_x0 = 150.0\nrefine_x1 = 250.0\n"
    pe = joinpath(d, "ext.cshore"); write(pe, "mode = \"extended\"\n" * body)
    band = CSHORE.DEFAULT_FACE_BAND[]
    try
        CSHORE.DEFAULT_FACE_BAND[] = true
        c = read_config(pe)
        @test c.user.initial.refine === :manual
        st = CSHORE.initialize_state(c); xb = st.xb[1:st.jmax[1]]
        fine = [xb[i] for i in 2:length(xb) if xb[i] - xb[i-1] < 0.15]
        @test !isempty(fine) && minimum(fine) >= 100.0 && maximum(fine) <= 300.0
        CSHORE.DEFAULT_FACE_BAND[] = false
        @test_throws ArgumentError read_config(pe)
    finally
        CSHORE.DEFAULT_FACE_BAND[] = band
    end
    pf = joinpath(d, "def.cshore"); write(pf, body)
    @test_throws ArgumentError read_config(pf)
end
