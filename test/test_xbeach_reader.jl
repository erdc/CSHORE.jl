@testset "XBeach reader" begin
    D = joinpath(@__DIR__, "..", "examples", "benchmarks", "xbeach", "data")
    du = read_xbeach_params(joinpath(D, "DUROS_7000308"); params_file = "params.txt", mode = :extended)
    z = du.bathymetry.zbinp[:, 1]
    @test z[1] < -20 && maximum(z) > 15
    gw = @test_logs (:warn, r"using all of them") match_mode = :any read_xbeach_params(joinpath(D, "GWK98_F1"); params_file = "params_F1.txt", mode = :extended)
    @test gw.bathymetry.nbinp[1] == 234 && maximum(gw.bathymetry.zbinp[:, 1]) ≈ 6.8
    @test gw.bathymetry.fbinp[1] ≈ 2 * 9.81 / 55^2 rtol = 1e-3
    @test gw.user.bed.morphodynamic && gw.user.initial.allow_unbounded
    st = run_simulation!(gw; outdir = mktempdir())
    @test st.jr > 100
    @test gw.user.hydro.breaking.gamma == 0.55
    bo = read_xbeach_params(joinpath(D, "Boers_1C"); params_file = "params_BOI.txt", mode = :extended)
    @test bo.user.hydro.breaking.gamma == 0.46
end

@testset "XBeach reader: time-varying sea states, direction, tide" begin
    @test CSHORE._xb_angle_off(270.0, 270.0) == 0.0 && CSHORE._xb_angle_off(10.0, 350.0) == 20.0
    function case(lines; files...)
        d = mktempdir()
        x = collect(0.0:2.0:300.0)
        write(joinpath(d, "x.grd"), join(x, " "))
        write(joinpath(d, "bed.dep"), join(-8.0 .+ 0.04 .* x, " "))
        write(joinpath(d, "params.txt"), join(vcat(["nx = 150", "ny = 0", "vardx = 1", "xfile = x.grd", "depfile = bed.dep",
              "posdwn = -1", "tstop = 10800", "morphology = 0", "sedtrans = 0"], lines), "\n"))
        for (name, text) in files
            write(joinpath(d, replace(String(name), "_" => ".")), text)
        end
        return d
    end
    bc(cfg) = cfg.user.forcing

    d = case(["wbctype = jonstable", "bcfile = jonswap.txt", "zs0file = tide.txt", "tideloc = 1"];
             jonswap_txt = "1.0 8.0 270 3.3 10 3600 1\n2.0 10.0 250 3.3 10 3600 1\n1.5 9.0 290 3.3 10 3600 1\n",
             tide_txt = "0 0.0\n5400 1.0\n10800 0.0\n")
    f = bc(read_xbeach_params(d; mode = :extended))
    @test f.time == [0.0, 3600.0, 5400.0, 7200.0, 10800.0]
    @test f.hrms ≈ [1.0, 2.0, 2.0, 1.5, 1.5] ./ sqrt(2)
    @test f.tp == [8.0, 10.0, 10.0, 9.0, 9.0]
    @test f.wang == [0.0, 20.0, 20.0, -20.0, -20.0]
    @test f.swl ≈ [1 / 3, 5 / 6, 5 / 6, 1 / 3, 0.0]
    st = run_simulation!(read_xbeach_params(d); outdir = mktempdir())
    @test all(isfinite, st.hrms[1:st.jr]) && maximum(abs, st.vmean[1:st.jr]) > 0.0

    d2 = case(["wbctype = jonstable", "bcfile = jonswap.txt", "alfa = 20"]; jonswap_txt = "1.0 8.0 250 3.3 10 10800 1\n")
    @test all(iszero, bc(read_xbeach_params(d2; mode = :extended)).wang)

    d3 = case(["wbctype = parametric", "bcfile = filelist.txt"];
              filelist_txt = "FILELIST\n3600 1 j1.txt\n7200 1 j2.txt\n",
              j1_txt = "Hm0 = 1.0\nfp = 0.125\nmainang = 270\n", j2_txt = "Hm0 = 2.0\nTp = 10\nmainang = 285\n")
    f3 = bc(read_xbeach_params(d3; mode = :extended))
    @test f3.time == [0.0, 3600.0, 10800.0] && f3.tp == [8.0, 10.0, 10.0] && f3.wang == [0.0, -15.0, -15.0]

    f4 = bc(read_xbeach_params(case(["wbctype = params", "Hm0 = 2.0", "Tp = 9", "mainang = 260"]); mode = :extended))
    @test f4.hrms ≈ fill(2 / sqrt(2), 2) && f4.tp == [9.0, 9.0] && f4.wang == [10.0, 10.0]

    d5 = case(["wbctype = jonstable", "bcfile = jonswap.txt"]; jonswap_txt = "1.0 8.0 185 3.3 10 5400 1\n1.0 8.0 90 3.3 10 5400 1\n")
    f5 = @test_logs (:warn, r"1 sea state\(s\) between 80 and 90.*1 travelling offshore") match_mode = :any bc(read_xbeach_params(d5; mode = :extended))
    @test f5.wang[1] == 80.0 && f5.hrms[2] == 0.01
    @test_throws ArgumentError read_xbeach_params(d5; strict = true)
end
