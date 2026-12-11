using Test, CSHORE

const _FFO_DIR = joinpath(@__DIR__, "data", "fortran_flags")

function _ffo_diff(a::AbstractString, b::AbstractString)
    la = readlines(a); lb = readlines(b)
    length(la) == length(lb) || return (false, Inf)
    dmax = 0.0
    for (x, y) in zip(la, lb)
        tx = split(x); ty = split(y)
        length(tx) == length(ty) || return (false, Inf)
        for (p, q) in zip(tx, ty)
            p == q && continue
            vp = tryparse(Float64, p); vq = tryparse(Float64, q)
            (vp === nothing || vq === nothing) && return (false, Inf)
            dmax = max(dmax, abs(vp - vq))
        end
    end
    return (true, dmax)
end

@testset "cshore.f output files (flag cases)" begin
    files = filter(f -> occursin(r"^\w+\.O[A-Z]+$", f), readdir(_FFO_DIR))
    for case in sort(unique(first.(split.(files, '.'))))
        meta = Dict{Symbol,Any}()
        cfg = read_infile(joinpath(_FFO_DIR, case * ".infile"); strict = false, fortran = true, meta = meta)
        out = mktempdir()
        run_simulation!(cfg; outdir = mktempdir(), fortran_output = out, fortran_meta = meta)
        @testset "$case.$(split(f, '.')[2])" for f in filter(f -> startswith(f, case * "."), files)
            same, d = _ffo_diff(joinpath(_FFO_DIR, f), joinpath(out, split(f, '.')[2]))
            @test same
            @test d <= 5e-9
        end
    end
end

@testset "OBPROF holds every line's bed after the alongshore-gradient change" begin
    meta = Dict{Symbol,Any}()
    cfg = read_infile(joinpath(_FFO_DIR, "ml3_iqydy.infile"); strict = false, fortran = true, meta = meta)
    @test cfg.user.bed.alongshore_gradient && cfg.grid.nl == 3
    st = CSHORE.initialize_state(cfg)
    out = mktempdir(); fo = CSHORE.open_fortran_output(out; meta = meta)
    for l in 1:cfg.grid.nl
        CSHORE._bind_line!(st, l); CSHORE._locate_crest!(st, cfg, l)
        CSHORE.write_fortran_output!(fo, st, cfg, 0, l)
    end
    beds = [[st.zb[1:st.jmax[l], l] for l in 1:cfg.grid.nl]]
    for it in 1:2
        CSHORE.step_bc_window!(st, cfg, it; fortran_output = fo)
        push!(beds, [st.zb[1:st.jmax[l], l] for l in 1:cfg.grid.nl])
    end
    CSHORE.close_fortran_output!(fo)
    rows = readlines(joinpath(out, "OBPROF")); i = 1; k = 0
    while i <= length(rows)
        l, n = parse.(Int, split(rows[i])[1:2])
        z = [parse(Float64, split(rows[i + m])[2]) for m in 1:n]
        w = k ÷ cfg.grid.nl
        @test maximum(abs.(z .- beds[w + 1][l])) < 1e-9
        i += n + 1; k += 1
    end
    @test k == 3 * cfg.grid.nl
end

@testset "window-1 run-up statistics see PWET = 1 seaward of JWD (cshore.f main 1020)" begin
    cfg = read_infile(joinpath(_FFO_DIR, "perm_movable.infile"); strict = false, fortran = true)
    st = CSHORE.initialize_state(cfg)
    r2p = Float64[]
    for it in 1:3
        CSHORE.step_bc_window!(st, cfg, it)
        @test all(==(1.0), st.pwet[1:st.jwd])
        push!(r2p, st.r2p)
    end
    @test maximum(abs.(r2p .- [0.229929, 0.225031, 0.218848])) < 0.015
end

@testset "swash ending before JR: JDRY = JR and PWET = 1 up to JR (cshore.f main 1032)" begin
    cfg = read_infile(joinpath(_FFO_DIR, "ipond.infile"); strict = false, fortran = true)
    st = CSHORE.initialize_state(cfg)
    for it in 1:2
        CSHORE.step_bc_window!(st, cfg, it)
    end
    @test (st.jwd, st.jr, st.jdry) == (32, 33, 33)
    @test all(==(1.0), st.pwet[1:st.jr])
end

@testset "ODOC without fortran_meta: read_infile keeps the infile echo in the configuration" begin
    for case in ("ex_structure", "lab_wind", "clay")
        cfg = read_infile(joinpath(_FFO_DIR, case * ".infile"); strict = false, fortran = true)
        @test !isempty(cfg.fortran_meta[:header])
        out = mktempdir()
        run_simulation!(cfg; outdir = mktempdir(), fortran_output = out)
        same, d = _ffo_diff(joinpath(_FFO_DIR, case * ".ODOC"), joinpath(out, "ODOC"))
        @test same
        @test d <= 5e-9
    end
    meta = Dict{Symbol,Any}()
    cfg = read_infile(joinpath(_FFO_DIR, "lab_wind.infile"); strict = false, fortran = true, meta = meta)
    @test meta[:nwind] == cfg.fortran_meta[:nwind] && meta[:header] == cfg.fortran_meta[:header]
end

@testset "extended-mode ODOC on a fine grid integrates over the node spacing" begin
    R = CSHORE._rebuild
    val(out, key) = [parse(Float64, split(l, "=")[end]) for l in readlines(joinpath(out, "ODOC")) if startswith(l, key)]
    trap(st, f, n) = sum(0.5 * (f(j) + f(j + 1)) * (st.xb[j + 1] - st.xb[j]) for j in 1:(n - 1))
    function fine(case, x0, x1)
        b = read_infile(joinpath(_FFO_DIR, case * ".infile"); strict = false, mode = :extended).user
        cfg = CSHORE._construct(R(b; initial = R(b.initial; dx_fine = 0.1, refine = :manual, refine_x0 = x0,
                                                  refine_x1 = x1, transition_length = 2.0)))
        out = mktempdir()
        return cfg, run_simulation!(cfg; outdir = mktempdir(), fortran_output = out), out
    end
    cfg, st, out = fine("angle", 15.0, 35.0)
    qt(j) = sum(@view st.qby[j, :]) + sum(@view st.qsy[j, :])
    @test abs(val(out, "Transport Rate")[end] - trap(st, qt, st.jdry)) < 1e-8
    @test val(out, "Node spacing (m)") == [1.0] && val(out, "Finest node spacing (m)") ≈ [0.1]
    cfg, st, out = fine("perm_movable", 20.0, 30.0)
    e(j) = max(st.zb0[j, 1] - st.zb[j, 1], 0.0)
    @test abs(val(out, "Damage S")[end] - trap(st, e, st.jmax[1]) / CSHORE.porous(cfg.user).sdp^2) < 1e-3
end

@testset "ODOC lists the dike grass and soil input for IPROFL = 2 (cshore.f format 1170/1210)" begin
    expected = ["", "INPUT GRASS AND SOIL CHARACTERISTICS", "X (m)   THICKNESS(m)  RO(m*m/s/s)  RD(m*m/s/s)",
                ["$(lpad(x, 11))      0.000   2000.000   2000.000" for x in
                 ("1.000", "2.000", "3.000", "4.000", "47.000", "48.000", "49.000", "50.000", "51.000")]...]
    cfg = read_infile(joinpath(_FFO_DIR, "dike.infile"); strict = false, fortran = true)
    out = mktempdir()
    run_simulation!(cfg; outdir = mktempdir(), fortran_output = out)
    rows = readlines(joinpath(out, "ODOC"))
    i = findfirst(==("INPUT GRASS AND SOIL CHARACTERISTICS"), rows)
    @test i !== nothing
    i === nothing || @test rows[(i - 1):(i + 10)] == expected
    @test rows[i + 11] == "" && startswith(rows[i + 12], "**********COMPUTED")
end

@testset "ODOC RCREST is the crest before the window's last EROSON step (IPROFL = 2)" begin
    meta = Dict{Symbol,Any}()
    cfg = read_infile(joinpath(_FFO_DIR, "dike_erode.infile"); strict = false, fortran = true, meta = meta)
    out = mktempdir()
    @test_logs (:warn, r"seaward boundary exceeds maximum elevation") match_mode = :any run_simulation!(
        cfg; outdir = mktempdir(), fortran_output = out, fortran_meta = meta)
    rc = [parse(Float64, m[1]) for m in eachmatch(r"creat elevation \(m\)\s+RCREST=\s+(\S+)", read(joinpath(out, "ODOC"), String))]
    @test rc == [1.208195, 1.19365, 1.171544, 1.156303, 1.129056, 1.100164, 1.064577, 1.021863]
end
