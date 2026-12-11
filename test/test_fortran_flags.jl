using Test, CSHORE

const _FFLAGS_DIR = joinpath(@__DIR__, "data", "fortran_flags")

function _read_fortran_ref(path)
    d = Dict{String,Vector{Float64}}()
    for ln in eachline(path)
        (isempty(ln) || startswith(ln, "#")) && continue
        t = split(ln)
        d[t[1]] = parse.(Float64, t[2:end])
    end
    return d
end

function _run_fortran_mode(infile)
    cfg = read_infile(infile; strict = false, fortran = true)
    st = CSHORE.initialize_state(cfg)
    nt = CSHORE.ntime(cfg.boundary)
    nwin = CSHORE.lab_units(cfg.user) ? nt : nt - 1
    first_h = Float64[]; first_s = Float64[]
    for itime in 1:nwin
        CSHORE.step_bc_window!(st, cfg, itime)
        if itime == 1
            first_h = st.h[1:st.jmax[1]]; first_s = st.sigma[1:st.jmax[1]]
        end
    end
    jm = st.jmax[1]
    return (nwin = nwin, h_first = first_h, sigma_first = first_s,
            h_last = st.h[1:jm], sigma_last = st.sigma[1:jm], zb = st.zb[1:jm, 1])
end

_maxdiff(a, b) = (n = min(length(a), length(b)); maximum(abs.(a[1:n] .- b[1:n])))

_flag_tol(case) = case in ("quan_iveg1", "quan_iveg2") ? 1e-3 : 5e-9

mutable struct _LineCapture
    first::Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}
    last::Dict{Int,Tuple{Vector{Float64},Vector{Float64}}}
end
function CSHORE.write_fortran_output!(c::_LineCapture, st, cfg, itime, l)
    itime >= 1 || return nothing
    v = (st.h[1:st.jmax[l]], st.sigma[1:st.jmax[l]])
    haskey(c.first, l) || (c.first[l] = v)
    c.last[l] = v
    return nothing
end
function _run_fortran_mode_lines(infile)
    cfg = read_infile(infile; strict = false, fortran = true)
    st = CSHORE.initialize_state(cfg)
    cap = _LineCapture(Dict(), Dict())
    nwin = CSHORE.ntime(cfg.boundary) - 1
    for itime in 1:nwin
        CSHORE.step_bc_window!(st, cfg, itime; fortran_output = cap)
    end
    return (cfg = cfg, st = st, cap = cap, nwin = nwin)
end

@testset "FORTRAN-equivalent mode vs cshore.f (flag cases)" begin
    for case in sort([f[1:end-7] for f in readdir(_FFLAGS_DIR) if endswith(f, ".infile")])
        ref = _read_fortran_ref(joinpath(_FFLAGS_DIR, case * ".ref.txt"))
        if haskey(ref, "nlines")
            r = _run_fortran_mode_lines(joinpath(_FFLAGS_DIR, case * ".infile"))
            @testset "$case" begin
                nl = Int(ref["nlines"][1])
                @test r.cfg.grid.nl == nl
                for l in 1:nl
                    p = "l$(l)."
                    @test r.nwin == Int(ref[p * "nwin"][1])
                    @test _maxdiff(r.cap.first[l][1], ref[p * "h_first"]) < 5e-9
                    @test _maxdiff(r.cap.first[l][2], ref[p * "sigma_first"]) < 5e-9
                    @test _maxdiff(r.cap.last[l][1], ref[p * "h_last"]) < 5e-9
                    @test _maxdiff(r.cap.last[l][2], ref[p * "sigma_last"]) < 5e-9
                    @test _maxdiff(r.st.zb[1:r.st.jmax[l], l], ref[p * "zb_final"]) < 5e-9
                end
            end
            continue
        end
        r = _run_fortran_mode(joinpath(_FFLAGS_DIR, case * ".infile"))
        tc = _flag_tol(case)
        @testset "$case" begin
            @test r.nwin == Int(ref["nwin"][1])
            @test _maxdiff(r.h_first, ref["h_first"]) < tc
            @test _maxdiff(r.sigma_first, ref["sigma_first"]) < tc
            @test _maxdiff(r.h_last, ref["h_last"]) < tc
            @test _maxdiff(r.sigma_last, ref["sigma_last"]) < tc
            @test _maxdiff(r.zb, ref["zb_final"]) < tc
        end
    end
end

@testset "infile selects the FORTRAN gravel and wall features" begin
    cfgof(c) = read_infile(joinpath(_FFLAGS_DIR, c * ".infile"); strict = false, fortran = true)
    @test cfgof("ivwall").user.structures.wall
    @test !(cfgof("hardbottom").user.structures !== nothing && cfgof("hardbottom").user.structures.wall)
    c = cfgof("perm_igmild")
    @test c.user.bed.transport.igmild === :fortran
    @test isfinite(c.user.structures.porous.cstabn)
    @test !isfinite(cfgof("perm_fixed").user.structures.porous.cstabn)
    src = readlines(joinpath(_FFLAGS_DIR, "ml2_hb.infile"))
    @test src[256:257] == ["      50.0000       0.8518", "      51.0000       0.5230"]
    p = joinpath(mktempdir(), "infile")
    write(p, join(vcat(src[1:255], ["      50.0000      -0.0982", "      51.0000       0.5730"], src[258:end]), "\n"))
    err = try read_infile(p; strict = false, fortran = true); nothing catch e; e end
    @test err isa ArgumentError && occursin("line 2", err.msg) && occursin("wall", err.msg)
    @test configure(
        initial = InitialConditions(dx = 1.0, x = collect(0.0:1.0:10.0), z = collect(range(-2, 1; length = 11)), allow_unbounded = true),
        forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [0.5, 0.5], swl = [0.0, 0.0], wang = [0.0, 0.0]),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)), mode = :extended
    ).user.bed.transport.igmild === :off
end

@testset "infile selects the FORTRAN wire mesh, ISEDAV = -1 limiter and stone on sand" begin
    cfgof(c; fortran = true) = read_infile(joinpath(_FFLAGS_DIR, c * ".infile"); strict = false, fortran)
    m = cfgof("mesh").user.structures
    @test m.wire_mesh !== nothing && any(>(0), m.wire_mesh) && any(==(0), m.wire_mesh)
    @test cfgof("isedav_m1").user.bed.floor_transport_limit
    @test cfgof("isedav_m1").user.bed.sediment.bedlm == 0.0
    @test !cfgof("hardbottom").user.bed.floor_transport_limit
    s = cfgof("stone_on_sand").user.structures
    @test s.stone_on_sand && s.cpston == 1.0
    @test !cfgof("stone_on_sand"; fortran = false).user.structures.stone_on_sand
    cfg = cfgof("mesh"); st = CSHORE.initialize_state(cfg); n = st.jmax[1]
    meshed = findall(j -> st.zmesh[j] > st.zb_hard[j, 1] + 1e-9, 1:n)
    @test !isempty(meshed) && all(26.0 < st.xb[j] < 33.0 for j in meshed)
end

@testset "wire mesh in the default (finite-volume) bookkeeping" begin
    R = CSHORE._rebuild
    base = read_infile(joinpath(_FFLAGS_DIR, "mesh.infile"); strict = false, mode = :extended)
    xb = base.bathymetry.xbinp[1:base.bathymetry.nbinp[1], 1]
    run(wm) = (u = base.user; c = CSHORE._construct(R(u; structures = R(u.structures; wire_mesh = wm)));
               st = run_simulation!(c; outdir = mktempdir()); (st = st, c = c))
    on  = run([26.0 <= x < 30.0 ? 1.0 : 0.0 for x in xb])
    off = run(zeros(length(xb)))
    n = on.st.jmax[1]
    @test minimum(on.st.zb[j, 1] - on.st.zmesh[j] for j in 1:n) > -1e-9
    @test on.st.hardbottom_injected == 0.0
    @test abs(CSHORE.mass_budget_terms(on.st, on.c, 1).residual) < 1e-9
    j28 = findfirst(j -> on.st.xb[j] == 28.0, 1:n)
    @test off.st.zb0[j28, 1] - off.st.zb[j28, 1] > 0.1
    @test abs(on.st.zb[j28, 1] - on.st.zmesh[j28]) < 1e-9 ||
          on.st.zb[j28, 1] > on.st.zmesh[j28]
    @test on.st.zb[j28, 1] - off.st.zb[j28, 1] > 0.1
end

@testset "IWTRAN / IPOND selection (infile and API)" begin
    tr = read_infile(joinpath(_FFLAGS_DIR, "iwtran.infile"); strict = false, fortran = true)
    @test tr.user.hydro.transmission
    @test tr.user.structures.landward_swl_mode == 1
    @test length(tr.user.structures.landward_swl) == CSHORE.ntime(tr.boundary)
    @test read_infile(joinpath(_FFLAGS_DIR, "iwtran_sl0.infile");
                      strict = false, fortran = true).user.structures.landward_swl_mode == 0
    pd = read_infile(joinpath(_FFLAGS_DIR, "ipond.infile"); strict = false, fortran = true)
    @test pd.user.groundwater.ponding && !pd.user.hydro.transmission
    pp = read_infile(joinpath(_FFLAGS_DIR, "pond_perm.infile"); strict = false, fortran = true)
    @test pp.user.groundwater.ponding && CSHORE.has_porous(pp.user)
    @test_throws ArgumentError run_simulation!(read_infile(joinpath(_FFLAGS_DIR, "pond_perm.infile");
                                                           strict = false, mode = :extended); outdir = mktempdir())

    x = collect(0.0:1.0:60.0); z = collect(range(-2.0, 1.5; length = length(x)))
    mk(; transmission = false, ponding = false, landward_swl_mode = 0, landward_swl = nothing) = configure(
        initial = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true),
        forcing = Forcing(time = [0.0, 900.0], hrms = [0.3, 0.3], tp = [4.0, 4.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = 0.3e-3)),
        hydro = Hydrodynamics(transmission = transmission),
        groundwater = ponding ? Groundwater(ponding = true) : nothing,
        structures = (landward_swl_mode == 0 && landward_swl === nothing) ? nothing :
                     Structures(landward_swl_mode = landward_swl_mode, landward_swl = landward_swl), mode = :extended)
    @test mk().user.structures === nothing
    @test mk(transmission = true, landward_swl_mode = 1,
             landward_swl = [0.2, 0.2]).user.hydro.transmission
    CSHORE.validate(mk(transmission = true, landward_swl_mode = 1, landward_swl = [0.2, 0.2]))
    @test_throws ArgumentError CSHORE.validate(mk(transmission = true, landward_swl_mode = 1))
    @test_throws ArgumentError CSHORE.validate(mk(transmission = true, landward_swl_mode = 3))
    @test_throws ArgumentError CSHORE.validate(mk(transmission = true, ponding = true))
    @test mk(ponding = true).user.groundwater.ponding
end

@testset "IVEG = 3 options, ICLAY and cshore.f INPUT stops (infile and API)" begin
    cfgof(c) = read_infile(joinpath(_FFLAGS_DIR, c * ".infile"); strict = false, fortran = true)
    for (c, d, f) in (("veg3_d1_f0", 1, 0), ("veg3_d1_f2", 1, 2), ("veg3_d2_f3", 2, 3), ("veg3_lab_d3_f1", 3, 1))
        h = cfgof(c).user.hydro
        @test h.dissipation == d && h.fv == f
    end
    v = CSHORE.veg_drag(cfgof("veg3_d2_f3").user)
    @test length(v.freqnum) == CSHORE.ntime(cfgof("veg3_d2_f3").boundary) && all(>=(1), v.freqnum)
    @test !isempty(CSHORE.veg_drag(cfgof("veg3_lab_d3_f1").user).spec_omega)
    @test CSHORE.has_clay(cfgof("clay").user) && !CSHORE.has_clay(cfgof("hardbottom").user)
    c = cfgof("veg3_d2_f3"); u = c.user; R = CSHORE._rebuild
    bad = CSHORE._construct(R(u; vegetation = R(u.vegetation; drag = R(v; freqnum = Float64[]))))
    @test_throws ArgumentError CSHORE.validate(bad)
    for cc in ("veg3_d1_f0", "ex_iveg1")
        c1 = cfgof(cc); c2 = CSHORE._construct(c1.user)
        v1, v2 = CSHORE.veg_drag(c1.user), CSHORE.veg_drag(c2.user)
        @test v1.vegn == v2.vegn && v1.vegfb == v2.vegfb && v1.rowidx_vegn == v2.rowidx_vegn
    end
    @test_throws MethodError R(u.hydro; weibull = true)
    @test_throws ArgumentError CSHORE.validate(CSHORE._construct(R(u; hydro = R(u.hydro; dissipation = 4))))
    @test_logs (:warn, r"ILAB=0") match_mode = :any CSHORE._read_measured_spectrum(
        joinpath(_FFLAGS_DIR, "veg3_lab_d3_f1.infile"), 4, 0)
    dir = mktempdir()
    edit(f) = (src = readlines(joinpath(_FFLAGS_DIR, "base.infile")); p = joinpath(dir, "infile");
               write(p, join(f(src), "\n") * "\n"); p)
    p = edit(L -> [occursin("->EFFB", l) ? "       0.0060       0.0030       0.5000       0.1000 ->EFFB EFFF SLP SLPOT" : l for l in L])
    @test_throws ArgumentError read_infile(p; strict = false, fortran = true)
    @test_throws ArgumentError read_infile(p; strict = false, mode = :extended)
    src = readlines(joinpath(_FFLAGS_DIR, "veg3_d1_f0.infile"))
    p0 = joinpath(dir, "idiss0.infile")
    write(p0, join([occursin("->IDISS", l) ? "0 ->IDISS" : l for l in src], "\n") * "\n")
    err = try read_infile(p0; strict = false, fortran = true); nothing catch e; e end
    @test err isa ArgumentError && occursin("IDISS", err.msg)
    @test read_infile(p0; strict = false, mode = :extended).user.hydro.dissipation == 0
end

@testset "IWTRAN = 1 with the crest at JMAX (cshore.f runs WTRANS from node 0)" begin
    src = readlines(joinpath(_FFLAGS_DIR, "iwtran.infile"))
    i = findfirst(l -> occursin("->NBINP", l), src)
    for k in (i + 1):length(src)
        t = split(src[k])
        length(t) == 3 || continue
        x = parse(Float64, t[1])
        x >= 40.0 && (src[k] = "$(x) $(1.25 + 0.01 * (x - 40.0)) 0.01")
    end
    dir = mktempdir(); p = joinpath(dir, "infile"); write(p, join(src, "\n") * "\n")
    for kw in ((fortran = true,), (mode = :extended,))
        cfg = read_infile(p; strict = false, kw...)
        st = CSHORE.initialize_state(cfg)
        @test st.jcrest[1] == st.jmax[1]
        for itime in 1:(CSHORE.ntime(cfg.boundary) - 1)
            CSHORE.step_bc_window!(st, cfg, itime)
        end
        @test st.jsl == st.jsl1 == st.jmax[1]
        @test all(isfinite, st.zb[1:st.jmax[1], 1]) && all(isfinite, st.sigma[1:st.jmax[1]])
    end
    meta = Dict{Symbol,Any}()
    cfg = read_infile(p; strict = false, fortran = true, meta = meta)
    out = mktempdir()
    run_simulation!(cfg; outdir = mktempdir(), fortran_output = out, fortran_meta = meta)
    @test occursin(r"JSL=\s+66\n", read(joinpath(out, "ODOC"), String))
end
