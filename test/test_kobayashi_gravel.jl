using Test, CSHORE, TOML
using CSHORE: erfcc, GRAV, SQR2
include(joinpath(@__DIR__, "data", "gravel_reference_cases.jl"))

function _kob_beach(; gs = [0.3e-3, 5e-3], fr = [0.4, 0.6], nl = false, formula = :size_adaptive,
                    porous = nothing, hb = nothing, hours = 0.0, igmild = :off, tr = (;), snp = 0.4)
    dx = 0.5; x = collect(0.0:dx:60.0); z = [-3.0 + 0.075 * xi for xi in x]
    t = hours > 0 ? collect(0.0:1800.0:hours * 3600.0) : [0.0, 10.0]; nt = length(t)
    tkw = (; formula = formula, igmild = igmild, tr...)
    st = porous === nothing ? nothing :
         Structures(porous = CSHORE.PorousInput(x, z .- 0.5; porosity = snp, stone_diameter = 5e-3, cstabn = porous))
    st === nothing || hb !== nothing || (hb = z .- 0.5)
    configure(
        initial = hb === nothing ?
            InitialConditions(dx = dx, x = x, z = copy(z), allow_unbounded = true,
                              composition = BedComposition(grain_sizes = gs, fractions = fr)) :
            InitialConditions(dx = dx, x = x, z = copy(z), hardbottom_z = hb,
                              composition = BedComposition(grain_sizes = gs, fractions = fr)),
        forcing = Forcing(time = t, tp = fill(7.0, nt), hrms = fill(0.7, nt), swl = fill(0.0, nt), wang = zeros(nt)),
        bed = Bed(friction = 0.05, sediment = SedimentConfig(d50 = 5e-3, blp = 0.002), seaward_sediment = :closed,
                  transport = TransportOptions(; tkw...)),
        hydro = Hydrodynamics(nonlinearity = nl ? WaveNonlinearityConfig(enabled = true, closure = :ruessink) : nothing),
        structures = st, mode = :extended)
end
_errmsg(f) = try CSHORE.validate(f()); "" catch e; e isa ArgumentError ? e.msg : "not an ArgumentError: $e" end
_ok(c) = CSHORE.validate(c) === nothing

@testset "one gravel model: cshore.f's SEDTRA with the stone branch" begin
    @test !(:gravel_model in fieldnames(TransportOptions))
    @test_throws MethodError TransportOptions(formula = :size_adaptive, gravel_model = :kobayashi)
    @test_throws MethodError TransportOptions(formula = :size_adaptive, gravel_model = :mpm)
    c = _kob_beach()
    @test _ok(c) && CSHORE._kobayashi_gravel(c)
    @test !CSHORE._kobayashi_gravel(_kob_beach(formula = :original))
end

@testset "gravel classes take cshore.f's stone threshold" begin
    c = _kob_beach(); s = CSHORE.sediment(c.user).sg
    ucb(d, nc) = sqrt((s - 1.0) * GRAV * d * nc)
    for d in (2e-3, 5e-3, 2e-2)
        @test CSHORE._stone_ucb(c, d) == ucb(d, CSHORE.GRAVEL_CSTABN)
    end
    @test CSHORE.GRAVEL_CSTABN == 0.7
    @test isnan(CSHORE._stone_ucb(c, 0.3e-3))
    @test isnan(CSHORE._stone_ucb(_kob_beach(formula = :original), 5e-3))
    p = _kob_beach(porous = 0.9)
    @test CSHORE._stone_ucb(p, 5e-3) == ucb(5e-3, 0.9)
    @test CSHORE._stone_ucb(p, 0.3e-3) == ucb(0.3e-3, 0.9)
    @test CSHORE._stone_ucb(_kob_beach(porous = 0.9, formula = :original), 5e-3) == ucb(5e-3, 0.9)
    pn = _kob_beach(porous = NaN)
    @test CSHORE._stone_ucb(pn, 5e-3) == ucb(5e-3, 0.7)
    @test isnan(CSHORE._stone_ucb(pn, 0.3e-3))

    st = CSHORE.initialize_state(c)
    CSHORE.step_bc_window!(st, c, 1)
    CSHORE.sedtra!(st, c, 1)
    bld = CSHORE.sediment(c.user).bld; u = ucb(5e-3, 0.7)
    js = [j for j in (st.jwd ÷ 2):(st.jwd - 1) if st.ustd[j] > 0.05]
    @test length(js) >= 10
    differs = 0
    for j in js
        ue = CSHORE._ustd_tr(c, st, j); us = st.usta[j]; rb = u / ue
        pb = 0.5 * (erfcc((rb + us) / SQR2) + erfcc((rb - us) / SQR2))
        @test isapprox(st.pb[j, 2], pb; rtol = 1e-12)
        @test isapprox(st.qbx[j, 2], bld * pb * st.gslope[j] * ue^3 * st.active_frac[j, 2]; rtol = 1e-10)
        rs = sqrt(st.gsd50s_fractions[2] / st.fb2[j, 1]) / ue
        abs(0.5 * (erfcc((rs + us) / SQR2) + erfcc((rs - us) / SQR2)) - pb) > 1e-3 * pb && (differs += 1)
    end
    @test differs >= length(js) ÷ 2
    @test all(iszero, st.qb_mag[:, 1])
    @test all(isapprox(st.qb_mag[j, 2] * st.gslope[j], st.qbx[j, 2]; rtol = 1e-10) for j in js)
    @test all(st.qsx[js, 2] .!= 0.0)
end

@testset "kobayashi gravel: slope diffusivity from the bedload magnitude" begin
    tanphi = 0.63; dx = 0.5; x = collect(0.0:dx:60.0)
    z = [xi <= 28.0 ? -3.0 + 0.05 * xi : min(-1.6 + 0.5 * tanphi * (xi - 28.0), 1.5) for xi in x]
    cfg = configure(
        initial = InitialConditions(dx = dx, x = x, z = z, allow_unbounded = true,
                                    composition = BedComposition(grain_sizes = [0.3e-3, 5e-3], fractions = [0.3, 0.7])),
        forcing = Forcing(time = [0.0, 10.0], tp = fill(7.0, 2), hrms = fill(0.8, 2), swl = zeros(2), wang = zeros(2)),
        bed = Bed(friction = 0.05, sediment = SedimentConfig(d50 = 5e-3, blp = 0.002, tanphi = tanphi),
                  seaward_sediment = :closed, transport = TransportOptions(formula = :size_adaptive)), mode = :extended)
    st = CSHORE.initialize_state(cfg); CSHORE.step_bc_window!(st, cfg, 1); CSHORE.sedtra!(st, cfg, 1)
    sed = CSHORE.sediment(cfg.user); sporo1 = sed.sporo1; jm = st.jmax[1]
    wet = [j for j in (st.jwd ÷ 2):(min(st.jwd, st.jr) - 1) if st.ustd[j] > 0.05]
    @test length(wet) >= 20
    for j in wet
        ue = CSHORE._ustd_tr(cfg, st, j)
        @test isapprox(st.qb_mag[j, 2], sed.bld * st.pb[j, 2] * ue^3 * st.active_frac[j, 2]; rtol = 1e-12)
        @test isapprox(st.qbx[j, 2], st.qb_mag[j, 2] * st.gslope[j]; rtol = 1e-10)
    end
    @test all(iszero, st.qb_mag[:, 1])
    @test CSHORE._slope_diffusivity!(st, cfg, 1, jm, 2, jm - 1, 1, jm - 1, st.dxf, sporo1)
    Dk = st.exner_ws.dnode_k
    b1 = -tanphi * 0.9; b2 = tanphi * 11 / 12
    function susp(j, k)
        bs = st.bslope[j, 1]; (bs > 0.0 && st.qsx[j, k] < 0.0) || return 0.0
        bse = max(bs, 0.01); return -st.qsx[j, k] / (2.0 * sqrt(bse * tanphi)) / (sed.slp + sqrt(bse / tanphi)) / sporo1
    end
    n_face = 0
    for j in wet
        b1 < st.bslope[j, 1] < b2 || continue
        @test isapprox(Dk[j, 2], max(st.qb_mag[j, 2], abs(st.qbx[j, 2])) / tanphi / sporo1 + susp(j, 2); rtol = 1e-12)
        @test isapprox(Dk[j, 1], abs(st.qbx[j, 1]) / tanphi / sporo1 + susp(j, 1); rtol = 1e-12)
        if abs(st.gslope[j]) < 0.25
            n_face += 1
            @test Dk[j, 2] - susp(j, 2) > 4.0 * abs(st.qbx[j, 2]) / tanphi / sporo1
        end
    end
    @test n_face >= 3
end

@testset "with a porous layer: the Kobayashi/Hicks arm of formula = :original" begin
    k = _kob_beach(gs = [3e-3, 8e-3], fr = [0.5, 0.5], porous = 0.7, hours = 1.0)
    o = _kob_beach(gs = [3e-3, 8e-3], fr = [0.5, 0.5], porous = 0.7, hours = 1.0, formula = :original)
    sk = run_simulation!(k; outdir = mktempdir(), outfile = "k.nc")
    so = run_simulation!(o; outdir = mktempdir(), outfile = "o.nc")
    jm = sk.jmax[1]
    @test maximum(abs.(sk.zb[1:jm, 1] .- sk.zb0[1:jm, 1])) > 1e-3
    @test sk.zb[1:jm, 1] == so.zb[1:jm, 1] && sk.bed_mass == so.bed_mass && sk.nsub == so.nsub
end

@testset "sand of :size_adaptive is the sand of :original" begin
    c = _kob_beach(nl = true)
    st = CSHORE.initialize_state(c); CSHORE.step_bc_window!(st, c, 1)
    meth = CSHORE.SizeAdaptiveTransport(); sed = CSHORE.sediment(c.user)
    for j in 5:5:(st.jwd - 1)
        a = CSHORE._transport_kernel(meth, st, c, j, 1, 1, st.active_frac[j, 1], sed.bld, sed.effb, sed.efff, sed.bedlm, 0)
        b = CSHORE._transport_kernel(CSHORE.OriginalCshoreTransport(), st, c, j, 1, 1, st.active_frac[j, 1], sed.bld, sed.effb, sed.efff, sed.bedlm, 0)
        @test a == b
        @test a[1] != 0.0
    end
    sand(f) = _kob_beach(gs = [0.2e-3, 0.6e-3], fr = [0.5, 0.5], formula = f, hours = 2.0)
    sa = run_simulation!(sand(:size_adaptive); outdir = mktempdir(), outfile = "a.nc")
    sb = run_simulation!(sand(:original); outdir = mktempdir(), outfile = "b.nc")
    jm = sa.jmax[1]
    @test maximum(abs.(sa.zb[1:jm, 1] .- sa.zb0[1:jm, 1])) > 1e-3
    @test sa.zb[1:jm, 1] == sb.zb[1:jm, 1]
    @test sa.nsub == sb.nsub
end

@testset "kobayashi gravel: mass-exact per class through freeze and thaw" begin
    dx = 1.0; x = collect(0.0:dx:80.0); z = [-3.0 + 0.07 * xi for xi in x]
    days = 4; nt = 24 * days + 1; t = collect(0.0:3600.0:(nt - 1) * 3600.0)
    warm(ti) = mod(ti / 3600.0, 48.0) < 18.0
    cfg = configure(
        initial = InitialConditions(allow_unbounded = true, dx = dx, x = x, z = z, T_init = 2.0, T_lower = -5.0,
                                    composition = BedComposition(grain_sizes = [1.5e-4, 4e-4, 2e-3, 8e-3],
                                                                 fractions = [0.3, 0.3, 0.2, 0.2], nlayers = 3,
                                                                 layer_thickness = 0.05, porosity = 0.4)),
        forcing = Forcing(time = t, tp = fill(7.0, nt), hrms = [0.6 + 0.3 * sin(2pi * ti / 86400.0) for ti in t],
                          swl = [0.3 * sin(2pi * ti / 44712.0) for ti in t],
                          thermal = ThermalForcing(time = t, T_air = [warm(ti) ? 12.0 : -30.0 for ti in t],
                                                   T_water = [warm(ti) ? 4.0 : -1.5 for ti in t])),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 4e-4), seaward_sediment = :closed,
                  transport = TransportOptions(formula = :size_adaptive)),
        thermal = Thermal(moisture = 0.5),
        numerics = Numerics(thermal_nz = 40, thermal_dz = 0.05), mode = :extended)
    @test CSHORE._kobayashi_gravel(cfg)
    st = CSHORE.initialize_state(cfg); l = 1; jm = st.jmax[l]
    rho = CSHORE.sediment(cfg.user).sg * 1000.0 * (1 - cfg.user.initial.composition.porosity)
    nf = 4; nl = size(st.bed_mass, 2); zref = minimum(z) - 5.0
    function inventory(st)
        M = zeros(nf)
        for j in 1:jm
            tracked = 0.0
            for k in 1:nf
                ck = sum(max(st.bed_mass[j, il, k], 0.0) for il in 1:nl) +
                     max(st.buried_mass[j, k], 0.0) + max(st.frozen_mass[j, k], 0.0)
                M[k] += ck * st.dxc[j]; tracked += ck
            end
            rest = rho * (st.zb[j, l] - zref) - tracked
            for k in 1:nf; M[k] += rest * st.reservoir_frac[j, k] * st.dxc[j]; end
        end
        return M ./ rho
    end
    M0 = inventory(st); fmax = 0.0; qg = 0.0
    for it in 1:nt - 1
        CSHORE.step_bc_window!(st, cfg, it)
        fmax = max(fmax, sum(st.frozen_mass))
        qg = max(qg, maximum(abs, view(st.qbx, 1:jm, 3:4)))
    end
    M1 = inventory(st)
    @test fmax > 0.0
    @test qg > 1e-7
    @test maximum(abs.(st.zb[1:jm, l] .- st.zb0[1:jm, l])) > 1e-3
    @test isapprox(sum(M1), sum(M0); rtol = 1e-10)
    for k in 1:nf
        @test isapprox(M1[k], M0[k]; rtol = 1e-9)
    end
    @test isapprox(CSHORE.mass_budget_terms(st, cfg, l).residual, 0.0; atol = 1e-9)
end

@testset "porous cshore.f gravel reference, bit for bit" begin
    band = CSHORE.DEFAULT_FACE_BAND[]; CSHORE.DEFAULT_FACE_BAND[] = false
    lines = filter(l -> !startswith(l, "#"), readlines(joinpath(@__DIR__, "data", "gravel_reference_43a4532.txt")))
    try
        @test length(lines) == 2 * length(GRAVEL_REFERENCE_CASES)
        for (i, name) in enumerate(GRAVEL_REFERENCE_CASES)
            hdr = split(lines[2i - 1]); bits = split(lines[2i])
            @test Symbol(hdr[1]) === name
            zref = [reinterpret(Float64, parse(UInt64, b; base = 16)) for b in bits]
            cfg = gravel_reference_case(name)
            st = run_simulation!(cfg; outdir = mktempdir(), outfile = "r.nc")
            jm = st.jmax[1]
            @test jm == parse(Int, hdr[3])
            @test maximum(abs.(st.zb[1:jm, 1] .- st.zb0[1:jm, 1])) > 1e-3
            @test st.zb[1:jm, 1] == zref
            @test st.nsub == parse(Int, hdr[2])
        end
    finally
        CSHORE.DEFAULT_FACE_BAND[] = band
    end
end

@testset "IGMILD and the porous layer with size_adaptive gravel" begin
    @test_throws MethodError TransportOptions(gravel_friction = :white_colebrook)
    @test_throws MethodError TransportOptions(gravel_face_smoothing = :none)
    @test _ok(_kob_beach(porous = 0.7, igmild = :fortran))
    @test _ok(_kob_beach())
end

@testset ".cshore [transport] gravel_model and [porous] cstabn" begin
    dir = mktempdir()
    x = collect(0.0:1.0:60.0); z = collect(range(-3, 1; length = 61))
    open(joinpath(dir, "bathy.csv"), "w") do io
        println(io, "x,z"); for (xi, zi) in zip(x, z); println(io, xi, ",", zi); end
    end
    open(joinpath(dir, "bc.csv"), "w") do io
        println(io, "time,hrms,tp,swl"); println(io, "0,0.6,6,0"); println(io, "21600,0.6,6,0")
    end
    function site(extra)
        d = Dict{String,Any}("grid" => Dict("dx" => 1.0, "dx_fine" => 0.0),
            "bathymetry" => Dict("file" => joinpath(dir, "bathy.csv"), "friction" => 0.1, "hardbottom_z" => -20.0),
            "boundary" => Dict("bc_file" => joinpath(dir, "bc.csv")),
            "options" => Dict("iprofl" => 1, "isedav" => 1, "iasym" => 1),
            "sediment" => Dict("d50" => 5e-3, "effb" => 0.005, "efff" => 0.01),
            "wave_nonlinearity" => Dict("closure" => "ruessink"),
            "multifraction" => Dict("grain_sizes" => [0.2e-3, 5e-3], "initial_fractions" => [0.5, 0.5],
                                    "transport_formula" => "size_adaptive"))
        merge!(d, extra)
        p = joinpath(dir, "s$(hash(extra)).cshore"); open(io -> TOML.print(io, d), p, "w")
        return read_cshorejl(p; mode = :extended)
    end
    c0 = site(Dict())
    ck = site(Dict("transport" => Dict("gravel_model" => "kobayashi")))
    @test ck.user.bed.transport == c0.user.bed.transport && CSHORE._kobayashi_gravel(ck)
    for v in ("mpm", "bogus")
        @test occursin("was removed", _errmsg(() -> site(Dict("transport" => Dict("gravel_model" => v)))))
    end
    cp = site(Dict("options" => Dict("iprofl" => 1, "isedav" => 1, "iasym" => 1, "iperm" => 1),
                   "porous" => Dict("porosity" => 0.4, "stone_diameter" => 5e-3, "cstabn" => 0.8, "z_porous" => -5.0)))
    @test cp.user.structures.porous.cstabn == 0.8
    @test CSHORE._stone_ucb(cp, 5e-3) == sqrt((CSHORE.sediment(cp.user).sg - 1) * GRAV * 5e-3 * 0.8)
    cq = site(Dict("options" => Dict("iprofl" => 1, "isedav" => 1, "iasym" => 1, "iperm" => 1),
                   "porous" => Dict("porosity" => 0.4, "stone_diameter" => 5e-3, "z_porous" => -5.0)))
    @test isnan(cq.user.structures.porous.cstabn)
end

@testset "finite-volume faces read QRAW where IGMILD edits QBX" begin
    c = _kob_beach(); st = CSHORE.initialize_state(c); jm = st.jmax[1]; nf = 2; sp = 0.6
    for k in 1:nf, j in 1:jm
        st.qbx[j, k] = 1e-5 * sin(0.3j + k); st.qsx[j, k] = -2e-6 * cos(0.2j)
        st.q[j, k] = (st.qbx[j, k] + st.qsx[j, k]) / sp + 1e-6 * (isodd(j) ? 1 : -1)
    end
    qf = zeros(jm - 1, nf)
    st.igmild_now = false; CSHORE._fv_node_faces!(qf, st, nf, 3, jm - 3, sp, false)
    @test qf[10, 2] == 0.5 * ((st.qbx[10, 2] + st.qsx[10, 2]) / sp + (st.qbx[11, 2] + st.qsx[11, 2]) / sp)
    @test qf[2, 1] == 0.0 && qf[jm - 2, 1] == 0.0
    st.igmild_now = true; CSHORE._fv_node_faces!(qf, st, nf, 3, jm - 3, sp, false)
    @test all(qf[f, k] == 0.5 * (st.q[f, k] + st.q[f + 1, k]) for k in 1:nf, f in 3:(jm - 3))
    st.igmild_now = false; CSHORE._fv_node_faces!(qf, st, nf, 3, jm - 3, sp, true)
    @test all(qf[f, k] == 0.5 * (st.q[f, k] + st.q[f + 1, k]) for k in 1:nf, f in 3:(jm - 3))

    g = _kob_beach(gs = [2e-3], fr = [1.0], formula = :original, porous = 0.7, igmild = :on)
    sg = CSHORE.initialize_state(g); CSHORE.step_bc_window!(sg, g, 1); CSHORE.sedtra!(sg, g, 1)
    @test sg.igmild_now
    jwd, jr = sg.jwd, sg.jr; sp1 = 1.0 - g.user.structures.porous.snp
    @test jr > jwd + 2
    edited = [abs(sg.q[j, 1] - (sg.qbx[j, 1] + sg.qsx[j, 1]) / sp1) for j in (jwd + 1):jr]
    @test maximum(edited) > 1e-3 * maximum(abs, view(sg.q, 1:jr, 1))
    qg = zeros(sg.jmax[1] - 1, 1)
    CSHORE._fv_node_faces!(qg, sg, 1, jwd, jr, sp1, false)
    @test all(qg[f, 1] == 0.5 * (sg.q[f, 1] + sg.q[f + 1, 1]) for f in jwd:jr)
    gi = _kob_beach(gs = [2e-3], fr = [1.0], formula = :original, porous = 0.7, igmild = :on, hours = 1.0)
    si = run_simulation!(gi; outdir = mktempdir(), outfile = "i.nc")
    @test maximum(abs.(si.zb[1:si.jmax[1], 1] .- si.zb0[1:si.jmax[1], 1])) > 1e-4
    @test isapprox(CSHORE.mass_budget_terms(si, gi, 1).residual, 0.0; atol = 1e-9)
end

@testset "QRAW faces under IGMILD: in compute_timestep! and on the faces' porosity basis" begin
    for snp in (0.4, 0.5)
        g = _kob_beach(gs = [2e-3], fr = [1.0], formula = :original, porous = 0.7, igmild = :on, snp = snp)
        sp = CSHORE.sediment(g.user).sporo1
        @test CSHORE._qraw_sporo1(g) == 1.0 - snp
        st = CSHORE.initialize_state(g); CSHORE.step_bc_window!(st, g, 1)
        CSHORE.sedtra!(st, g, 1); CSHORE._apply_supply_factor!(st, g, 1); st.supply_factor_applied = true
        @test st.igmild_now && st.jr > st.jwd + 2
        fs = st.jwd:(st.jr - 1)
        qe = [0.5 * ((st.qbx[f, 1] + st.qsx[f, 1]) + (st.qbx[f + 1, 1] + st.qsx[f + 1, 1])) / sp for f in fs]
        CSHORE.compute_timestep!(st, g, 1, 3600.0)
        q0 = st.exner_ws.q_face0; r = (1.0 - snp) / sp
        @test all(isapprox(q0[f, 1], 0.5 * (st.q[f, 1] + st.q[f + 1, 1]) * r; rtol = 1e-12, atol = 1e-18) for f in fs)
        @test maximum(abs.(q0[fs, 1] .- qe)) > 1e-3 * maximum(abs, q0[fs, 1])
    end
    @test CSHORE.sediment(_kob_beach().user).sporo1 != 0.5
end

@testset "fortran_equivalent: one gravel class of size_adaptive runs cshore.f's SEDTRA" begin
    c = _kob_beach(gs = [5e-3], fr = [1.0])
    @test c.user.bed.transport.formula === :size_adaptive && isfinite(CSHORE._stone_ucb(c, 5e-3))
    f = fortran_equivalent(c)
    @test f.user.bed.transport.formula === :original
    @test isnan(CSHORE._stone_ucb(f, 5e-3))
    fp = fortran_equivalent(_kob_beach(gs = [5e-3], fr = [1.0], porous = 0.7))
    @test CSHORE._stone_ucb(fp, 5e-3) ≈ sqrt((CSHORE.sediment(fp.user).sg - 1) * GRAV * 5e-3 * 0.7)
end
