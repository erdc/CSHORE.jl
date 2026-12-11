using Test, CSHORE, Logging

const _VR = CSHORE._rebuild
_vq(f) = with_logger(f, NullLogger())

function _veg_run_fixed(cfg)
    st = CSHORE.initialize_state(cfg)
    for it in 1:(CSHORE.ntime(cfg.boundary) - 1)
        CSHORE.step_bc_window!(st, cfg, it)
    end
    return st
end
_at(st, xq) = findfirst(>=(xq - 1e-9), st.xb)

const _VX = collect(0.0:1.0:400.0)
const _VZ = [min(-5.0 + xi / 40, 3.0) for xi in _VX]
function _stand(; n = 400.0, b = 0.008, hv = 0.3, rd = 0.3, x0 = 120.0, x1 = 200.0, cd = 1.0, cdm = cd, uproot = true)
    on = [x0 <= xi <= x1 ? 1.0 : 0.0 for xi in _VX]; np = length(_VX)
    VegetationInput(vegcd = cd, vegcdm = cdm, vegn = reshape(n .* on, np, 1), vegb = reshape(b .* on, np, 1),
                    vegd = reshape(hv .* on, np, 1), vegh = reshape(hv .* on, np, 1), vegrd = reshape(rd .* on, np, 1),
                    uproot = uproot)
end
function _beach_cfg(; veg = nothing, mode = 1, fric = 0.015, model = :constant, fv = 1, morph = false,
                    hrms = 1.0, hours = 1, root_binding = false, angle = 0.0, swash = true)
    t = collect(0.0:3600.0:hours * 3600.0)
    configure(initial = InitialConditions(x = _VX, z = copy(_VZ), dx = 1.0, dx_fine = 0.0, allow_unbounded = true),
              forcing = Forcing(time = t, hrms = fill(hrms, length(t)), tp = fill(8.0, length(t)), swl = zeros(length(t)),
                                wang = angle == 0 ? nothing : fill(angle, length(t))),
              bed = Bed(friction = fric, friction_model = model, sediment = SedimentConfig(d50 = 0.3e-3), morphodynamic = morph),
              hydro = Hydrodynamics(dissipation = 1, fv = fv, angle = angle != 0),
              vegetation = veg === nothing ? nothing : Vegetation(drag = veg, mode = mode, root_binding = root_binding),
              solver = Solver(swash_zone = swash), mode = :extended)
end

@testset "vegetation: drag coefficient as given (no KC multiplier)" begin
    h = 0.6; T = 1.2; H0 = 0.03; Cd = 2.2; N = 623.0; b = 0.0094; hv = 0.63; g = 9.81
    x = collect(0.0:0.01:12.0)
    z = [xi <= 6.0 ? -h : min(-h + (xi - 6.0) / 10, 0.3) for xi in x]; np = length(x)
    on = [0.5 <= xi <= 4.1 + 1e-9 ? 1.0 : 0.0 for xi in x]
    veg = VegetationInput(vegcd = Cd, vegcdm = Cd, vegn = reshape(N .* on, np, 1), vegb = reshape(b .* on, np, 1),
                          vegd = reshape(hv .* on, np, 1), vegh = reshape(hv .* on, np, 1), vegrd = reshape(0.3 .* on, np, 1))
    cfg = configure(initial = InitialConditions(x = x, z = z, dx = 0.01, dx_fine = 0.0, allow_unbounded = true),
                    forcing = Forcing(time = [0.0, 3600.0], hrms = [H0, H0], tp = [T, T], swl = [0.0, 0.0]),
                    bed = Bed(friction = 1e-6, morphodynamic = false), hydro = Hydrodynamics(dissipation = 1, fv = 1),
                    vegetation = Vegetation(drag = veg, mode = 3), mode = :extended)
    st = _vq(() -> _veg_run_fixed(cfg))
    om = 2pi / T; k = 1.0
    for _ in 1:100; f = g * k * tanh(k * h) - om^2; k -= f / (g * tanh(k * h) + g * k * h * (1 - tanh(k * h)^2)); end
    cg = 0.5 * (1 + 2k * h / sinh(2k * h)) * om / k
    A = (1 / (2sqrt(pi))) * Cd * b * N * (k * g / (2om))^3 * (sinh(k * min(hv, h))^3 + 3sinh(k * min(hv, h))) / (3k * cosh(k * h)^3)
    Hend = H0 / (1 + 4 * A * H0 / (g * cg) * 3.6)
    Hm = CSHORE.interp1(st.xb[1:st.jmax[1]], sqrt(8.0) .* st.sigma[1:st.jmax[1]], 4.1)
    @test abs(Hm / Hend - 1) <= 0.005
end

@testset "vegetation: fv semantics; friction streaming kept with IVEG=3" begin
    bare = _vq(() -> _veg_run_fixed(_beach_cfg(swash = false)))
    jw = bare.jr - 1
    for fv in 0:3
        c = _vq(() -> _veg_run_fixed(_beach_cfg(veg = _stand(n = 0.0), mode = 3, fv = fv, swash = false)))
        @test c.sigma[1:jw] == bare.sigma[1:jw]
        @test c.wsetup[1:jw] == bare.wsetup[1:jw]
        @test c.h[1:jw] == bare.h[1:jw]
    end
    s0 = _vq(() -> _veg_run_fixed(_beach_cfg(veg = _stand(), mode = 3, fv = 0, swash = false)))
    s1 = _vq(() -> _veg_run_fixed(_beach_cfg(veg = _stand(), mode = 3, fv = 1, swash = false)))
    j = _at(s1, 190.0); j0 = _at(s1, 119.0)
    @test s0.wsetup[j] > s1.wsetup[j]
    @test s0.sigma[1:j0] == s1.sigma[1:j0] && s0.wsetup[1:j0] == s1.wsetup[1:j0]
    u = _VR(_beach_cfg(veg = _stand(), mode = 3).user; hydro = Hydrodynamics(dissipation = 1))
    @test CSHORE.veg_fv(u) == 1
    @test CSHORE.veg_fv(_VR(u; solver = _VR(u.solver; fortran_numerics = true))) == 0
end

@testset "vegetation: stem drag independent of the bed friction" begin
    inc(model, fric, mode) = begin
        b = _vq(() -> _veg_run_fixed(_beach_cfg(fric = fric, model = model)))
        v = _vq(() -> _veg_run_fixed(_beach_cfg(veg = _stand(), mode = mode, fric = fric, model = model)))
        j = _at(b, 180.0)
        sqrt(8.0) * (b.sigma[j] - v.sigma[j])
    end
    for mode in (1, 3)
        ic = inc(:constant, 0.015, mode)
        @test ic > 0.2
        @test abs(inc(:swart, 0.015, mode) / ic - 1) <= 0.05
        @test abs(inc(:constant, 0.0, mode) / ic - 1) <= 0.05
    end
    cfg = _beach_cfg(veg = _stand(cdm = 0.7), mode = 3)
    st = _vq(() -> _veg_run_fixed(cfg))
    nchk = 0
    for j in 1:(st.jr - 1)
        CSHORE.veg_drag(cfg.user).vegn[j, 1] > 0 || continue
        sigt = st.sigsta[j] * st.cp[j]
        a = CSHORE.veg_bed_stress(st, cfg, j, 1, st.h[j], sigt)
        f = CSHORE.veg_momentum_multiplier(st, cfg, j, 1) * st.tbxsta[j]
        @test isapprox(a, f; rtol = 1e-12)
        nchk += 1
    end
    @test nchk > 20
end

@testset "vegetation: root binding off by default, never after uprooting" begin
    @test Vegetation().root_binding == false
    run(veg; rb = false) = _vq(() -> run_simulation!(_beach_cfg(veg = veg, mode = 1, morph = true, hrms = 0.8,
                                                                root_binding = rb)))
    a = run(_stand(rd = 0.3, uproot = false)); b = run(_stand(rd = 0.0, uproot = false))
    @test a.zb == b.zb
    cfg_on = _beach_cfg(veg = _stand(rd = 0.3), mode = 1, morph = true, hrms = 0.8, root_binding = true)
    cfg_off = _beach_cfg(veg = _stand(rd = 0.3), mode = 1, morph = true, hrms = 0.8, root_binding = false)
    s_on = _vq(() -> _veg_run_fixed(cfg_on)); s_off = deepcopy(s_on)
    s_on.uproot .= 0.0; s_off.uproot .= 0.0
    CSHORE.sedtra!(s_on, cfg_on, 1); CSHORE.sedtra!(s_off, cfg_off, 1)
    @test s_on.q_total == s_off.q_total
    s_on.uproot .= 1.0; s_off.uproot .= 1.0
    CSHORE.sedtra!(s_on, cfg_on, 1); CSHORE.sedtra!(s_off, cfg_off, 1)
    @test s_on.q_total != s_off.q_total
end

@testset "vegetation: uprooting test and the uproot flag" begin
    cfgd = _beach_cfg(veg = _stand(), mode = 1, morph = true)
    cfgf = CSHORE._construct(_VR(cfgd.user; solver = _VR(cfgd.user.solver; fortran_numerics = true)))
    for (cfg, gone) in ((cfgd, false), (cfgf, true))
        st = CSHORE.initialize_state(cfg)
        CSHORE.initialize_vegetation_bounds!(st, cfg)
        j = _at(st, 150.0)
        @test st.uproot[j, 1] == 1.0
        st.zb[j, 1] = st.vegzr[j, 1]
        CSHORE.check_vegetation_uprooting!(st, cfg, 1)
        @test (st.uproot[j, 1] == 0.0) == gone
    end
    cfg = _beach_cfg(veg = _stand(rd = 0.0, uproot = false), mode = 1, morph = true)
    st = CSHORE.initialize_state(cfg); CSHORE.initialize_vegetation_bounds!(st, cfg)
    j = _at(st, 150.0); st.zb[j, 1] -= 0.5
    CSHORE.check_vegetation_uprooting!(st, cfg, 1)
    @test st.uproot[j, 1] == 1.0 && st.vegh[j, 1] > 0.3
end

@testset "vegetation presets: geometry, roots, quick_run" begin
    x = collect(0.0:0.5:400.0); z = @. -6.0 + x / 40
    for (f, rng) in ((nbs_eelgrass, (0.2, 2.0)), (nbs_kelp, (2.0, 6.0)))
        for swl in (0.0, 1.0)
            v = f(x, z; swl = swl)
            d = swl .- z
            area = vec(v.vegn) .* vec(v.vegb) .* vec(v.vegh)
            outside = sum(area[(d .< rng[1]) .| (d .> rng[2])])
            @test outside <= 0.01 * sum(area)
            @test maximum(v.vegn) == (f === nbs_eelgrass ? 500.0 : 10.0)
            @test all(v.vegh[v.vegn .> 0] .== v.vegh[argmax(vec(v.vegn))])
            @test v.uproot == false && all(iszero, v.vegrd)
        end
        @test f(x, z; root_depth = 0.1).uproot
    end
    @test nbs_log_jam(x, z; x_center = 200.0).uproot == false
    g = nbs_dune_grass(x, z; x_start = 300.0, x_end = 330.0)
    @test g.uproot && maximum(g.vegrd) == 0.30 && all(g.vegd[g.vegn .> 0] .== 0.5)
    xs = collect(0.0:1.0:300.0); zs = @. -4.0 + xs / 50
    v = nbs_eelgrass(xs, zs)
    cfg = configure(initial = InitialConditions(x = xs, z = copy(zs), dx = 1.0, dx_fine = 0.0, allow_unbounded = true),
                    forcing = Forcing(time = [0.0, 3600.0], hrms = [0.3, 0.3], tp = [6.0, 6.0], swl = [0.0, 0.0]),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3)),
                    hydro = Hydrodynamics(dissipation = 1, fv = 1), vegetation = Vegetation(drag = v, mode = 3), mode = :extended)
    st = _vq(() -> run_simulation!(cfg))
    stand = CSHORE.veg_drag(cfg.user).vegn[1:st.jmax[1], 1] .> 0
    @test count(stand .& (st.uproot[1:st.jmax[1], 1] .== 1.0)) >= 0.95 * count(stand)
    xb, zb, zh = nbs_breakwater(x, z; center_depth = 3.0, width = 10.0, crest_elev = -0.5, side_slope = 0.5)
    raised = findall(zb .> z)
    @test !isempty(raised)
    sl = [abs(zb[i+1] - zb[i]) / (x[i+1] - x[i]) for i in raised[1]:(raised[end]-1) if zb[i] != -0.5 || zb[i+1] != -0.5]
    @test maximum(sl) <= 0.5 + 1e-9
    @test all(zh[raised] .== zb[raised]) && all(zh[setdiff(eachindex(x), raised)] .< minimum(z) - 50)
    @test_throws ArgumentError nbs_breakwater(x, z; center_depth = 20.0)
    xn = collect(0.0:1.0:650.0)
    zn = [xi < 200 ? -8.0 + 3xi / 200 : xi < 410 ? -5.0 + (xi - 200) / 30 : xi < 440 ? 2.0 :
          xi < 450.5 ? 2.0 + (xi - 440) / 3 : 5.5 for xi in xn]
    _, znew, vol = nbs_nourishment(xn, zn; volume = 100.0, x_toe = 440.0)
    @test abs(vol / 100.0 - 1) <= 0.02
    @test maximum(abs.(diff(znew))) <= maximum(abs.(diff(zn))) + 0.1
    @test all(znew .>= zn) && znew[xn .== 440.0][1] == 2.0
    @test_throws ArgumentError nbs_nourishment(xn, zn; volume = 100.0)
    @test_throws ArgumentError quick_run(profile = :planar_beach, nbs = [:eelgrass, :dune_grass], duration_days = 0.01)
end

@testset "vegetation inputs: errors, warnings, .cshore keys" begin
    np = length(_VX)
    bad = VegetationInput(vegcd = 1.0, vegn = ones(np, 1), vegb = fill(0.01, np, 1), vegd = fill(0.3, np, 1))
    @test_throws ArgumentError _beach_cfg(veg = bad)
    @test_logs (:warn, r"zero root depth") match_mode = :any CSHORE.validate(_beach_cfg(veg = _stand(rd = 0.0), mode = 3, morph = true))
    @test_logs (:warn, r"apply to mode 3 only") match_mode = :any CSHORE.validate(_beach_cfg(veg = _stand(), mode = 1, fv = 3))
    @test_logs min_level = Logging.Warn CSHORE.validate(_beach_cfg(veg = _stand(rd = 0.0, uproot = false), mode = 3, morph = true))
    d = mktempdir()
    open(joinpath(d, "veg.csv"), "w") do io
        println(io, "x,vegn,vegb,vegd,vegh,vegrd")
        println(io, "100.0,200,0.004,0.5,0.5,0.3"); println(io, "110.0,200,0.004,0.5,0.5,0.3")
    end
    xb = collect(0.0:1.0:200.0)
    v = CSHORE._load_vegetation(Dict{String,Any}("vegcd" => 1.2, "veg_file" => "veg.csv", "uproot" => false), d, xb)
    @test v.vegn[101, 1] == 200.0 && v.vegn[111, 1] == 200.0 && v.vegn[100, 1] == 0.0 && v.vegn[112, 1] == 0.0
    @test v.vegrd[105, 1] == 0.3 && v.uproot == false && v.vegcdm == 1.2
    @test_throws ArgumentError CSHORE._load_vegetation(Dict{String,Any}("vegn" => 100.0, "vegb" => 0.01, "vegd" => 0.3), d, xb)
    v2 = CSHORE._load_vegetation(Dict{String,Any}("vegn" => 100.0, "vegb" => 0.01, "vegd" => 0.3, "x_start" => 50.0,
                                                   "x_end" => 60.0, "vegrd" => 0.2), d, xb)
    @test count(>(0), v2.vegn) == 11 && v2.vegrd[55, 1] == 0.2 && v2.vegrd[40, 1] == 0.0
end

@testset "runup wire height (cshore.f RWH)" begin
    @test Structures().runup_wire_height == 0.02
    @test CSHORE.runup_wire_height(_beach_cfg().user) == 0.02
    @test_throws ArgumentError configure(initial = InitialConditions(x = _VX, z = copy(_VZ), dx = 1.0, allow_unbounded = true),
        forcing = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.015, morphodynamic = false), structures = Structures(crest_width = 0.1), mode = :extended)
    f = joinpath(@__DIR__, "data", "fortran_flags", "ex_iveg1.infile")
    @test CSHORE.runup_wire_height(_vq(() -> read_infile(f; strict = false, fortran = true)).user) == 0.02
    t = mktempdir(); g = joinpath(t, "infile")
    write(g, replace(read(f, String), "0.0200                               ->RWH" => "0.0000                               ->RWH"))
    @test CSHORE.runup_wire_height(_vq(() -> read_infile(g; strict = false, fortran = true)).user) == 0.0
end
