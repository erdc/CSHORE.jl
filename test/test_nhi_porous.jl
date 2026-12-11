function _revet_cfg(; revet = true, hours = 6)
    x, z = beach_dune_profile(dune_height = 3.0, upland_elev = 2.5)
    t = collect(0.0:3600.0:hours * 3600.0); nt = length(t)
    pz, por, hb = nbs_gravel_revetment(x, z; thickness = 1.0, Dn50 = 0.05, x_start = 605.0, x_end = 630.0)
    cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.0,
                                                hardbottom_z = revet ? hb : -100.0),
                    forcing = Forcing(time = t, hrms = fill(1.5, nt), tp = fill(10.0, nt), swl = fill(1.2, nt)),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)),
                    structures = revet ? Structures(porous = por) : nothing, mode = :extended)
    return cfg, pz, por, hb
end

@testset "permeable layer: a local revetment leaves the beach around it mobile" begin
    cfg, pz, por, hb = _revet_cfg()
    @test count(isfinite, hb) == 26 && all(==(-Inf), hb[.!isfinite.(hb)])
    @test por.ztop[:, 1] == cfg.user.initial.z
    sr = run_simulation!(cfg)
    cb, _ = _revet_cfg(revet = false)
    sb = run_simulation!(cb)
    n = sr.jmax[1]; xb = sr.xb[1:n]
    outside = [!(604.0 <= xi <= 631.0) for xi in xb]
    dzr = sr.zb[1:n, 1] .- sr.zb0[1:n, 1]; dzb = sb.zb[1:n, 1] .- sb.zb0[1:n, 1]
    mb = outside .& (abs.(dzb) .> 1e-3)
    @test count(mb) > 300
    @test count(mb .& (abs.(dzr) .> 1e-3)) >= 0.9 * count(mb)
    hpp = sr.hp_por[1:n, 1]
    @test maximum(hpp) ≈ 1.0 atol = 1e-12
    @test all(hpp[outside] .== 0.0)
    fin = isfinite.(sr.zb_hard[1:n, 1])
    @test all(sr.zb[1:n, 1][fin] .>= sr.zb_hard[1:n, 1][fin])
    @test abs(CSHORE.mass_budget_terms(sr, cfg, 1).residual) <= 1e-10
    @test sr.hardbottom_injected == 0.0
end

@testset "permeable layer: its thickness does not depend on the erosion floor" begin
    x = collect(0.0:0.5:400.0); xt = 200.0; xc = xt + (1.0 + 1.5) / 0.2
    z = [xi <= 150.0 ? -4.0 : xi <= xt ? -4.0 + (xi - 150.0) * 2.5 / 50.0 : xi <= xc ? -1.5 + 0.2 * (xi - xt) : 1.0 for xi in x]
    keep = x .<= xc + 10.0; x = x[keep]; z = z[keep]
    pz = [xi >= xt ? zi - 1.0 : zi for (xi, zi) in zip(x, z)]
    t = [0.0, 3600.0, 7200.0]
    q(hb) = run_simulation!(configure(
        initial = InitialConditions(x = x, z = z, dx = 0.5, hardbottom_z = hb),
        forcing = Forcing(time = t, hrms = fill(0.71, 3), tp = fill(8.0, 3), swl = zeros(3)),
        bed = Bed(friction = 0.05, morphodynamic = false),
        structures = Structures(porous = CSHORE.PorousInput(x, pz; porosity = 0.4, stone_diameter = 0.10)), mode = :extended)).qo[1]
    q0 = q(nothing)
    @test q0 > 5e-4
    @test q(fill(-100.0, length(x))) == q0
    @test q(fill(-Inf, length(x))) == q0
end

@testset "permeable layer: the floor and the bound check" begin
    x, z = beach_dune_profile(dune_height = 3.0)
    t = [0.0, 3600.0]
    pz = z .- 1.0
    mk(solver; ic = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.0)) =
        configure(initial = ic,
                  forcing = Forcing(time = t, hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
                  bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)),
                  structures = Structures(porous = CSHORE.PorousInput(x, pz; stone_diameter = 0.05)), solver = solver, mode = :extended)
    err = try; mk(Solver()); nothing; catch e; e; end
    @test err isa ArgumentError && occursin("permeable only", sprint(showerror, err))
    cf = mk(Solver(fortran_numerics = true))
    sf = initialize_state(cf)
    zr = [CSHORE.interp1(x, pz, xi) for xi in sf.xb[1:sf.jmax[1]]]
    CSHORE.smooth_boxcar!(zr, 1 + CSHORE._nint(CSHORE.window_hrms_max(cf) / cf.grid.dx))
    @test sf.zb_hard[1:sf.jmax[1], 1] == zr
    @test !sf.por_sep
    @test :PorousInput in names(CSHORE)
    p = CSHORE.PorousInput(xpinp = reshape(copy(x), :, 1), zpinp = reshape(copy(pz), :, 1), npinp = [length(x)],
                    cstabn = 0.8, ztop = reshape(copy(z), :, 1))
    @test_throws ArgumentError configure(
        initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.0, hardbottom_z = -10.0),
        forcing = Forcing(time = t, hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)), structures = Structures(porous = p), mode = :extended)
end

@testset "permeable layer: -Inf is rejected where the floor is the layer bottom" begin
    x, z = beach_dune_profile(dune_height = 3.0, upland_elev = 2.5)
    pz, por, hb = nbs_gravel_revetment(x, z; thickness = 1.0, Dn50 = 0.05, x_start = 605.0, x_end = 630.0)
    t = [0.0, 3600.0]
    F = Forcing(time = t, hrms = [1.5, 1.5], tp = [10.0, 10.0], swl = [1.2, 1.2])
    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4))
    mk(h; kw...) = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.0, hardbottom_z = h),
                             forcing = F, bed = bed; kw..., mode = :extended)
    err = try; mk(hb; structures = Structures(porous = por), solver = Solver(fortran_numerics = true)); nothing; catch e; e; end
    @test err isa ArgumentError && occursin("bottom of the permeable layer", sprint(showerror, err))
    wm = [605.0 <= xi <= 630.0 ? 1.0 : 0.0 for xi in x]
    por0 = CSHORE.PorousInput(x, pz; stone_diameter = 0.05)
    @test_throws ArgumentError mk(hb; structures = Structures(porous = por0, wire_mesh = wm))
    sf = initialize_state(mk(pz; structures = Structures(porous = por), solver = Solver(fortran_numerics = true)))
    n = sf.jmax[1]
    @test all(isfinite, sf.hp[1:n, 1])
    @test maximum(sf.hp[1:n, 1]) ≈ 1.0 atol = 1e-12
    @test initialize_state(mk(hb; structures = Structures(porous = por))).por_sep
end

@testset "permeable layer: the layer and its floor end together on a face band" begin
    x, z = beach_dune_profile(dune_height = 3.0, upland_elev = 2.5)
    pz, por, hb = nbs_gravel_revetment(x, z; thickness = 1.0, Dn50 = 0.05, x_start = 605.0, x_end = 630.0)
    cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.1, hardbottom_z = hb),
                    forcing = Forcing(time = [0.0, 3600.0], hrms = [1.5, 1.5], tp = [10.0, 10.0], swl = [1.2, 1.2]),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)), structures = Structures(porous = por), mode = :extended)
    st = initialize_state(cfg); n = st.jmax[1]
    hpp = st.hp_por[1:n, 1]; cover = st.zb[1:n, 1] .- st.zb_hard[1:n, 1]
    inband = [604.0 <= xi <= 631.0 for xi in st.xb[1:n]]
    @test count(inband) > 200
    @test all((hpp .> 1e-9) .== (cover .< 1e-9))
    @test maximum(hpp) ≈ 1.0 atol = 1e-12
    @test all(h -> h < 1e-9 || abs(h - 1.0) < 1e-9, hpp)
end
