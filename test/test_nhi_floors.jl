function _floor_zone_cfg(fillv; dx_fine = 0.0, hours = 3, fortran = false)
    x, z = beach_dune_profile(dune_height = 2.0, upland_elev = 1.5)
    hb = [620.0 <= xi <= 650.0 ? zi : fillv for (xi, zi) in zip(x, z)]
    t = collect(0.0:3600.0:hours * 3600.0); nt = length(t)
    configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, hardbottom_z = hb, dx_fine = dx_fine),
              forcing = Forcing(time = t, hrms = fill(1.5, nt), tp = fill(10.0, nt), swl = fill(1.2, nt)),
              bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)),
              solver = fortran ? Solver(fortran_numerics = true) : Solver(), mode = :extended)
end

@testset "floor sentinels: -Inf = no floor, bit-identical to a far fill" begin
    for dxf in (0.0, 0.1)
        sa = run_simulation!(_floor_zone_cfg(-100.0; dx_fine = dxf))
        cb = _floor_zone_cfg(-Inf; dx_fine = dxf)
        sb = run_simulation!(cb)
        n = sb.jmax[1]
        @test !any(isnan, sb.zb_hard[1:n, 1])
        @test sa.jmax[1] == n
        @test sa.zb[1:n, 1] == sb.zb[1:n, 1]
        moved = count(abs.(sb.zb[1:n, 1] .- sb.zb0[1:n, 1]) .> 1e-3)
        @test moved > 100
        @test abs(CSHORE.mass_budget_terms(sb, cb, 1).residual) <= 1e-10
        @test sb.hardbottom_injected == 0.0
    end
end

@testset "floor sentinels: the structure edge does not depend on the fill" begin
    st = Dict(f => initialize_state(_floor_zone_cfg(f; dx_fine = 0.1)) for f in (-12.0, -100.0, -1e30, -Inf))
    ref = st[-Inf]; n = ref.jmax[1]
    act = [j for j in 1:n if any(isfinite(s.zb_hard[j, 1]) && s.zb[j, 1] - s.zb_hard[j, 1] < 3.0 for s in values(st))]
    @test length(act) > 200
    for f in (-12.0, -100.0, -1e30)
        @test st[f].zb_hard[act, 1] == ref.zb_hard[act, 1]
        @test st[f].zb[1:n, 1] == ref.zb[1:n, 1]
    end
    xb = ref.xb[1:n]; cov = ref.zb[1:n, 1] .- ref.zb_hard[1:n, 1]
    inside = [j for j in 1:n if 619.5 <= xb[j] <= 650.5]
    @test all(abs.(cov[inside]) .<= 1e-12)
    @test all(cov[[j for j in 1:n if 618.0 <= xb[j] < 619.49 || 650.51 < xb[j] <= 652.0]] .== CSHORE.FLOOR_NONE_COVER)
end

@testset "floor sentinels: -Inf and -100 agree where the outflow limiter binds" begin
    x = collect(0.0:1.0:650.0)
    z = [xi < 200 ? -8.0 + 3.0 * xi / 200 : xi < 410 ? -5.0 + (xi - 200) / 30 : xi < 440 ? 2.0 :
         xi < 450.5 ? 2.0 + (xi - 440) / 3 : xi < 465 ? 5.5 : xi < 479 ? 5.5 - (xi - 465) / 4 :
         2.0 - 0.8 * (xi - 479) / 171 for xi in x]
    th = collect(0.0:1.0:48.0); env = sin.(pi .* th ./ 48) .^ 2
    swl = 3.0 .* env .+ 0.6 .* cos.(2pi .* (th .- 24) ./ 12.42)
    hs = 1.0 .+ 4.0 .* env; tp = 8.0 .+ 6.0 .* env
    run(fillv) = run_simulation!(configure(
        initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.0,
                                    hardbottom_z = [420.0 <= xi <= 450.0 ? zi - 1.0 : fillv for (xi, zi) in zip(x, z)]),
        forcing = Forcing(time = th .* 3600.0, hrms = hs ./ sqrt(2), tp = tp, swl = swl),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)), mode = :extended))
    sa = run(-100.0); sb = run(-Inf)
    n = sa.jmax[1]
    @test maximum(abs.(sa.zb[1:n, 1] .- sa.zb0[1:n, 1])) > 0.5
    @test sa.zb[1:n, 1] == sb.zb[1:n, 1]
    @test sa.qo[1] == sb.qo[1]
end

@testset "floor sentinels: NaN is an error naming the point" begin
    err = try
        _floor_zone_cfg(NaN); nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test occursin("NaN at input point 1", sprint(showerror, err))
    x, z = beach_dune_profile(dune_height = 2.0)
    hb = z .- 1.0; hb[7] = NaN
    t = [0.0, 3600.0]
    @test_throws ArgumentError configure(initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = hb),
                                         forcing = Forcing(time = t, hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]), mode = :extended)
end

@testset "floor sentinels: a scalar level stays a level on a face band" begin
    xh, zh = beach_dune_profile(dune_height = 14.0, upland_elev = 12.0)
    cfg = configure(initial = InitialConditions(x = xh, z = copy(zh), dx = 1.0, hardbottom_z = -2.0, dx_fine = 0.1),
                    forcing = Forcing(time = [0.0, 3600.0], hrms = [1.5, 1.5], tp = [10.0, 10.0], swl = [1.2, 1.2]),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)), mode = :extended)
    st = initialize_state(cfg); n = st.jmax[1]
    lvl = [CSHORE.interp1(xh, [min(-2.0, zi) for zi in zh], xi) for xi in st.xb[1:n]]
    @test n > 2000
    @test st.zb_hard[1:n, 1] == lvl
    @test maximum(st.zb_hard[1:n, 1]) <= -2.0
end
