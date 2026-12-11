using Test, CSHORE

@testset "frozen cover keeps its composition through freeze and thaw" begin
    dx = 1.0
    x = collect(0.0:dx:60.0); z = [-2.0 + 0.06 * xi for xi in x]
    nt = 3; t = collect(0.0:1800.0:(nt - 1) * 1800.0)
    mk(gs, fr) = configure(
        initial = InitialConditions(allow_unbounded = true, dx = dx, x = x, z = z, T_init = -3.0, T_lower = -5.0,
                                    composition = BedComposition(grain_sizes = gs, fractions = fr, nlayers = 3,
                                                                 layer_thickness = 0.1, porosity = 0.4)),
        forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(0.5, nt), swl = fill(0.0, nt),
                          thermal = ThermalForcing(time = t, T_air = fill(8.0, nt), T_water = fill(4.0, nt))),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4)),
        thermal = Thermal(moisture = 0.5),
        numerics = Numerics(thermal_nz = 60, thermal_dz = 0.05), mode = :extended)
    cfg = mk([2e-4, 5e-3], [0.5, 0.5])
    st = CSHORE.initialize_state(cfg); l = 1; j = 40
    mpm = 2650.0 * 0.6; lm = 0.1 * mpm
    @test st.thermal !== nothing
    for il in 1:3; st.bed_mass[j, il, :] .= [lm, 0.0]; end
    st.buried_mass[j, :] .= [0.05 * mpm, 0.0]
    st.zb_hard[j, l] = st.zb[j, l] - 1.0; CSHORE._update_hp_from_hardbottom!(st, l)
    c1 = sum(st.bed_mass[j, :, 1]) + st.buried_mass[j, 1]
    st.zb_hard[j, l] = st.zb[j, l]; CSHORE._update_hp_from_hardbottom!(st, l)
    CSHORE._column_sync_cover!(st, cfg, l)
    @test sum(st.bed_mass[j, :, :]) < 1e-9 * lm
    @test st.frozen_mass[j, 1] ≈ c1
    @test st.frozen_mass[j, 2] == 0.0
    st.zb_hard[j, l] = st.zb[j, l] - 0.35; CSHORE._update_hp_from_hardbottom!(st, l)
    CSHORE._column_sync_cover!(st, cfg, l)
    @test sum(st.bed_mass[j, :, 2]) < 1e-9 * lm
    @test sum(st.bed_mass[j, :, 1]) ≈ 3lm
    @test st.frozen_mass[j, 1] ≈ c1 - 3lm
    st.zb_hard[j, l] = st.zb[j, l] - 2.0; CSHORE._update_hp_from_hardbottom!(st, l)
    jm = st.jmax[l]; pk = zeros(jm, 2); pk[j, 1] = 2lm
    CSHORE._column_exchange!(st, cfg, pk, jm, 3, 2)
    @test st.frozen_mass[j, 1] < 1e-9 * lm
    @test sum(st.bed_mass[j, :, 1]) ≈ lm + 0.05mpm + 0.5 * 0.15mpm
    @test sum(st.bed_mass[j, :, 2]) ≈ 0.5 * 0.15mpm

    cfg1 = mk([2e-4], [1.0]); s1 = CSHORE.initialize_state(cfg1)
    s1.zb_hard[j, l] = s1.zb[j, l] - 1.0; CSHORE._update_hp_from_hardbottom!(s1, l); CSHORE._column_sync_cover!(s1, cfg1, l)
    s1.zb_hard[j, l] = s1.zb[j, l]; CSHORE._update_hp_from_hardbottom!(s1, l); CSHORE._column_sync_cover!(s1, cfg1, l)
    @test all(iszero, s1.frozen_mass)
end

@testset "every size class survives freeze and thaw in a full run" begin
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
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 4e-4), seaward_sediment = :closed),
        thermal = Thermal(moisture = 0.5),
        numerics = Numerics(thermal_nz = 40, thermal_dz = 0.05), mode = :extended)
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
    M0 = inventory(st); fmax = 0.0; gave_back = false
    for it in 1:nt - 1
        CSHORE.step_bc_window!(st, cfg, it)
        fz = sum(st.frozen_mass)
        fz < fmax * (1 - 1e-6) && (gave_back = true)
        fmax = max(fmax, fz)
    end
    M1 = inventory(st)
    @test fmax > 0.0 && gave_back
    @test isapprox(sum(M1), sum(M0); rtol = 1e-10)
    for k in 1:nf
        @test isapprox(M1[k], M0[k]; rtol = 1e-9)
    end
end

@testset "a cover thinner than the window freezes only the sediment that exists" begin
    dx = 2.0; x = collect(0.0:dx:120.0)
    zq(xi) = xi <= 80 ? -3.0 + 3.0 * xi / 80 : xi <= 100 ? 0.05 * (xi - 80) : 1.0 + 0.2 * (xi - 100)
    z = zq.(x); cover = 0.02; hb = z .- cover
    nt = 13; dt = 3 * 3600.0; t = collect(0.0:dt:(nt - 1) * dt)
    gs = [1.5e-4, 3e-4, 1.2e-3]; fr = [0.3, 0.4, 0.3]
    cfg = configure(
        initial = InitialConditions(x = x, z = copy(z), dx = dx, hardbottom_z = hb, T_init = -3.0, T_lower = -3.0,
                                    composition = BedComposition(grain_sizes = gs, fractions = fr, nlayers = 3,
                                                                 layer_thickness = 0.1, porosity = 0.4)),
        forcing = Forcing(time = t, hrms = fill(0.8, nt), tp = fill(8.0, nt),
                          swl = [0.3 + 0.5 * sin(2pi * ti / 43200) for ti in t],
                          thermal = ThermalForcing(time = t, T_air = [i <= 4 ? 15.0 : i <= 8 ? -25.0 : 20.0 for i in 1:nt],
                                                   T_water = [i <= 4 || i > 8 ? 6.0 : -1.5 for i in 1:nt])),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4), seaward_sediment = :closed),
        thermal = Thermal(moisture = 0.2), numerics = Numerics(thermal_nz = 60, thermal_dz = 0.01), mode = :extended)
    mpm = 2650.0 * 0.6
    st = CSHORE.initialize_state(cfg); n = st.jmax[1]
    real0 = [sum(max(st.zb[j, 1] - st.thermal.zb_hard_init[j], 0.0) * st.dxc[j] for j in 1:n) * mpm * fr[k] for k in 1:3]
    inv(s) = [sum((sum(s.bed_mass[j, :, k]) + s.buried_mass[j, k] + s.frozen_mass[j, k]) * s.dxc[j] for j in 1:n) for k in 1:3]
    @test isapprox(inv(st), real0; rtol = 1e-12)
    froze = false
    for it in 1:nt - 1
        CSHORE.step_bc_window!(st, cfg, it)
        froze |= sum(st.frozen_mass) > 0.0
    end
    @test froze
    for k in 1:3
        @test isapprox(inv(st)[k], real0[k]; rtol = 1e-9)
    end
end
