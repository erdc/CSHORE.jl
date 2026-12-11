using Test, CSHORE

_band_was = CSHORE.DEFAULT_FACE_BAND[]
CSHORE.DEFAULT_FACE_BAND[] = false
try
@testset "aeolian supply limit and per-fraction inventory" begin

    @testset "thermal + aeolian keeps the mass budget" begin
        x = collect(0.0:5.0:300.0)
        z = [xi < 200 ? -6.0 + 6.0 * (xi / 200) : (xi - 200) * 0.05 for xi in x]
        nwin = 13; t = collect(0.0:3600.0:(nwin - 1) * 3600.0)
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 5.0, hardbottom_z = -20.0, T_init = -2.0, T_lower = -2.0),
                        forcing = Forcing(time = t, hrms = fill(1.2, nwin), tp = fill(6.0, nwin), swl = fill(0.2, nwin),
                                          wind = WindForcing(time = t, w10 = fill(16.0, nwin), wangle = fill(15.0, nwin)),
                                          thermal = ThermalForcing(time = t, T_air = fill(15.0, nwin), T_water = fill(3.0, nwin))),
                        bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = 2.5e-4, effb = 1.8e-5, efff = 9e-4)),
                        aeolian = Aeolian(), thermal = Thermal(moisture = 0.5),
                        numerics = Numerics(mass_budget_check = :error, thermal_nz = 40, thermal_dz = 0.05), mode = :extended)
        st = run_simulation!(cfg)
        b = CSHORE.mass_budget_terms(st, cfg, 1)
        @test b.export_aeolian > 0.1
        @test st.hardbottom_injected == 0.0
        @test st.ae_floor_trips == 0
        @test abs(b.residual) < 1e-10
    end

    @testset "thin cover on a hard layer, $(nf) fraction(s), cover $(cover) m" for (nf, cover) in
            ((1, 0.0), (1, 0.002), (3, 0.0), (3, 0.002), (3, 0.02))
        hrms = cover == 0.0 ? 0.01 : 0.3
        xp = [0.0, 300.0, 330.0, 345.0, 365.0, 372.0, 392.0, 430.0]
        zp = [-6.0, 0.0, 1.5, 2.0, 5.0, 5.0, 3.0, 3.0]
        x = collect(0.0:2.0:430.0); z = [CSHORE.interp1(xp, zp, xi) for xi in x]
        nt = 7; t = collect(0.0:3600.0:6 * 3600.0)
        hb = [300 <= xi < 345 ? zi - cover : -100.0 for (xi, zi) in zip(x, z)]
        comp = nf == 1 ? BedComposition() : BedComposition(grain_sizes = [2e-4, 3e-4, 6e-4], fractions = [0.3, 0.4, 0.3])
        cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 2.0, hardbottom_z = hb, composition = comp),
                        forcing = Forcing(time = t, hrms = fill(hrms, nt), tp = fill(6.0, nt), swl = fill(0.0, nt),
                                          wind = WindForcing(time = t, w10 = fill(14.0, nt), wangle = fill(0.0, nt))),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)),
                        aeolian = Aeolian(), vegetation = Vegetation(cover = DensityVegetation(vegrho = [xi >= 345 ? 0.8 : 0.0 for xi in x])),
                        numerics = Numerics(mass_budget_check = :off), mode = :extended)
        st = run_simulation!(cfg); n = st.jmax[1]
        b = CSHORE.mass_budget_terms(st, cfg, 1)
        @test st.hardbottom_injected < 1e-12
        @test st.ae_floor_trips == 0
        @test abs(b.residual) < 1e-10
        @test st.bed_supply_shortfall < 1e-12
        @test all(st.zb[j, 1] >= st.zb_hard[j, 1] - 1e-12 for j in 1:n)
        dune = sum(max(st.zb[j, 1] - st.zb0[j, 1], 0.0) * st.dxc[j] for j in 1:n if st.xb[j] >= 345)
        cover == 0.0 ? (@test dune < 1e-3) : (@test dune > 0.01)
    end

    @testset "Thermal() without hardbottom_z: frozen ground does not blow" begin
        x = collect(0.0:2.0:400.0); z = [xi <= 100 ? -2.0 + 3.0 * xi / 100 : 1.0 for xi in x]
        nw = 7; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        mk(th) = configure(initial = InitialConditions(x = x, z = copy(z), dx = 2.0, T_init = -8.0, T_lower = -8.0,
                                                        allow_unbounded = th === nothing),
                           forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                             wind = WindForcing(time = t, w10 = fill(15.0, nw), wangle = zeros(nw)),
                                             thermal = th === nothing ? nothing :
                                                       ThermalForcing(time = t, T_air = fill(-10.0, nw), T_water = fill(-1.0, nw))),
                           bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = 2.5e-4)),
                           aeolian = Aeolian(), thermal = th, numerics = Numerics(mass_budget_check = :off,
                                                                                    thermal_nz = 40, thermal_dz = 0.05), mode = :extended)
        st0 = run_simulation!(mk(nothing))
        @test st0.ae_loss_landward > 0.1
        cfg = mk(Thermal(moisture = 0.2))
        st = run_simulation!(cfg); n = st.jmax[1]
        dry = [j for j in 1:n if st.zb0[j, 1] > 0.5]
        @test maximum(st.zb_hard[j, 1] - st.zb0[j, 1] for j in dry) > -1e-6
        @test st.ae_loss_landward < 1e-12
        @test maximum(st.zb0[j, 1] - st.zb[j, 1] for j in dry) < 1e-9
        @test st.hardbottom_injected < 1e-12
        @test st.ae_floor_trips == 0
    end

    @testset "thin multifraction cover: column = min(window, cover), every class conserved" begin
        x = collect(0.0:2.0:300.0)
        zp(xi) = xi <= 200 ? -5.0 + 5.0 * xi / 200 : xi <= 250 ? 0.04 * (xi - 200) :
                 xi <= 262 ? 2.0 + 0.25 * (xi - 250) : 5.0
        z = zp.(x)
        nw = 7; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        gs, fr = [1.5e-4, 3.0e-4, 6.0e-4], [0.3, 0.4, 0.3]
        cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 2.0, hardbottom_z = z .- 0.05,
                                                    composition = BedComposition(grain_sizes = gs, fractions = fr)),
                        forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                          wind = WindForcing(time = t, w10 = fill(16.0, nw), wangle = zeros(nw))),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3.0e-4)),
                        aeolian = Aeolian(kernel = AeolianConfig(deposition_shape = :triangular, dune_decay_length = 20.0)),
                        vegetation = Vegetation(cover = ContourVegetation(z_contour = 2.5)),
                        numerics = Numerics(mass_budget_check = :error), mode = :extended)
        st = CSHORE.initialize_state(cfg); jm = st.jmax[1]
        pc = CSHORE.ProvenanceConfig(["all"], ones(Int, cfg.grid.nn)); prov = CSHORE.init_provenance(pc, st, cfg)
        ρ = CSHORE.sediment(cfg.user).sg * 1000.0 * (1 - cfg.user.initial.composition.porosity)
        nf = 3; nl = size(st.bed_mass, 2); win = nl * cfg.user.initial.composition.layer_thickness * ρ
        col(j) = sum(max(st.bed_mass[j, il, k], 0.0) for il in 1:nl, k in 1:nf)
        cover(j) = max(st.zb[j, 1] - CSHORE._sed_floor(st, j, 1), 0.0) * ρ
        function inventory()
            M = zeros(nf)
            for j in 1:jm
                c = 0.0; bsum = 0.0
                for k in 1:nf
                    ck = sum(max(st.bed_mass[j, il, k], 0.0) for il in 1:nl); bk = max(st.buried_mass[j, k], 0.0)
                    M[k] += (ck + bk) * st.dxc[j]; c += ck; bsum += bk
                end
                below = max(cover(j) - c - bsum, 0.0)
                for k in 1:nf; M[k] += below * st.reservoir_frac[j, k] * st.dxc[j]; end
            end
            return M ./ ρ
        end
        CSHORE._column_sync_cover!(st, cfg, 1)
        M0 = inventory(); worst = 0.0
        for it in 1:nw - 1
            CSHORE.step_bc_window!(st, cfg, it; prov_state = prov, prov_cfg = pc)
            worst = max(worst, maximum(abs(col(j) - min(win, cover(j))) for j in 1:jm))
        end
        dune = sum(max(st.zb[j, 1] - st.zb0[j, 1], 0.0) * st.dxc[j] for j in 1:jm if st.xb[j] >= 250)
        @test dune > 0.02
        @test st.ae_loss_landward < 1e-12
        @test worst < 1e-6
        @test st.bed_supply_shortfall < 1e-12
        M1 = inventory(); E = vec(sum(prov.exported_src .- prov.imported_src; dims = 2)) ./ ρ
        for k in 1:nf
            @test isapprox(M1[k] + E[k], M0[k]; atol = 1e-9)
        end
    end

    @testset "dt_aeolian_max sub-steps the window" begin
        X = collect(0.0:1.0:400.0); Z = [x <= 50 ? -2.0 + 3.0 * x / 50 : 1.0 for x in X]
        function run_day(nw, dtmax)
            t = collect(range(0.0, 86400.0; length = nw + 1)); n = nw + 1
            cfg = configure(initial = InitialConditions(x = X, z = copy(Z), dx = 1.0, hardbottom_z = -20.0,
                                                        composition = BedComposition(grain_sizes = [1.5e-4, 5.0e-4], fractions = [0.1, 0.9])),
                            forcing = Forcing(time = t, hrms = zeros(n), tp = fill(8.0, n), swl = zeros(n),
                                              wind = WindForcing(time = t, w10 = fill(20.0, n), wangle = zeros(n))),
                            bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = 4.4e-4)),
                            aeolian = Aeolian(kernel = AeolianConfig(dt_aeolian_max = dtmax)), mode = :extended)
            st = run_simulation!(cfg)
            return st.zb[1:st.jmax[1], 1], st
        end
        z24, s24 = run_day(24, Inf); z1, s1 = run_day(1, Inf); z1s, s1s = run_day(1, 3600.0)
        dry = [j for j in eachindex(X) if X[j] >= 50]
        d_one = maximum(abs(z1[j] - z24[j]) for j in dry); d_sub = maximum(abs(z1s[j] - z24[j]) for j in dry)
        @test d_one > 0.01
        @test d_sub < 0.5 * d_one
        @test s1s.ae_supply_limited < 1e-12 && s1.ae_supply_limited > 0.1
    end
end
finally
    CSHORE.DEFAULT_FACE_BAND[] = _band_was
end
