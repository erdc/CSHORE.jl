using Test, CSHORE

_band_was = CSHORE.DEFAULT_FACE_BAND[]
CSHORE.DEFAULT_FACE_BAND[] = false
try
@testset "aeolian: calm windows, the dry-beach edge and the run state" begin
    flatx = collect(0.0:1.0:400.0)
    flatz = [x <= 50 ? -2.0 + 3.0 * x / 50 : 1.0 for x in flatx]
    function flatcfg(; hrms, w10, wangle = 0.0, nw = 7, comp = BedComposition(grain_sizes = [2.5e-4], fractions = [1.0]),
                     d50 = 2.5e-4, kernel = AeolianConfig())
        t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        configure(initial = InitialConditions(x = flatx, z = copy(flatz), dx = 1.0, allow_unbounded = true, composition = comp),
                  forcing = Forcing(time = t, hrms = fill(hrms, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                    wind = WindForcing(time = t, w10 = fill(w10, nw), wangle = fill(wangle, nw))),
                  bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = d50)), aeolian = Aeolian(kernel = kernel), mode = :extended)
    end

    @testset "wind-only run from t = 0 exports the capacity" begin
        d = 2.5e-4; u10 = 15.0; T = 6 * 3600.0
        k = AeolianConfig()
        ust = u10 * k.karman / log(k.z_meas / max(k.z0_factor * d, 1e-6))
        ust_t = 0.1 * sqrt(CSHORE.GRAV * d * (2650.0 / 1.225))
        qcap = k.Ck * (k.rho_air / CSHORE.GRAV) * (ust - ust_t) * (ust + ust_t)^2 / 2650.0
        for hr in (0.0, 0.3)
            st = run_simulation!(flatcfg(; hrms = hr, w10 = u10))
            @test isapprox(st.ae_loss_landward, qcap * T; rtol = 1e-6)
        end
    end

    @testset "the threshold uses the configured grain and air densities" begin
        d = 2.5e-4; u10 = 15.0; T = 6 * 3600.0; sg = 3.0
        k = AeolianConfig(rho_air = 1.1)
        ust = u10 * k.karman / log(k.z_meas / max(k.z0_factor * d, 1e-6))
        ust_t = 0.1 * sqrt(CSHORE.GRAV * d * (sg * 1000.0 / k.rho_air))
        qcap = k.Ck * (k.rho_air / CSHORE.GRAV) * (ust - ust_t) * (ust + ust_t)^2 / (sg * 1000.0)
        nw = 7; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        cfg = configure(initial = InitialConditions(x = flatx, z = copy(flatz), dx = 1.0, allow_unbounded = true),
                        forcing = Forcing(time = t, hrms = fill(0.0, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                          wind = WindForcing(time = t, w10 = fill(u10, nw), wangle = zeros(nw))),
                        bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = d, sg = sg)),
                        aeolian = Aeolian(kernel = k), mode = :extended)
        st = run_simulation!(cfg)
        @test isapprox(st.ae_loss_landward, qcap * T; rtol = 1e-6)
        @test maximum(st.ust_threshold) ≈ ust_t rtol = 1e-12
    end

    @testset "calm windows read the current surface, not a stale one" begin
        comp = BedComposition(grain_sizes = [2.0e-4, 4.0e-3], fractions = [0.5, 0.5])
        cfg = flatcfg(; hrms = 0.0, w10 = 15.0, comp = comp, d50 = 8.9e-4)
        st = CSHORE.initialize_state(cfg); jm = st.jmax[1]
        for j in 1:jm
            m1 = sum(st.bed_mass[j, 1, :]); st.bed_mass[j, 1, 1] = 0.0; st.bed_mass[j, 1, 2] = m1
            st.active_frac[j, 1] = 0.5; st.active_frac[j, 2] = 0.5
        end
        fines0 = sum(st.bed_mass[1:jm, :, 1])
        for it in 1:6; CSHORE.step_bc_window!(st, cfg, it); end
        @test st.ae_loss_landward < 1e-12
        @test sum(st.bed_mass[1:jm, :, 1]) ≈ fines0 rtol = 1e-12
    end

    @testset "the dry-beach edge is above the water" begin
        cfg = flatcfg(; hrms = 0.0, w10 = 15.0, nw = 2)
        st = CSHORE.initialize_state(cfg); jm = st.jmax[1]
        jw = findlast(j -> st.zb[j, 1] < 0.0, 1:jm)
        st.jswl[1] = jw + 1; st.jdry = jw
        st.active_frac[1:jm, 1] .= 1.0; st.time = 3600.0
        z0 = st.zb[1:jm, 1]
        CSHORE._update_hp_from_hardbottom!(st, 1)
        CSHORE._step_aeolian_line!(st, cfg, 1, 3600.0)
        @test st.ae_loss_landward > 0.0
        @test all(st.zb[j, 1] == z0[j] for j in 1:jm if z0[j] <= 0.0)
    end

    @testset "submerged cells landward of the edge: no pickup, the load settles" begin
        x = collect(0.0:1.0:320.0)
        z = [xi <= 200 ? -5.0 + 5.0 * xi / 200 : xi <= 230 ? 0.05 * (xi - 200) : xi <= 240 ? 1.5 - 0.2 * (xi - 230) :
             xi <= 270 ? -0.5 : xi <= 275 ? -0.5 + 0.3 * (xi - 270) : 1.0 for xi in x]
        nw = 4; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true),
                        forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                          wind = WindForcing(time = t, w10 = fill(15.0, nw), wangle = zeros(nw))),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4)), aeolian = Aeolian(), mode = :extended)
        st = run_simulation!(cfg); jm = st.jmax[1]
        lag = [j for j in 1:jm if 242 <= st.xb[j] <= 268]
        @test minimum(st.zb[j, 1] - st.zb0[j, 1] for j in lag) >= 0.0
        @test sum((st.zb[j, 1] - st.zb0[j, 1]) * st.dxc[j] for j in lag) > 0.01
        jin = findlast(j -> st.xb[j] <= 241, 1:jm); jout = lag[end]
        @test st.qae[jout] < 0.01 * st.qae[jin]
    end

    @testset "moisture clock stamped on a calm-wind window" begin
        nw = 4; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        cfg = configure(initial = InitialConditions(x = flatx, z = [x <= 50 ? -2.0 + 3.0 * x / 50 : 1.0 - 0.8 * min((x - 50) / 50, 1.0) for x in flatx],
                                                    dx = 1.0, allow_unbounded = true),
                        forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(8.0, nw), swl = [0.5, 0.0, 0.0, 0.0],
                                          wind = WindForcing(time = t, w10 = [0.0, 0.0, 15.0, 15.0], wangle = zeros(nw))),
                        bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = 2.5e-4)),
                        aeolian = Aeolian(kernel = AeolianConfig(dry_time = 6 * 3600.0, moisture = 0.3, moisture_dry = 0.0)), mode = :extended)
        st = CSHORE.initialize_state(cfg)
        CSHORE.step_bc_window!(st, cfg, 1)
        CSHORE.step_bc_window!(st, cfg, 2)
        j = findfirst(j -> 0.05 < st.zb[j, 1] < 0.45 && st.xb[j] > 60, 1:st.jmax[1])
        @test st.ae_t_last_wet[j] == 3600.0
        @test st.ae_moisture[j] ≈ 0.3 * (1 - 3600.0 / (6 * 3600.0))
    end

    @testset "window_mean: the kernel reads its own window's mean" begin
        nw = 6; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        cfg = configure(initial = InitialConditions(x = flatx, z = copy(flatz), dx = 1.0, allow_unbounded = true),
                        forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(8.0, nw), swl = zeros(nw), window_mean = true,
                                          wind = WindForcing(time = t, w10 = [0.0, 0.0, 0.0, 20.0, 20.0, 20.0], wangle = zeros(nw))),
                        bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = 2.5e-4)), aeolian = Aeolian(), mode = :extended)
        st = CSHORE.initialize_state(cfg); loss = Float64[]
        for it in 1:nw - 1; CSHORE.step_bc_window!(st, cfg, it); push!(loss, st.ae_loss_landward); end
        @test loss[2] == 0.0
        @test loss[3] > 0.0
        @test loss[4] - loss[3] > loss[3]
    end

    @testset "without window_mean the kernel reads the window start, as the waves do" begin
        nw = 6; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        cfg = configure(initial = InitialConditions(x = flatx, z = copy(flatz), dx = 1.0, allow_unbounded = true),
                        forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                          wind = WindForcing(time = t, w10 = [0.0, 0.0, 0.0, 20.0, 20.0, 20.0], wangle = zeros(nw))),
                        bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = 2.5e-4)), aeolian = Aeolian(), mode = :extended)
        st = CSHORE.initialize_state(cfg); loss = Float64[]; tw = Float64[]
        for it in 1:nw - 1; CSHORE.step_bc_window!(st, cfg, it); push!(loss, st.ae_loss_landward); push!(tw, st.twxsta); end
        @test tw[3] == 0.0 && tw[4] > 0.0
        @test loss[3] == 0.0
        @test loss[4] > 0.0
    end

    @testset "windless Aeolian over a refreezing multifraction bed = no Aeolian" begin
        x = collect(0.0:2.0:300.0)
        zp(xi) = xi <= 200 ? -5.0 + 5.0 * xi / 200 : xi <= 250 ? 0.04 * (xi - 200) : xi <= 262 ? 2.0 + 0.25 * (xi - 250) : 5.0
        nw = 10; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        mk(ae) = configure(initial = InitialConditions(x = x, z = zp.(x), dx = 2.0, hardbottom_z = -20.0, T_init = -1.0, T_lower = -1.0,
                                                       composition = BedComposition(grain_sizes = [1.5e-4, 3.0e-4, 6.0e-4],
                                                                                    fractions = [0.3, 0.4, 0.3])),
                           forcing = Forcing(time = t, hrms = [0.6, 0.6, 0.0, 0.6, 0.0, 0.6, 0.6, 0.0, 0.6, 0.0], tp = fill(7.0, nw),
                                             swl = [0.0, 0.1, 0.2, 0.3, 0.2, 0.1, 0.0, -0.1, 0.0, 0.2],
                                             wind = WindForcing(time = t, w10 = zeros(nw), wangle = zeros(nw)),
                                             thermal = ThermalForcing(time = t, T_air = [15, 15, 15, -20, -20, -20, 15, 15, 15, 15.0],
                                                                      T_water = fill(2.0, nw))),
                           bed = Bed(friction = 0.03, sediment = SedimentConfig(d50 = 3.0e-4)),
                           aeolian = ae ? Aeolian() : nothing, thermal = Thermal(moisture = 0.3),
                           numerics = Numerics(mass_budget_check = :error, thermal_nz = 40, thermal_dz = 0.02), mode = :extended)
        s1 = run_simulation!(mk(true)); s0 = run_simulation!(mk(false)); n = s1.jmax[1]
        @test s1.zb[1:n, 1] == s0.zb[1:n, 1]
        @test s1.bed_mass[1:n, :, :] == s0.bed_mass[1:n, :, :]
    end

    @testset "aeolian vegetation in the run state ($(kind))" for kind in (:density, :multispecies)
        x = collect(0.0:1.0:300.0)
        z = [xi <= 200 ? -5.0 + 5.0 * xi / 200 : xi <= 250 ? 0.04 * (xi - 200) : xi <= 262 ? 2.0 + 0.25 * (xi - 250) : 5.0 for xi in x]
        nw = 8; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
        w10 = [i <= 4 ? 15.0 : 0.0 for i in 1:nw]
        ρ0 = [zi >= 2.5 ? 0.6 : 0.0 for zi in z]
        cover = if kind === :density
            DensityVegetation(vegrho = copy(ρ0), alpha = 3.0, dynamics_enabled = true, tau_growth = 30 * 86400.0, k_burial = 5.0e3)
        else
            B = zeros(length(x), 1); for (i, zi) in enumerate(z); zi >= 2.5 && (B[i, 1] = 0.5); end
            MultiSpeciesVegetation(species = [species_dune_grass(k_burial = 5.0e3, tau_growth = 30 * 86400.0)],
                                   biomass = B, biomass_eq = copy(B), dynamics_enabled = true)
        end
        input0 = kind === :density ? copy(cover.vegrho) : copy(cover.biomass)
        cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true),
                        forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                          wind = WindForcing(time = t, w10 = w10, wangle = zeros(nw))),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4)),
                        aeolian = Aeolian(), vegetation = Vegetation(cover = cover), mode = :extended)
        vegnow(st) = kind === :density ? copy(st.ae_vegrho) : copy(st.ae_biomass[:, 1])
        st = CSHORE.initialize_state(cfg)
        for it in 1:4; CSHORE.step_bc_window!(st, cfg, it); end
        v4 = vegnow(st); jb = argmin(v4 .- (kind === :density ? ρ0 : input0[:, 1]))
        @test v4[jb] < (kind === :density ? ρ0[jb] : input0[jb, 1]) - 0.01
        for it in 5:nw - 1; CSHORE.step_bc_window!(st, cfg, it); end
        v7 = vegnow(st)
        @test v7[jb] >= v4[jb]
        @test (kind === :density ? cover.vegrho : cover.biomass) == input0
        z1 = run_simulation!(cfg).zb; z2 = run_simulation!(cfg).zb
        @test z1 == z2
    end

    @testset "empty vegrho_eq regrows toward the initial cover" begin
        x = collect(0.0:1.0:300.0)
        z = [xi <= 200 ? -5.0 + 5.0 * xi / 200 : xi <= 250 ? 0.04 * (xi - 200) : xi <= 262 ? 2.0 + 0.25 * (xi - 250) : 5.0 for xi in x]
        nw = 8; t = collect(0.0:3600.0:(nw - 1) * 3600.0); τ = 30 * 86400.0
        ρ0 = [zi >= 2.5 ? 0.6 : 0.0 for zi in z]
        cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true),
                        forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                          wind = WindForcing(time = t, w10 = [i <= 3 ? 15.0 : 0.0 for i in 1:nw], wangle = zeros(nw))),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4)), aeolian = Aeolian(),
                        vegetation = Vegetation(cover = DensityVegetation(vegrho = copy(ρ0), alpha = 3.0, dynamics_enabled = true,
                                                                          tau_growth = τ, k_burial = 5.0e3)), mode = :extended)
        st = CSHORE.initialize_state(cfg)
        for it in 1:3; CSHORE.step_bc_window!(st, cfg, it); end
        jb = argmin(st.ae_vegrho .- ρ0); ρ = st.ae_vegrho[jb]; ρ3 = ρ
        @test ρ < ρ0[jb] - 0.01
        for it in 4:nw - 1
            CSHORE.step_bc_window!(st, cfg, it)
            ρ += (ρ0[jb] - ρ) * 3600.0 / τ
        end
        @test st.ae_vegrho[jb] ≈ ρ rtol = 1e-12
        @test st.ae_vegrho[jb] > ρ3 + 1e-4
    end
end
finally
    CSHORE.DEFAULT_FACE_BAND[] = _band_was
end
