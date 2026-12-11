using Test, CSHORE

@testset "swash and transmission fluxes take each node's own surface share" begin
    x = collect(0.0:1.0:200.0); z = [-6.0 + 0.04xi for xi in x]
    t = collect(0.0:1800.0:7200.0); nt = length(t)
    cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.0, allow_unbounded = true,
                        composition = BedComposition(grain_sizes = [0.3e-3, 4.0e-3], fractions = [0.5, 0.5],
                                                     nlayers = 3, layer_thickness = 0.1)),
                    forcing = Forcing(time = t, hrms = fill(1.0, nt), tp = fill(8.0, nt), swl = fill(0.0, nt)),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3)),
                    numerics = Numerics(n_composition_smooth = 0), mode = :extended)
    st = CSHORE.initialize_state(cfg)
    CSHORE.step_bc_window!(st, cfg, 1)
    CSHORE._update_hp_from_hardbottom!(st, 1); CSHORE._column_sync_cover!(st, cfg, 1)
    CSHORE.active_layer_fractions!(st, cfg, 1)
    af0 = copy(st.active_frac)
    CSHORE.sedtra!(st, cfg, 1); qA = copy(st.q)
    jwd, jr, jdry = st.jwd, st.jr, st.jdry
    @test jwd < jr < jdry - 5
    sw = (jr + 1):(jdry - 1)
    @test all(abs(qA[j, 1]) > 0 for j in sw)

    st.active_frac .= af0
    for j in (jwd + 2):jdry; st.active_frac[j, :] .= [0.01, 0.99]; end
    CSHORE.sedtra!(st, cfg, 1); qB = copy(st.q)
    @test all(isapprox(qB[j, 1] / qA[j, 1], 0.01 / af0[j, 1]; rtol = 1e-9) for j in sw)
    @test all(isapprox(qB[j, 2] / qA[j, 2], 0.99 / af0[j, 2]; rtol = 1e-9) for j in sw)
    st.supply_factor_applied = true
    CSHORE.compute_timestep!(st, cfg, 1, st.time + 1800.0)
    q0 = st.exner_ws.q_face0
    @test all(abs(q0[f, 1]) <= 1.000001 * max(abs(st.q[f, 1]), abs(st.q[f + 1, 1])) for f in jwd:(jdry - 1))

    st.active_frac .= af0
    st.active_frac[jwd, :] .= [0.0, 1.0]
    CSHORE.sedtra!(st, cfg, 1); qC = copy(st.q)
    @test qC[jwd, 1] == 0.0
    @test all(isapprox(qC[j, 1], qA[j, 1]; rtol = 1e-9) for j in sw)

    R = CSHORE._rebuild
    u = read_infile(joinpath(@__DIR__, "data", "fortran_flags", "iwtran.infile"); strict = false, mode = :extended).user
    n = length(u.forcing.time)
    ct = CSHORE._construct(R(u; forcing = R(u.forcing; hrms = fill(0.4, n), swl = fill(1.15, n)),
                              initial = R(u.initial; composition = BedComposition(grain_sizes = [0.22e-3, 4.0e-3],
                                          fractions = [0.5, 0.5], nlayers = 3, layer_thickness = 0.1))))
    st = CSHORE.initialize_state(ct)
    for it in 1:3; CSHORE.step_bc_window!(st, ct, it); end
    CSHORE._update_hp_from_hardbottom!(st, 1); CSHORE._column_sync_cover!(st, ct, 1)
    CSHORE.active_layer_fractions!(st, ct, 1)
    af0 = copy(st.active_frac)
    CSHORE.sedtra!(st, ct, 1); qA = copy(st.q)
    jsl, jm = st.jsl, st.jmax[1]
    @test st.jdry == st.jsl1 && jsl < jm - 5 && all(abs(qA[j, 1]) > 0 for j in jsl:jm)
    st.active_frac .= af0
    for j in jsl:jm; st.active_frac[j, :] .= [0.01, 0.99]; end
    CSHORE.sedtra!(st, ct, 1); qB = copy(st.q)
    @test qB[jsl - 1, 1] == qA[jsl - 1, 1]
    @test all(isapprox(qB[j, 1] / qA[j, 1], 0.01 / af0[j, 1]; rtol = 1e-9) for j in jsl:jm)
    @test all(isapprox(qB[j, 2] / qA[j, 2], 0.99 / af0[j, 2]; rtol = 1e-9) for j in jsl:jm)
end

@testset "clay and dike erosion are booked in the mass budget" begin
    cfg = read_infile(joinpath(@__DIR__, "data", "fortran_flags", "clay.infile"); strict = false, mode = :extended)
    @test CSHORE.has_clay(cfg.user)
    st = CSHORE.initialize_state(cfg)
    for it in 1:(CSHORE.ntime(cfg.boundary) - 1)
        CSHORE.step_bc_window!(st, cfg, it)
        t = CSHORE.mass_budget_terms(st, cfg, 1)
        @test abs(t.residual) <= t.tol
    end
    jm = st.jmax[1]
    clay = sum(st.epclay[j, 1] * st.fclay[j, 1] * st.dxc[j] for j in 1:jm)
    @test clay > 0.1
    @test isapprox(st.sed_export_washload, clay; rtol = 1e-9)

    x = collect(0.0:1.0:60.0); z = -3.0 .+ 0.1 .* x; n = length(x); t = collect(0.0:1800.0:3600.0)
    dk = CSHORE.DikeErosionInput(gdinp = zeros(n, 1), grinp = fill(2.0e5, n, 1), grdinp = fill(2.0e5, n, 1))
    cd = configure(initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), dx_fine = 0.0),
                   forcing = Forcing(time = t, tp = fill(8.0, 3), hrms = fill(1.0, 3), swl = fill(1.0, 3)),
                   bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4)),
                   structures = Structures(dike = dk), mode = :extended)
    @test CSHORE.is_dike_mode(cd.user)
    sd = run_simulation!(cd; outdir = mktempdir())
    jm = sd.jmax[1]
    ed = sum(sd.edike[j, 1] * sd.dxc[j] for j in 1:jm)
    @test ed > 1e-4
    @test isapprox(sd.sed_export_washload, ed; rtol = 1e-9)
    @test abs(CSHORE.mass_budget_terms(sd, cd, 1).residual) <= 1e-12
end

@testset "a thawed thermal model leaves clay erosion unchanged" begin
    x = collect(0.0:1.0:60.0); z = [xi <= 20 ? -3.0 : xi <= 32 ? -3.0 + 4.0 * (xi - 20) / 12 : 1.0 for xi in x]
    np = length(x); nw = 9; t = collect(0.0:900.0:(nw - 1) * 900.0)
    run(th) = run_simulation!(configure(
        initial = InitialConditions(x = x, z = copy(z), dx = 1.0, hardbottom_z = z .- 0.05, T_init = 2.0, T_lower = 2.0),
        forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(4.0, nw), swl = fill(0.2, nw),
                          thermal = th ? ThermalForcing(time = t, T_air = fill(10.0, nw), T_water = fill(10.0, nw)) : nothing),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.2e-4),
                  clay = ClayInput(rcinp = fill(10.0, np, 1), fcinp = fill(0.3, np, 1))),
        thermal = th ? Thermal() : nothing, mode = :extended))
    a = run(false); b = run(true); n = a.jmax[1]
    @test maximum(a.epclay[1:n, 1]) > 0.1
    @test maximum(abs.(b.epclay[1:n, 1] .- a.epclay[1:n, 1])) < 1e-12
    @test maximum(abs.(b.zb[1:n, 1] .- a.zb[1:n, 1])) < 1e-12
    @test maximum(abs.(b.zb_hard[1:n, 1] .- a.zb_hard[1:n, 1])) < 1e-12
end

@testset "submerged ground thaws with the latent heat of its pore water" begin
    x = collect(0.0:1.0:40.0); z = [xi <= 20 ? -2.0 : -2.0 + 0.2 * (xi - 20) for xi in x]
    nt = 11; t = collect(0.0:86400.0:(nt - 1) * 86400.0)
    cfg = configure(
        initial = InitialConditions(x = x, z = z, dx = 1.0, T_init = -3.0, T_lower = -3.0,
                                    composition = BedComposition(porosity = 0.3)),
        forcing = Forcing(time = t, hrms = fill(0.2, nt), tp = fill(5.0, nt), swl = zeros(nt),
                          thermal = ThermalForcing(time = t, T_air = fill(-20.0, nt), T_water = fill(4.0, nt))),
        bed = Bed(friction = 0.015), thermal = Thermal(moisture = 0.1),
        numerics = Numerics(thermal_nz = 40, thermal_dz = 0.05), mode = :extended)
    st = run_simulation!(cfg)
    th = CSHORE.thermal_config(cfg.user)
    alt(m) = (T = fill(-3.0, 40); ice = fill(1.0, 40);
              for _ in 1:nt - 1; CSHORE._step_heat_column!(T, ice, 4.0, th, 86400.0, m, 0.0, 0.0, 40); end;
              CSHORE._column_alt(T, ice, th, 40))
    @test alt(0.3) > alt(1.0) + 0.05
    @test st.thermal.ALT[5] ≈ alt(0.3) rtol = 1e-12
    @test st.thermal.ALT[1] ≈ alt(0.3) rtol = 1e-12
end

@testset "a prescribed snow depth is used as given" begin
    x = collect(0.0:2.0:300.0); z = [xi <= 200 ? -5.0 + 5.0 * xi / 200 : 0.05 * (xi - 200) for xi in x]
    nw = 3; t = collect(0.0:6 * 3600.0:(nw - 1) * 6 * 3600.0)
    mk(sd, sc) = configure(initial = InitialConditions(x = x, z = copy(z), dx = 2.0, dx_fine = 0.0, hardbottom_z = -20.0,
                                                       T_init = -5.0, T_lower = -5.0),
                           forcing = Forcing(time = t, hrms = fill(0.5, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                             thermal = ThermalForcing(time = t, T_air = fill(-20.0, nw), T_water = fill(-1.0, nw),
                                                                      snow_depth = sd)),
                           bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)), thermal = Thermal(snow = sc),
                           numerics = Numerics(thermal_nz = 40, thermal_dz = 0.05), mode = :extended)
    j = 140
    for sc in (nothing, SnowConfig(max_depth = 0.3))
        st = run_simulation!(mk(fill(0.5, nw), sc))
        @test st.zb[j, 1] > 2.0
        @test st.thermal.snow_depth[j] == 0.5
        @test st.thermal.R_insulation[j] ≈ 0.5 / something(sc, SnowConfig()).k_snow
    end
    @test run_simulation!(mk(nothing, nothing)).thermal.snow_depth[j] == 0.0
    @test_throws ArgumentError mk(fill(-0.1, nw), nothing)
end

@testset "a phase change that overshoots in one thermal sub-step keeps its heat" begin
    H(T, ice, th, m) = T < 0 ? th.C_frozen * T + th.L * m * (1 - ice) : th.L * m * (1 - ice) + (ice == 0 ? th.C_thawed * T : 0.0)
    for (m, Ts, T0) in ((0.05, 30.0, -1.0), (0.05, 20.0, -5.0), (0.02, 15.0, -2.0), (0.05, -30.0, 1.0), (0.35, 30.0, -1.0))
        th = CSHORE.ThermalConfig(nz = 1, dz = 0.1, moisture = m, T_lower = T0)
        dt = th.cfl_safety * th.dz^2 / max(th.k_frozen / th.C_frozen, th.k_thawed / th.C_thawed)
        dQ = (Ts - T0) / (0.5 * th.dz / (T0 < 0 ? th.k_frozen : th.k_thawed)) * dt / th.dz
        T = [T0]; ice = [T0 < 0 ? 1.0 : 0.0]
        CSHORE._step_heat_column!(T, ice, Ts, th, dt, m, 0.0, 0.0, 1)
        @test H(T[1], ice[1], th, m) - H(T0, T0 < 0 ? 1.0 : 0.0, th, m) ≈ dQ rtol = 1e-12
    end
end

@testset "new thermal cells take an ice state consistent with their temperature" begin
    th = CSHORE.ThermalConfig(nz = 30, dz = 0.1, T_init = -5.0, T_lower = -5.0)
    nz = th.nz
    T = fill(-5.0, nz); ice = fill(1.0, nz); T[1] = -3.0
    CSHORE._shift_column_down!(T, ice, 1, th, nz, T[1])
    @test T[1] == 0.0 && ice[1] == 0.0 && T[2] == -3.0 && ice[2] == 1.0
    for _ in 1:30
        CSHORE._step_heat_column!(T, ice, -15.0, th, 86400.0, th.moisture, 0.0, 0.0, nz)
    end
    @test ice[1] == 1.0 && T[1] < -10.0
    @test CSHORE._column_alt(T, ice, th, nz) == 0.0

    tw = CSHORE.ThermalConfig(nz = 30, dz = 0.1, T_init = 1.0, T_lower = 1.0)
    T = fill(1.0, nz); ice = fill(0.0, nz)
    CSHORE._shift_column_up!(T, ice, 3, tw, nz)
    @test all(T[(nz - 2):nz] .== 1.0) && all(ice[(nz - 2):nz] .== 0.0)
    CSHORE._step_heat_column!(T, ice, 1.0, tw, 86400.0, tw.moisture, 0.0, 0.0, nz)
    @test isapprox(CSHORE._column_alt(T, ice, tw, nz), nz * tw.dz; atol = 1e-12)
    T = fill(-1.0, nz); ice = fill(1.0, nz)
    CSHORE._shift_column_up!(T, ice, 3, th, nz)
    @test all(T[(nz - 2):nz] .== -5.0) && all(ice[(nz - 2):nz] .== 1.0)
end

@testset "zero moisture (no latent heat) keeps the thermal column finite" begin
    th = CSHORE.ThermalConfig(nz = 30, dz = 0.1, T_init = -5.0, T_lower = -5.0)
    nz = th.nz
    T = fill(-5.0, nz); ice = fill(1.0, nz); T[1] = 0.0; ice[1] = 0.5
    CSHORE._step_heat_column!(T, ice, 5.0, th, 3600.0, 0.0, 0.0, 0.0, nz)
    @test all(isfinite, T) && T[1] > 0.0 && ice[1] == 0.0
    T = fill(-1.0, nz); ice = fill(1.0, nz)
    CSHORE._step_heat_column!(T, ice, 8.0, th, 86400.0, 0.0, 0.0, 0.0, nz)
    @test all(isfinite, T) && T[1] > 0.0 && ice[1] == 0.0
    T = fill(1.0, nz); ice = fill(0.0, nz)
    CSHORE._step_heat_column!(T, ice, -8.0, th, 86400.0, 0.0, 0.0, 0.0, nz)
    @test all(isfinite, T) && T[1] < 0.0 && ice[1] == 1.0

    x = collect(0.0:1.0:200.0)
    z = [xi < 150 ? -6.0 + 6.0 * (xi / 150) : xi < 160 ? (xi - 150) * 0.3 : 3.0 for xi in x]
    nt = 6; t = collect(0.0:1800.0:(nt - 1) * 1800.0)
    cfg = configure(
        initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = z, T_init = -1.0, T_lower = -2.0),
        forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(0.6, nt), swl = [0.0, 0.5, 1.0, 0.5, 0.0, -0.3],
                          thermal = ThermalForcing(time = t, T_air = fill(-3.0, nt), T_water = fill(3.0, nt))),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4)),
        thermal = Thermal(moisture = 0.0),
        numerics = Numerics(thermal_nz = 40, thermal_dz = 0.05), mode = :extended)
    st = CSHORE.initialize_state(cfg)
    for it in 1:(nt - 1); CSHORE.step_bc_window!(st, cfg, it); end
    @test all(isfinite, st.thermal.T) && all(isfinite, st.zb_hard[1:st.jmax[1], 1])
end

@testset "initial temperature profile starts at the initial still-water level" begin
    x = collect(0.0:1.0:100.0); z = collect(range(-3.0, 3.0; length = length(x)))
    nt = 2; t = [0.0, 3600.0]
    cfg = configure(
        initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), T_init = -1.5, T_lower = -5.0,
                                    T_init_profile = [(0.0, 4.0), (1.0, -3.0), (3.0, -5.0)]),
        forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(0.5, nt), swl = fill(1.0, nt),
                          thermal = ThermalForcing(time = t, T_air = fill(5.0, nt), T_water = fill(2.0, nt))),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4)),
        thermal = Thermal(moisture = 0.5), mode = :extended)
    st = CSHORE.initialize_state(cfg)
    swl = cfg.boundary.swlbc[1]
    th = CSHORE.initialize_thermal_state(CSHORE.thermal_config(cfg.user), st; swl_init = swl)
    jm = st.jmax[1]
    wet = [j for j in 1:jm if 0.0 < st.zb[j, 1] <= swl]
    dry = [j for j in 1:jm if st.zb[j, 1] > swl]
    @test !isempty(wet) && !isempty(dry)
    @test all(th.T[1, j] == -1.5 && th.ice_frac[1, j] == 1.0 for j in wet)
    @test all(th.T[1, j] > 0.0 && th.ice_frac[1, j] == 0.0 for j in dry)
    @test st.thermal.T[1, 1:jm] == th.T[1, 1:jm]
end

@testset "run-up statistics use the SWL of the hydrodynamics (window_mean)" begin
    x = collect(0.0:1.0:300.0); z = @. -5.0 + 8.0 * x / 300
    mk(wm) = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, hardbottom_z = -10.0),
        forcing = Forcing(time = [0.0, 3600.0, 7200.0], hrms = fill(0.5, 3), tp = fill(8.0, 3), swl = [0.0, 1.0, 1.0],
                          window_mean = wm),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(wf = 0.026)), mode = :extended)
    cfg = mk(true); st = CSHORE.initialize_state(cfg); CSHORE.step_bc_window!(st, cfg, 1)
    s = cfg.boundary.swlbc[1]
    @test s == 0.5 && st.runup_swl == s
    r = CSHORE._runup_stats(st, cfg, 1, 1)
    @test r.swl == s
    @test isapprox(r.r13, (r.ermean - s + 2r.sigrun) * (1 + min(4r.slprun, 1.0)) + s; rtol = 1e-12)
    c0 = mk(false); s0 = CSHORE.initialize_state(c0); CSHORE.step_bc_window!(s0, c0, 1)
    @test s0.runup_swl == 0.0
end

@testset "creep passes through-flow on before the donor gives it (thin cover)" begin
    x = collect(0.0:1.0:40.0); z = 0.2 .* x .+ 1.0
    hb = z .- 5.0; band = 15 .<= x .<= 25; hb[band] .= z[band] .- 0.01
    cfg = configure(initial = InitialConditions(dx = 1.0, dx_fine = 0.0, x = x, z = copy(z), hardbottom_z = hb,
                        composition = BedComposition(grain_sizes = [3e-4, 3e-5], fractions = [1.0, 0.0], nlayers = 3,
                                                     layer_thickness = 0.05)),
                    forcing = Forcing(time = [0.0, 3600.0], tp = fill(8.0, 2), hrms = fill(0.1, 2), swl = fill(-5.0, 2)),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4),
                              slopes = SlopeRelaxationConfig(tanphi_dry = 0.0, underwater = false,
                                        creep = CSHORE.DiffusionConfig(D_base = 20.0, critical_factor = 0.0))),
                    mode = :extended)
    st = CSHORE.initialize_state(cfg); jm = st.jmax[1]; nl = size(st.bed_mass, 2)
    st.cur_line = 1
    CSHORE._update_hp_from_hardbottom!(st, 1)
    for j in 1:jm; st.reservoir_frac[j, :] .= band[j] ? [0.0, 1.0] : [1.0, 0.0]; end
    CSHORE._column_sync_cover!(st, cfg, 1)
    ρ = CSHORE.sediment(cfg.user).sg * 1000.0 * (1 - cfg.user.initial.composition.porosity)
    function inventory(st)
        M = zeros(2)
        for j in 1:jm
            col = [sum(max(st.bed_mass[j, il, k], 0.0) for il in 1:nl) + max(st.buried_mass[j, k], 0.0) for k in 1:2]
            below = max(CSHORE._sed_cover(st, j, 1) * ρ - sum(col), 0.0)
            M .+= (col .+ below .* st.reservoir_frac[j, :]) .* st.dxc[j]
        end
        return M ./ ρ
    end
    M0 = inventory(st)
    CSHORE.apply_hillslope_diffusion!(st, cfg, 1, 86400.0)
    CSHORE._update_hp_from_hardbottom!(st, 1)
    @test maximum(abs.(st.zb[1:jm, 1] .- z)) > 0.1
    @test inventory(st)[2] < 1e-9
    CSHORE._column_sync_cover!(st, cfg, 1)
    M1 = inventory(st)
    @test isapprox(M1[1], M0[1]; rtol = 1e-9) && M1[2] < 1e-9
    @test sum(st.bed_mass[j, il, 2] for j in 1:jm, il in 1:nl if !band[j]) < 1e-9
end
