@testset "Telescoping grid" begin
    @testset "generate_grid_nodes" begin
        gu = GridConfig(dx=5.0)
        xu = CSHORE.generate_grid_nodes(gu, 0.0, 303.0)
        @test length(xu) == 61
        @test xu == Float64[0.0 + (j - 1) * 5.0 for j in 1:61]
        @test !CSHORE.is_telescoping(gu)

        gt = GridConfig(dx=5.0, dx_fine=1.0, refine_x0=100.0, refine_x1=150.0,
                        transition_length=20.0)
        @test CSHORE.is_telescoping(gt)
        xt = CSHORE.generate_grid_nodes(gt, 0.0, 300.0)
        d = diff(xt)
        @test issorted(xt)
        @test minimum(d) ≥ 1.0 - 1e-12
        @test maximum(d) ≤ 5.0 + 1e-12
        infine = [d[j] for j in 1:length(d) if xt[j] ≥ 100.0 && xt[j+1] ≤ 150.0]
        @test all(isapprox.(infine, 1.0; atol=1e-9))
        incoarse = [d[j] for j in 1:length(d) if xt[j+1] ≤ 70.0 || xt[j] ≥ 180.0]
        @test all(isapprox.(incoarse, 5.0; atol=1e-9))
        @test xt[end] ≤ 300.0
    end

    @testset "state dxf/dxc fill" begin
        x = collect(0.0:10.0:400.0)
        z = @. -6.0 + 0.02 * x
        cfg_u = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, x = x, z = z),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        st_u = initialize_state(cfg_u)
        @test all(st_u.dxf .== 5.0)
        @test all(st_u.dxc .== 5.0)

        cfg_t = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, refine_x0 = 150.0, refine_x1 = 250.0, transition_length = 25.0, x = x, z = z, refine = :manual),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        st_t = initialize_state(cfg_t)
        jm = st_t.jmax[1]
        @test jm > length(CSHORE.generate_grid_nodes(GridConfig(dx=5.0), 0.0, 400.0))
        for j in 1:(jm - 1)
            @test st_t.dxf[j] ≈ st_t.xb[j + 1] - st_t.xb[j]
        end
        @test st_t.dxc[1] == st_t.dxf[1]
        for j in 2:(jm - 1)
            @test st_t.dxc[j] ≈ 0.5 * (st_t.dxf[j - 1] + st_t.dxf[j])
        end
        @test st_t.dxc[jm] == st_t.dxf[jm - 1]
        for j in 1:jm
            @test st_t.zb[j, 1] ≈ -6.0 + 0.02 * st_t.xb[j] atol=1e-9
        end
    end

    @testset "validation guards" begin
        x = collect(0.0:10.0:400.0)
        z = @. -6.0 + 0.02 * x
        common = (bathymetry_x=x, bathymetry_z=z,
                  timebc=[0.0, 3600.0], hrmsbc=[0.5, 0.5],
                  tpbc=[6.0, 6.0], swlbc=[0.0, 0.0])
        @test_throws ArgumentError configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 6.0, refine_x0 = 100.0, refine_x1 = 200.0, x = x, z = z, refine = :manual),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        ) |> CSHORE.validate
        cauto = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, x = x, z = z),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        @test isfinite(cauto.grid.refine_x0) && cauto.grid.refine_x0 < cauto.grid.refine_x1
        cmarg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, refine_margin_landward = -50.0, x = x, z = z),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        @test cmarg.grid.refine_x1 ≈ cauto.grid.refine_x1 - 50.0
        i0 = findfirst(>=(-2.0), z); i1 = findfirst(>=(1.0), z)
        celev = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, refine_z0 = -2.0, refine_z1 = 1.0, refine_margin_landward = 10.0, x = x, z = z, refine = :elevation),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        @test celev.grid.refine_x0 == x[i0]
        @test celev.grid.refine_x1 == x[i1] + 10.0
        ctop = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, refine_z0 = -2.0, refine_z1 = 1e3, x = x, z = z, refine = :elevation),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        @test ctop.grid.refine_x1 == x[argmax(z)]
        cnoz1 = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, refine_z0 = -2.0, x = x, z = z, refine = :elevation),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        @test cnoz1.grid.refine_x1 == x[argmax(z)]
        @test_throws ArgumentError configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, refine_z0 = 1e3, refine_z1 = 2e3, x = x, z = z, refine = :elevation),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        zbar = copy(z); zbar[11:13] .= -1.0
        cbar = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, refine_z0 = -2.0, x = x, z = zbar, refine = :elevation),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        @test cbar.grid.refine_x0 == x[i0]
        @test_throws ArgumentError configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, refine_x0 = 200.0, refine_x1 = 100.0, x = x, z = z, refine = :manual),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        ) |> CSHORE.validate
        @test_throws ArgumentError configure(initial = InitialConditions(x = x, z = z, dx = 5.0, dx_fine = 1.0, refine = :manual,
                refine_x0 = 100.0, refine_x1 = 200.0, allow_unbounded = true),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)),
            aeolian = Aeolian(kernel = AeolianConfig(vegetation = ContourVegetation())), mode = :extended)
        @test_throws ArgumentError configure(initial = InitialConditions(x = x, z = z, dx = 5.0, dx_fine = 1.0,
            refine = :manual, refine_x0 = 100.0, refine_x1 = 200.0, smooth_bottom = true, allow_unbounded = true),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended) |> CSHORE.validate
    end

    @testset "telescoped run vs uniform-fine run (fixed bed)" begin
        x = collect(0.0:10.0:500.0)
        z = @. -8.0 + 0.016 * x
        bc = (timebc=[0.0, 3600.0], hrmsbc=[1.0, 1.0], tpbc=[8.0, 8.0],
              swlbc=[0.0, 0.0])
        cfg_f = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = z),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026), morphodynamic = false), mode = :extended
        )
        st_f = run_simulation!(cfg_f)
        cfg_t = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, dx_fine = 1.0, refine_x0 = 300.0, refine_x1 = 450.0, transition_length = 30.0, x = x, z = z, refine = :manual),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026), morphodynamic = false), mode = :extended
        )
        st_t = run_simulation!(cfg_t)
        jm_f = st_f.jmax[1]; jm_t = st_t.jmax[1]
        for xq in 310.0:10.0:420.0
            h_f = CSHORE.interp1(st_f.xb[1:jm_f], st_f.hrms[1:jm_f], xq)
            h_t = CSHORE.interp1(st_t.xb[1:jm_t], st_t.hrms[1:jm_t], xq)
            @test isapprox(h_t, h_f; atol=0.08)
        end
    end
end

@testset "telescoping: aeolian + wind shear" begin
    x = collect(0.0:0.5:200.0)
    z = [xi < 120 ? -4.0 + 4.5 * xi / 120 : (xi < 160 ? 0.5 + 0.02 * (xi - 120) :
         (xi < 175 ? 1.3 + 0.18 * (xi - 160) : 4.0 - 0.05 * (xi - 175))) for xi in x]
    nw = 6; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
    f = Forcing(time = t, hrms = fill(0.2, nw), tp = fill(6.0, nw), swl = zeros(nw),
                wind = WindForcing(time = t, w10 = fill(14.0, nw), wangle = fill(10.0, nw)))
    sed = SedimentConfig(d50 = 2.5e-4, wf = 0.03)
    U = InitialConditions(x = x, z = z, dx = 0.5, allow_unbounded = true)
    T = InitialConditions(x = x, z = z, dx = 2.0, dx_fine = 0.5, refine = :manual, refine_x0 = 110.0,
                          refine_x1 = 200.0, transition_length = 4.0, allow_unbounded = true)
    mk(ic; ae = true, ws = false) = configure(initial = ic, forcing = f,
        aeolian = ae ? Aeolian(kernel = AeolianConfig(vegetation = DensityVegetation(vegrho = [xi > 165 ? 0.5 : 0.0 for xi in x]),
                                                     deposition_shape = :triangular),
                               windshear = ws ? WindShearConfig() : nothing) : nothing,
        bed = Bed(friction = 0.015, sediment = sed, morphodynamic = true),
        numerics = Numerics(max_substep_s = 31.25), mode = :extended)

    @testset "builds, and the cover is mapped onto the nodes" begin
        cfg = mk(T)
        @test CSHORE.is_telescoping(cfg.grid)
        st = initialize_state(cfg)
        @test length(cfg.user.aeolian.kernel.vegetation.vegrho) == st.jmax[1]
        @test cfg.user.vegetation === nothing || cfg.user.vegetation.cover === cfg.user.aeolian.kernel.vegetation
    end

    @testset "exact volume closure and grid agreement (windshear = $ws)" for ws in (false, true)
        out = Dict{Symbol,Any}()
        for (lab, ic) in ((:U, U), (:T, T))
            r = Dict{Bool,Any}()
            for ae in (true, false)
                cfg = mk(ic; ae, ws = ws && ae)
                st = run_simulation!(cfg; outdir = mktempdir())
                j = st.jmax[1]
                b = CSHORE.mass_budget_terms(st, cfg, 1)
                r[ae] = (xs = st.xb[1:j], zb = st.zb[1:j, 1], dxc = st.dxc[1:j], res = b.residual,
                         loss = (st.ae_loss_landward + st.ae_loss_seaward) / sed.sporo1)
            end
            dz_ae = r[true].zb .- r[false].zb
            @test abs(r[true].res) < 1e-9
            @test abs(sum(dz_ae .* r[true].dxc) + r[true].loss) < 1e-9
            out[lab] = (xs = r[true].xs, dep = sum(max.(dz_ae, 0.0) .* r[true].dxc), maxdz = maximum(abs.(dz_ae)))
        end
        @test out[:U].maxdz > 0.04
        @test isapprox(out[:T].dep, out[:U].dep; rtol = 0.05)
    end

    @testset "shear solver: telescoping ≈ uniform on the same bed" begin
        τ = Dict{Symbol,Any}()
        for (lab, ic) in ((:U, U), (:T, T))
            cfg = mk(ic; ws = true); st = initialize_state(cfg)
            CSHORE.compute_wind_shear!(st, cfg, 1, 0.0)
            j = st.jmax[1]
            τ[lab] = (x = st.xb[1:j], t = st.tau_perturbation[1:j], lee = st.lee_zone[1:j])
        end
        band = findall(xi -> 125 <= xi <= 195, τ[:T].x)
        d = [τ[:T].t[i] - CSHORE.interp1(τ[:U].x, τ[:U].t, τ[:T].x[i]) for i in band]
        @test maximum(abs.(d)) < 0.05
        @test any(τ[:T].lee) == any(τ[:U].lee)
    end
end

@testset "default face band (dx_fine unset)" begin
    band0 = CSHORE.DEFAULT_FACE_BAND[]
    CSHORE.DEFAULT_FACE_BAND[] = true
    try
        x = collect(0.0:1.0:200.0); z = @. -4.0 + 0.03 * x
        mk(; kw...) = configure(initial = InitialConditions(; x = x, z = copy(z), dx = 1.0, allow_unbounded = true, kw...),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3)), mode = :extended)
        c = mk()
        @test c.grid.dx_fine == 0.1 && isfinite(c.grid.refine_x0) && c.grid.refine_x0 < c.grid.refine_x1
        @test isnan(c.user.initial.dx_fine)
        @test CSHORE._construct(c.user).grid.dx_fine == 0.1
        @test mk(dx_fine = 0.0).grid.dx_fine == 0.0
        @test mk(dx_fine = 0.25).grid.dx_fine == 0.25
        fixed = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.015, morphodynamic = false), mode = :extended)
        @test fixed.grid.dx_fine == 0.0
        @test CSHORE.fortran_equivalent(c).grid.dx_fine == 0.0
        fine = configure(initial = InitialConditions(x = x, z = copy(z), dx = 0.1, allow_unbounded = true),
            forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3)), mode = :extended)
        @test fine.grid.dx_fine == 0.0
    finally
        CSHORE.DEFAULT_FACE_BAND[] = band0
    end
end


@testset "warning when the face leaves the fine band" begin
    x = collect(0.0:1.0:120.0); z = [xi < 80 ? -3.0 + 0.04 * xi : (xi < 90 ? 0.2 + 0.8 * (xi - 80) : 8.2) for xi in x]
    mk(x1) = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.2, refine = :manual,
                                                   refine_x0 = 40.0, refine_x1 = x1, transition_length = 5.0,
                                                   allow_unbounded = true),
        forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3)), mode = :extended)
    @test_logs (:warn, r"landward edge of the fine band") match_mode = :any run_simulation!(mk(82.0); outdir = mktempdir())
    @test_logs min_level = Base.CoreLogging.Warn run_simulation!(mk(110.0); outdir = mktempdir())
end

@testset "seaward decay padding and the implicit slope term" begin
    zf(x) = x < 250 ? -6.0 + x / 50 * 1.2 : min((x - 250) / 8, 3.0)
    x = collect(0.0:1.0:400.0); t = collect(0.0:1800.0:12 * 3600.0); n = length(t)
    mk(; kw...) = configure(initial = InitialConditions(x = x, z = zf.(x), dx = 1.0, dx_fine = 0.1, refine = :auto,
                                transition_length = 5.0, refine_margin_landward = 5.0, hardbottom_z = -9.0,
                                composition = BedComposition(grain_sizes = [2e-4], fractions = [1.0])),
                            forcing = Forcing(time = t, hrms = fill(1.2, n), tp = fill(10.0, n),
                                              swl = sin.(2π .* t ./ (12.42 * 3600))),
                            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4)),
                            solver = Solver(; kw...), mode = :extended)
    rough(st, lo, hi) = (j = findall(xx -> lo <= xx <= hi, st.xb[1:st.jmax[1]]); dz = st.zb[j, 1] .- st.zb0[j, 1];
                         maximum(abs, [dz[i] - (dz[i-1] + 2dz[i] + dz[i+1]) / 4 for i in 2:length(dz)-1]))
    a = run_simulation!(mk(implicit_slope = false))
    d = run_simulation!(mk())
    @test rough(a, 105, 130) > 3e-3
    @test rough(d, 105, 130) < 0.3 * rough(a, 105, 130)
    jm = d.jmax[1]
    resid = sum((d.zb[j, 1] - d.zb0[j, 1]) * d.dxc[j] for j in 1:jm) + sum(d.dzb_debt[j, 1] * d.dxc[j] for j in 1:jm) + d.sed_export_seaward
    @test abs(resid) < 1e-9
    uniform(u) = CSHORE._rebuild(u; initial = CSHORE._rebuild(u.initial; dx_fine = 0.0))
    @test !fortran_equivalent(uniform(mk().user)).solver.implicit_slope
    c = run_simulation!(mk(seaward_decay_padding = false))
    off = findall(<(40.0), a.xb[1:a.jmax[1]])
    @test all(a.zb[off, 1] .== a.zb0[off, 1])
    @test maximum(abs, c.zb[off, 1] .- c.zb0[off, 1]) > 1e-4
    @test fortran_equivalent(uniform(mk().user)).solver.seaward_decay_padding
end

@testset "default band clears the end of the seaward decay padding" begin
    dean(x) = x < 300 ? -0.1 * (300 - x)^(2 / 3) : min((x - 300) / 15, 2.0)
    zf(x) = dean(x) + 0.6 * exp(-((x - 220) / 15)^2) + 3.0 * exp(-((x - 350) / 12)^2)
    x = collect(0.0:3.0:400.0); t = collect(0.0:1800.0:24 * 3600.0); n = length(t)
    f = Forcing(time = t, hrms = fill(2.5, n), tp = fill(12.0, n), swl = fill(1.0, n))
    ic = InitialConditions(x = x, z = zf.(x), dx = 3.0, dx_fine = 0.1, refine = :auto, transition_length = 15.0,
                           refine_margin_landward = 5.0, hardbottom_z = -10.0,
                           composition = BedComposition(grain_sizes = [5e-4], fractions = [1.0]))
    x0_raw, _ = auto_refine_band(ic, f)
    x0, _ = auto_refine_band(ic, f; clear_decay = true)
    @test x0_raw - 15.0 < 75.0 + 6.0
    @test x0 - 15.0 >= 75.0 + 6.0 - 1e-9
    st = run_simulation!(configure(initial = ic, forcing = f,
                                   bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 5e-4)), mode = :extended))
    off = findall(xx -> xx < 150, st.xb[1:st.jmax[1]])
    @test maximum(abs, st.zb[off, 1] .- st.zb0[off, 1]) < 0.05
end
