using Test, CSHORE

@testset "floor through-flow" begin
    x = collect(0.0:1.0:260.0)
    zf = [xi <= 210 ? -5.0 + 7.0 * xi / 210 : 2.0 for xi in x]
    zp = [zi + (115 <= xi <= 140 ? 0.3 * sin(pi * (xi - 115) / 25)^2 : 0.0) for (xi, zi) in zip(x, zf)]
    function pulse_cfg(; max_substep = Inf, hours = 3, comp = BedComposition())
        t = collect(0.0:3600.0:hours * 3600.0); n = length(t)
        configure(initial = InitialConditions(x = x, z = copy(zp), dx = 1.0, dx_fine = 0.0, hardbottom_z = copy(zf),
                                              composition = comp),
                  forcing = Forcing(time = t, hrms = fill(1.6, n), tp = fill(10.0, n), swl = fill(0.8, n)),
                  bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)),
                  numerics = Numerics(max_substep_s = max_substep), mode = :extended)
    end
    LAND = Dict{Float64,Float64}()
    cover(st; sel = j -> true) = sum(CSHORE._sed_cover(st, j, 1) * st.dxc[j] for j in 1:st.jmax[1] if sel(j))

    @testset "capacity over a floor is the alluvial capacity (BRF = 1); FORTRAN mode keeps cshore.f's BRF" begin
        cfg = pulse_cfg()
        st = CSHORE.initialize_state(cfg)
        j = findfirst(>=(170.0), st.xb)
        @test CSHORE._sed_cover(st, j, 1) == 0.0
        @test CSHORE._supply_brf(st, cfg, j, 1, 3e-4, 1.0) == 1.0
        cff = fortran_equivalent(cfg)
        stf = CSHORE.initialize_state(cff)
        @test CSHORE._supply_brf(stf, cff, j, 1, 3e-4, 1.0) == 0.0
    end

    @testset "a sand pulse crosses 20 m of bare floor; throughput does not follow the sub-step" begin
        delivered = Dict{Float64,Float64}()
        for ms in (Inf, 2.0)
            cfg = pulse_cfg(; max_substep = ms, hours = 6)
            C0 = cover(CSHORE.initialize_state(cfg))
            st = run_simulation!(cfg)
            jm = st.jmax[1]
            mb = CSHORE.mass_budget_terms(st, cfg, 1)
            @test abs(mb.residual) <= 1e-10
            @test minimum(st.zb[j, 1] - st.zb_hard[j, 1] for j in 1:jm) >= -1e-12
            @test st.hardbottom_injected == 0.0
            @test abs(mb.debt) < 1e-9
            @test isapprox(cover(st) + mb.export_seaward + mb.export_landward, C0; atol = 1e-8)
            delivered[ms] = cover(st; sel = j -> st.xb[j] > 160.0)
        end
        @test delivered[2.0] > 0.25
        @test abs(delivered[Inf] / delivered[2.0] - 1) < 0.15
    end

    @testset "two fractions cross a hard edge: none is minted (free step $(ms) s)" for ms in (Inf, 2.0)
        gs = [2.0e-4, 5.0e-4]
        cfg = pulse_cfg(; max_substep = ms, comp = BedComposition(grain_sizes = gs, fractions = [0.5, 0.5]))
        st = CSHORE.initialize_state(cfg); jm = st.jmax[1]
        pc = CSHORE.ProvenanceConfig(["all"], ones(Int, cfg.grid.nn)); prov = CSHORE.init_provenance(pc, st, cfg)
        ρ = CSHORE.sediment(cfg.user).sg * 1000.0 * (1 - cfg.user.initial.composition.porosity)
        nf = 2; nl = size(st.bed_mass, 2)
        function inventory(st; sel = j -> true)
            M = zeros(nf)
            for j in 1:jm
                sel(j) || continue
                cm = CSHORE._sed_cover(st, j, 1) * ρ
                col = [CSHORE._column_stock_above(st.bed_mass, j, k, cm, nl, nf) for k in 1:nf]
                left = cm - sum(col)
                bur = [max(st.buried_mass[j, k], 0.0) for k in 1:nf]
                fb = sum(bur) > 0 ? min(1.0, max(left, 0.0) / sum(bur)) : 0.0
                left -= fb * sum(bur)
                for k in 1:nf
                    M[k] += (col[k] + fb * bur[k] + max(left, 0.0) * st.reservoir_frac[j, k]) * st.dxc[j]
                end
            end
            return M ./ ρ
        end
        M0 = inventory(st)
        for it in 1:3
            CSHORE.step_bc_window!(st, cfg, it; prov_state = prov, prov_cfg = pc)
        end
        M1 = inventory(st); E = vec(prov.exported_src) ./ ρ
        @test abs(CSHORE.mass_budget_terms(st, cfg, 1).residual) <= 1e-10
        for k in 1:nf
            @test isapprox(M1[k] + E[k], M0[k]; rtol = 1e-9)
        end
        LAND[ms] = inventory(st; sel = j -> st.xb[j] > 160.0)[2]
        @test LAND[ms] > 0.25
    end
    @test abs(LAND[Inf] / LAND[2.0] - 1) < 0.15

    @testset "toe of a bare core face: sand-side slope, a dip that vanishes with dx, no CFL from the face" begin
        function core_run(dx)
            x = collect(0.0:dx:650.0)
            zf(xi) = xi < 200 ? -8.0 + 3.0 * xi / 200 : xi < 410 ? -5.0 + (xi - 200) / 30 : xi < 440 ? 2.0 :
                     xi < 450.5 ? 2.0 + (xi - 440) / 3 : xi < 465 ? 5.5 : xi < 479 ? 5.5 - (xi - 465) / 4 :
                     2.0 - 0.8 * (xi - 479) / (650 - 479)
            z = zf.(x); zh = [445.0 <= xi <= 470.0 ? zi : -100.0 for (xi, zi) in zip(x, z)]
            t = collect(0.0:3600.0:48 * 3600.0); th = t ./ 3600
            env = @. sin(pi * th / 48)^2
            swl = @. 3.0 * env + 0.6 * cos(2pi * (th - 24) / 12.42)
            cfg = configure(initial = InitialConditions(x = x, z = z, dx = dx, dx_fine = 0.0, hardbottom_z = zh),
                            forcing = Forcing(time = t, hrms = @.((1.0 + 4.0 * env) / sqrt(2)), tp = @.(8.0 + 6.0 * env), swl = swl),
                            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3)), mode = :extended)
            st = run_simulation!(cfg)
            jm = st.jmax[1]
            @test abs(CSHORE.mass_budget_terms(st, cfg, 1).residual) <= 1e-10
            @test minimum(st.zb[j, 1] - st.zb_hard[j, 1] for j in 1:jm) >= -1e-12
            xs = st.xb[1:jm]; zb = st.zb[1:jm, 1]
            jt = findlast(<(445.0), xs)
            trough = min(zb[jt - 1], zb[jt + 1]) - zb[jt]
            return (; ztoe = zb[jt], trough, nsub = st.nsub, ncb = st.nsub_by[1])
        end
        r1 = core_run(1.0); r05 = core_run(0.5)
        @test r1.ztoe > 2.75 && r05.ztoe > 2.95
        @test r05.trough < 0.6 * r1.trough
        @test isapprox(r05.trough / 0.5, r1.trough / 1.0; rtol = 0.2)
        @test r05.nsub < 1.5 * 4375
        @test r05.ncb < 500
    end
end
