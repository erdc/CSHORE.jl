using Test, CSHORE

@testset "fraction_conservation" begin
    @testset "column helpers are per-fraction exact" begin
        nl, nf, lm = 4, 3, 100.0
        bm = zeros(2, nl, nf)
        for il in 1:nl
            bm[1, il, :] .= lm .* [0.5, 0.3, 0.2]
        end
        bm[1, 1, :] .= lm .* [0.9, 0.1, 0.0]
        res = [0.0, 0.0, 1.0]
        before = vec(sum(bm[1, :, :]; dims=1))
        out = zeros(nf)
        CSHORE._column_remove!(bm, 1, 150.0, res, nl, nf, out, lm)
        @test sum(out) ≈ 150.0
        @test out[1] ≈ 0.9lm + 0.5 * 50.0
        after = vec(sum(bm[1, :, :]; dims=1))
        @test after .+ out ≈ before .+ 150.0 .* res
        @test all(bm .>= 0)
        @test vec(sum(bm[1, :, :]; dims=2)) ≈ fill(lm, nl)

        bm2 = copy(bm); bur = zeros(nf)
        add = [10.0, 0.0, 30.0]
        before2 = vec(sum(bm2[1, :, :]; dims=1))
        CSHORE._column_add!(bm2, 1, add, nl, nf, lm, bur)
        @test vec(sum(bm2[1, :, :]; dims=1)) .+ bur ≈ before2 .+ add
        @test sum(bur) ≈ 40.0
        @test bm2[1, 1, :] ≈ [10.0, 0.0, 30.0] .+ bm[1, 1, :] .* (60.0 / lm)
    end

    function bluff_case(; hours = 36, smooth = 0, seaward = :open, bed_kw...)
        x = collect(0.0:1.0:200.0)
        zf(xi) = xi < 120 ? -4.0 + 4.5 * xi / 120 :
                 xi < 140 ? 0.5 + 0.5 * (xi - 120) / 20 :
                 xi < 146 ? 1.0 + 4.0 * (xi - 140) / 6 : 5.0
        z = zf.(x)
        fr = zeros(length(x), 3)
        for j in eachindex(x)
            fr[j, :] = (x[j] >= 140 && z[j] >= 1.0) ? [0.7, 0.25, 0.05] : [0.0, 0.6, 0.4]
        end
        t = collect(0.0:1800.0:hours * 3600.0); th = t ./ 3600
        s = @. exp(-((th - hours / 2) / (hours / 5))^2)
        cfg = configure(
            initial = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true,
                                        composition = BedComposition(grain_sizes = [0.03e-3, 0.15e-3, 0.40e-3], nlayers = 4,
                                                                     layer_thickness = 0.05, porosity = 0.4,
                                                                     fractions = [0.0, 0.6, 0.4], spatial = fr)),
            forcing = Forcing(time = t, hrms = @.(0.3 + 1.2s), tp = @.(6.0 + 3.0s), swl = @.(1.4s), wang = zeros(length(t))),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3, tanphi = 0.63),
                      transport = TransportOptions(formula = :size_adaptive), seaward_sediment = seaward; bed_kw...),
            numerics = Numerics(max_dzb_per_step = 0.02, n_composition_smooth = smooth), mode = :extended)
        st = run_simulation!(cfg; outdir = mktempdir(), outfile = "fc.nc",
                             output_interval_s = 6 * 3600.0)
        mpm = 2650.0 * 0.6
        dV = sum(st.zb[1:st.jmax[1], 1] .- z) * 1.0
        return (; st, dV, x, z, mpm)
    end

    for smooth in (0, 5)
        @testset "bluff silt is not minted (composition smoothing $smooth passes)" begin
            on = bluff_case(; smooth)
            @test on.st.bed_supply_shortfall == 0
            @test isapprox(on.dV + on.st.sed_export_seaward, 0.0; atol = 1e-8)
            sea = on.x .< 140
            silt_sea = sum(on.st.bed_mass[1:length(on.x), :, 1][sea, :])
            bluff_loss = -sum((on.st.zb[1:length(on.x), 1] .- on.z)[.!sea])
            @test silt_sea <= max(bluff_loss, 0.0) * on.mpm * 0.7 + 1e-6
            @test all(on.st.reservoir_frac[findall(sea), 1] .== 0.0)
        end
    end

    @testset "washload: silt leaves instead of settling, budget exact" begin
        wl = bluff_case(; washload_d = 6.3e-5, slopes = SlopeRelaxationConfig(tanphi_dry = 0.0, underwater = false))
        @test wl.st.sed_export_washload > 0
        @test isapprox(wl.dV + wl.st.sed_export_seaward + wl.st.sed_export_washload, 0.0; atol = 1e-8)
        sea = wl.x .< 140
        @test sum(wl.st.bed_mass[1:length(wl.x), :, 1][sea, :]) < 1e-9
    end

    @testset "outflow seaward edge: export only, budget exact" begin
        op = bluff_case(); ou = bluff_case(; seaward = :outflow)
        @test ou.st.sed_export_seaward >= 0
        @test op.st.sed_export_seaward > 0
        @test isapprox(ou.dV + ou.st.sed_export_seaward, 0.0; atol = 1e-8)
    end

    @testset "supply stops at the floor (cover only, AeoLiS non-erodible layer)" begin
        mf = MultifractionConfig(grain_sizes = [0.03e-3, 0.2e-3], nlayers = 3, layer_thickness = 0.1,
                                 porosity = 0.4, initial_fractions = [0.0, 1.0])
        x = collect(0.0:1.0:20.0)
        cfg = configure(
            initial = InitialConditions(dx = 1.0, x = x, z = collect(range(-2, 1; length = 21)), allow_unbounded = true, composition = BedComposition(grain_sizes = [0.03e-3, 0.2e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.0, 1.0])),
            forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [0.5, 0.5], swl = [0.0, 0.0], wang = [0.0, 0.0]),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3)), mode = :extended
        )
        st = CSHORE.initialize_state(cfg)
        mpm = 2650.0 * 0.6; lm = 0.1 * mpm; j = 10
        st.bed_mass[j, 1, :] .= [0.0, lm]
        st.bed_mass[j, 2, :] .= [lm, 0.0]
        st.bed_mass[j, 3, :] .= [lm, 0.0]
        st.hp[j, 1] = 0.1
        n_faces = 20; q = zeros(n_faces, 2)
        q[j, 1] = 1.0e-3; q[j, 2] = 1.0e-3
        CSHORE._limit_outflow_per_fraction_upwind!(q, st, 1000.0, mpm, 2, n_faces, st.dxc, 1, 20)
        @test q[j, 1] == 0.0
        @test q[j, 2] * 1000.0 * mpm / st.dxc[j] ≈ lm
        st.hp[j, 1] = Inf; q .= 0; q[j, 1] = 1.0e-4
        CSHORE._limit_outflow_per_fraction_upwind!(q, st, 1000.0, mpm, 2, n_faces, st.dxc, 1, 20)
        @test q[j, 1] == 1.0e-4

        xs = collect(0.0:1.0:150.0); zs = [-4.0 + 5.0 * xi / 150 for xi in xs]
        t = collect(0.0:1800.0:24 * 3600.0); s = @. exp(-((t / 3600 - 12) / 4)^2)
        cfg2 = configure(
            initial = InitialConditions(dx = 1.0, x = xs, z = copy(zs), hardbottom_z = zs .- 0.1, composition = BedComposition(grain_sizes = [0.03e-3, 0.2e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.0, 1.0])),
            forcing = Forcing(time = t, tp = @.(6.0 + 3.0s), hrms = @.(0.3 + 1.2s), swl = @.(0.5s), wang = zeros(length(t))),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3, tanphi = 0.63), seaward_sediment = :open),
            hydro = Hydrodynamics(roller = false),
            numerics = Numerics(max_dzb_per_step = 0.02), mode = :extended
        )
        st2 = CSHORE.initialize_state(cfg2)
        n = length(xs)
        for jj in 1:n
            st2.bed_mass[jj, 1, :] .= [0.0, lm]; st2.bed_mass[jj, 2, :] .= [lm, 0.0]
            st2.bed_mass[jj, 3, :] .= [lm, 0.0]; st2.reservoir_frac[jj, :] .= [1.0, 0.0]
        end
        silt0 = sum(st2.bed_mass[1:n, :, 1])
        maxsurf = 0.0
        for it in 1:(length(t) - 1)
            CSHORE.step_bc_window!(st2, cfg2, it)
            maxsurf = max(maxsurf, maximum(abs.(st2.qbx[1:n, 1])) + maximum(abs.(st2.qsx[1:n, 1])))
        end
        @test all(st2.zb[1:n, 1] .>= st2.zb_hard[1:n, 1] .- 1e-9)
        @test maxsurf < 1e-12
        @test sum(st2.bed_mass[1:n, :, 1]) < 1e-6 * silt0
        @test all(sum(st2.bed_mass[jj, :, :]) <= (st2.zb[jj, 1] - st2.zb_hard[jj, 1]) * mpm + 1e-6
                  for jj in 1:n)
        @test st2.bed_supply_shortfall == 0
        @test maximum(abs.(st2.zb[1:n, 1] .- zs)) > 0.01
    end

    @testset "removed bookkeeping settings fail with a migration message" begin
        x = collect(0.0:1.0:50.0); t = [0.0, 3600.0]
        base = (dx = 1.0, bathymetry_x = x, bathymetry_z = collect(range(-3, 2; length = 51)),
                friction = 0.015, timebc = t, tpbc = [8.0, 8.0], hrmsbc = [0.5, 0.5],
                swlbc = [0.0, 0.0], wangbc = [0.0, 0.0], options = CSHORE.OptionFlags(iprofl = 1),
                sediment = SedimentConfig(d50 = 0.3e-3), allow_unbounded = true)
        for mkw in ((; pickup_smoother = false), (; n_pickup_smooth = 3), (; pickup_wetgate = true),
                    (; fraction_conservation = true), (; process_mixtoplayer = false))
            @test_throws MethodError MultifractionConfig(; grain_sizes = [0.2e-3, 0.4e-3], initial_fractions = [0.5, 0.5], mkw...)
        end
        @test_throws MethodError Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3), fraction_conservation = true)
        dir = mktempdir()
        open(joinpath(dir, "b.csv"), "w") do io; println(io, "x,z"); for xi in 0:5:50; println(io, xi, ",", -3 + 0.1xi); end; end
        open(joinpath(dir, "bc.csv"), "w") do io; println(io, "time,hrms,tp,swl"); println(io, "0,0.5,8,0"); println(io, "3600,0.5,8,0"); end
        p = joinpath(dir, "old.cshore")
        write(p, "scour_floor_z = -10.0\nexact_mass = true\n[grid]\ndx = 5.0\n[bathymetry]\nfile = \"b.csv\"\nfriction = 0.015\n" *
                 "[boundary]\nbc_file = \"bc.csv\"\n[sediment]\nd50 = 0.0003\n[multifraction]\ngrain_sizes = [0.0003]\npickup_smoother = false\n")
        err = try CSHORE.read_cshorejl(p; mode = :extended); "" catch e; sprint(showerror, e) end
        @test occursin("exact_mass", err) && occursin("pickup_smoother", err) && occursin("migrate_cshore_config", err)
    end
    @testset "supply limiter passes final inflow through a cell that holds none of the fraction" begin
        x = collect(0.0:1.0:60.0); z = -3.0 .+ 0.05 .* x
        nt = 3; t = collect(0.0:1800.0:(nt - 1) * 1800.0)
        cfg = configure(initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = z,
                                                    composition = BedComposition(grain_sizes = [2.0e-4, 2.0e-5], fractions = [0.7, 0.3])),
                        forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(0.5, nt), swl = fill(0.0, nt)),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4)), mode = :extended)
        st = CSHORE.initialize_state(cfg); jm = st.jmax[1]; nf = 2; n_faces = jm - 1
        mpm = CSHORE.sediment(cfg.user).sg * 1000.0 * (1.0 - cfg.user.initial.composition.porosity)
        q = st.exner_ws.q_face; j0 = 10; k = 2; delt = 100.0
        strip!(j) = (st.bed_mass[j, :, k] .= 0.0; st.buried_mass[j, k] = 0.0; st.reservoir_frac[j, k] = 0.0)
        fill!(q, 0.0); q[1:n_faces, k] .= 0.01; strip!(j0)
        CSHORE._limit_outflow_per_fraction_upwind!(q, st, delt, mpm, nf, n_faces, st.dxc, 1, jm)
        @test q[j0 - 1, k] > 0.0
        @test q[j0, k] ≈ q[j0 - 1, k] atol = 1e-12
        fill!(q, 0.0); q[1:n_faces, k] .= -0.01
        CSHORE._limit_outflow_per_fraction_upwind!(q, st, delt, mpm, nf, n_faces, st.dxc, 1, jm)
        @test q[j0, k] < 0.0
        @test q[j0 - 1, k] ≈ q[j0, k] atol = 1e-12
        fill!(q, 0.0); q[1:n_faces, k] .= -0.01; strip!(j0 + 1)
        CSHORE._limit_outflow_per_fraction_upwind!(q, st, delt, mpm, nf, n_faces, st.dxc, 1, jm)
        @test q[j0 + 1, k] < 0.0
        @test q[j0 - 1, k] ≈ q[j0 + 1, k] atol = 1e-12
        fill!(q, 0.0); q[j0 - 1, k] = -0.01; q[j0, k] = 0.01
        CSHORE._limit_outflow_per_fraction_upwind!(q, st, delt, mpm, nf, n_faces, st.dxc, 1, jm)
        @test q[j0 - 1, k] == 0.0 && q[j0, k] == 0.0
        fill!(q, 0.0); q[j0 - 1, k] = 0.01; q[j0, k] = 0.01; strip!(j0 - 1)
        CSHORE._limit_outflow_per_fraction_upwind!(q, st, delt, mpm, nf, n_faces, st.dxc, 1, jm)
        @test q[j0 - 1, k] == 0.0 && q[j0, k] == 0.0
    end

    @testset "every size class is conserved against the substrate above the floor" begin
        prof(xi) = xi < 300 ? -6.0 + xi / 50 : xi < 322 ? (xi - 300) / 15 : xi < 328.5 ? 1.4667 + (xi - 322) : 8.0
        x = collect(0.0:1.0:400.0); z = prof.(x)
        t = collect(0.0:1800.0:2 * 3600.0); n = length(t)
        gs, fr = [1.6e-5, 5.0e-5, 8.0e-5, 1.6e-4], [0.1, 0.3, 0.3, 0.3]
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = minimum(z) - 3.0,
                                                    composition = BedComposition(grain_sizes = gs, fractions = fr)),
                        forcing = Forcing(time = t, hrms = fill(2.0, n), tp = fill(10.0, n), swl = fill(1.0, n)),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 1.0e-4)), mode = :extended)
        st = CSHORE.initialize_state(cfg); jm = st.jmax[1]
        pc = CSHORE.ProvenanceConfig(["all"], ones(Int, cfg.grid.nn)); prov = CSHORE.init_provenance(pc, st, cfg)
        ρ = CSHORE.sediment(cfg.user).sg * 1000.0 * (1 - cfg.user.initial.composition.porosity)
        nf = 4; nl = size(st.bed_mass, 2)
        function inventory(st)
            M = zeros(nf)
            for j in 1:jm
                cover = CSHORE._sed_cover(st, j, 1) * ρ
                col = 0.0; bur = 0.0
                for k in 1:nf
                    ck = sum(max(st.bed_mass[j, il, k], 0.0) for il in 1:nl); bk = max(st.buried_mass[j, k], 0.0)
                    M[k] += (ck + bk) * st.dxc[j]; col += ck; bur += bk
                end
                below = max(cover - col - bur, 0.0)
                for k in 1:nf; M[k] += below * st.reservoir_frac[j, k] * st.dxc[j]; end
            end
            return M ./ ρ
        end
        M0 = inventory(st)
        for it in 1:n - 1
            CSHORE.step_bc_window!(st, cfg, it; prov_state = prov, prov_cfg = pc)
        end
        M1 = inventory(st); E = vec(prov.exported_src) ./ ρ
        @test E[1] > 1.0
        @test st.bed_supply_shortfall < 1e-6
        for k in 1:nf
            @test isapprox(M1[k] + E[k], M0[k]; rtol = 1e-6)
        end
        @test isapprox(sum(M1) + sum(E), sum(M0); rtol = 1e-9)
    end

    @testset "several grain sizes: no checkerboard in the surface mix" begin
        x = collect(0.0:1.0:260.0)
        z = [(xi <= 200 ? -8.0 + 0.05 * xi : 2.0) + 4.0 * exp(-(xi - 222.5)^2 / 450.0) for xi in x]
        t = collect(0.0:1800.0:12 * 3600.0); n = length(t)
        gs = [0.1, 0.2, 0.3, 0.5, 1.0] .* 1e-3; gf = [0.1, 0.2, 0.4, 0.2, 0.1]
        cfg = configure(
            initial = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true,
                                        composition = BedComposition(grain_sizes = gs, fractions = gf)),
            forcing = Forcing(time = t, hrms = fill(1.0, n), tp = fill(8.0, n), swl = fill(0.5, n), wang = zeros(n)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = sum(gs .* gf))), mode = :extended)
        st = run_simulation!(cfg; outdir = mktempdir(), outfile = "cb.nc", output_interval_s = 12 * 3600.0)
        nx = length(x)
        dz = st.zb[1:nx, 1] .- z
        top = st.bed_mass[1:nx, 1, :]
        d50 = (top * gs) ./ max.(vec(sum(top; dims = 2)), eps())
        act = findall(abs.(dz[2:end-1]) .> 0.005) .+ 1
        extremum(f, j) = (f[j] - f[j - 1]) * (f[j + 1] - f[j]) < 0
        @test length(act) > 80
        @test count(j -> extremum(d50, j), act) / length(act) < 0.12
    end

end
