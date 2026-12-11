using Test, CSHORE

@testset "wet-face repose" begin
    function bluff(; on = true, tanphi_dry = 1.732, tanphi = 0.63, nt = 3)
        dx = 0.5; x = collect(0.0:dx:100.0)
        zf(xi) = xi < 80 ? -3.0 + 4.0 * xi / 80 : xi < 84 ? 1.0 + 1.5 * (xi - 80) : 7.0
        z = zf.(x)
        t = collect(0.0:3600.0:(nt - 1) * 3600.0)
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = dx, x = x, z = z, T_init = 2.0, T_lower = -5.0,
                                        composition = BedComposition(grain_sizes = [1.5e-4, 4e-4], fractions = [0.5, 0.5],
                                                                     nlayers = 3, layer_thickness = 0.05, porosity = 0.4)),
            forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(1.0, nt), swl = fill(1.2, nt),
                              thermal = ThermalForcing(time = t, T_air = fill(10.0, nt), T_water = fill(4.0, nt))),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, tanphi = tanphi), seaward_sediment = :closed,
                      slopes = SlopeRelaxationConfig(tanphi_dry = tanphi_dry, wet_face_repose = on)),
            thermal = Thermal(moisture = 0.5),
            numerics = Numerics(thermal_nz = 60, thermal_dz = 0.05), mode = :extended)
        st = CSHORE.initialize_state(cfg)
        return cfg, st
    end
    slopes(st) = (jm = st.jmax[1]; diff(st.zb[1:jm, 1]) ./ st.dxf[1:jm - 1])
    unsub(st, j) = !(st.swldep[j, 1] > 0.0 && st.swldep[j + 1, 1] > 0.0)
    function inventory(st, cfg, zref)
        rho = CSHORE.sediment(cfg.user).sg * 1000.0 * (1 - cfg.user.initial.composition.porosity)
        jm = st.jmax[1]; nf = size(st.bed_mass, 3); nl = size(st.bed_mass, 2); M = zeros(nf)
        for j in 1:jm
            tracked = 0.0
            for k in 1:nf
                ck = sum(max(st.bed_mass[j, il, k], 0.0) for il in 1:nl) +
                     max(st.buried_mass[j, k], 0.0) + max(st.frozen_mass[j, k], 0.0)
                M[k] += ck * st.dxc[j]; tracked += ck
            end
            rest = rho * (st.zb[j, 1] - zref) - tracked
            for k in 1:nf; M[k] += rest * st.reservoir_frac[j, k] * st.dxc[j]; end
        end
        return M ./ rho
    end

    @testset "after a wave window the washed toe stands at the submerged angle" begin
        cfg, st = bluff()
        @test cfg.user.bed.slopes.wet_face_repose
        zref = -10.0; M0 = inventory(st, cfg, zref)
        for it in 1:2; CSHORE.step_bc_window!(st, cfg, it); end
        s = slopes(st); jm = st.jmax[1]
        @test st.jdry > st.jr && !st.swash_still
        wet = [j for j in 1:st.jdry if unsub(st, j)]
        @test length(wet) >= 10
        @test maximum(abs.(s[wet])) <= 0.63 + 1e-5
        above = (st.jdry + 1):(jm - 1)
        @test maximum(abs.(s[above])) > 1.4
        @test maximum(abs.(s[above])) <= 1.732 + 1e-4
        @test CSHORE._wet_zone_end(st, cfg, 1) == st.jdry
        M1 = inventory(st, cfg, zref)
        for k in eachindex(M0)
            @test isapprox(M1[k], M0[k]; rtol = 1e-10)
        end
        @test abs(CSHORE.mass_budget_terms(st, cfg, 1).residual) < 1e-9

        cfo, sto = bluff(on = false)
        for it in 1:2; CSHORE.step_bc_window!(sto, cfo, it); end
        so = slopes(sto)
        @test maximum(abs.(so[[j for j in 1:sto.jdry if unsub(sto, j)]])) > 1.0
    end

    @testset "collapsed swash: the wet zone reaches the run-up limit" begin
        cfg, st = bluff()
        CSHORE.step_bc_window!(st, cfg, 1)
        jr = st.jr; st.jwd = jr; st.jdry = jr; st.swash_still = false
        jw = CSHORE._wet_zone_end(st, cfg, 1)
        r = CSHORE._runup_stats(st, cfg, st.itime, 1; jdry = jr)
        R = r.r2p - (st.zb[jr, 1] + max(st.h[jr], 0.0))
        @test R > 0.0 && jw > jr
        xsat = 0.25 * sqrt(2.0 * CSHORE.GRAV * R) * cfg.user.forcing.tp[st.itime]
        @test st.xb[jw] <= st.xb[jr] + xsat + 1e-9
        @test all(st.zb[(jr + 1):(jw - 1), 1] .< r.r2p)
        @test st.jdry == jr && st.jwd == jr
    end

    @testset "dry angle at or below the submerged angle: bit-identical on and off" begin
        a, sa = bluff(on = true, tanphi_dry = 0.5)
        b, sb = bluff(on = false, tanphi_dry = 0.5)
        for it in 1:2
            CSHORE.step_bc_window!(sa, a, it); CSHORE.step_bc_window!(sb, b, it)
        end
        @test sa.zb == sb.zb && sa.bed_mass == sb.bed_mass && sa.nsub == sb.nsub
    end

    function plain(; on = true, solver = Solver())
        dx = 0.5; x = collect(0.0:dx:100.0)
        zf(xi) = xi < 80 ? -3.0 + 4.0 * xi / 80 : xi < 84 ? 1.0 + 1.5 * (xi - 80) : 7.0
        nt = 3; t = collect(0.0:3600.0:(nt - 1) * 3600.0)
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = dx, dx_fine = 0.0, x = x, z = zf.(x)),
            forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(1.0, nt), swl = fill(1.2, nt)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4, tanphi = 0.63),
                      slopes = SlopeRelaxationConfig(tanphi_dry = 1.732, wet_face_repose = on)),
            solver = solver, mode = :extended)
        st = CSHORE.initialize_state(cfg)
        for it in 1:2; CSHORE.step_bc_window!(st, cfg, it); end
        return st
    end

    @testset "FORTRAN numerics: bit-identical on and off" begin
        @test plain(on = true).zb != plain(on = false).zb
        for sol in (Solver(fortran_numerics = true), Solver(exner = :fortran_change))
            son = plain(on = true, solver = sol); soff = plain(on = false, solver = sol)
            @test son.zb == soff.zb && son.nsub == soff.nsub
        end
    end

    @testset "a landward lake in the still-water branch is not wet" begin
        prof(xi) = xi < 25 ? -3.0 + 2.5 * xi / 25 : xi < 26.5 ? -0.5 + (xi - 25) : xi < 35 ? 1.0 :
                   xi < 36.5 ? 1.0 - (xi - 35) : xi < 45 ? -0.5 : xi < 48.5 ? -0.5 + (xi - 45) : 3.0
        x = collect(0.0:0.5:60.0); z = prof.(x)
        cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 0.5, dx_fine = 0.0),
                        forcing = Forcing(time = [0.0, 3600.0], hrms = [0.3, 0.3], tp = [6.0, 6.0], swl = [0.2, 0.2]),
                        bed = Bed(friction = 0.015, morphodynamic = false, sediment = SedimentConfig(tanphi = 0.63),
                                  slopes = SlopeRelaxationConfig(tanphi_dry = 1.732)), mode = :extended)
        st = CSHORE.initialize_state(cfg); CSHORE.step_bc_window!(st, cfg, 1)
        st.jr = findfirst(>=(15.0), st.xb); st.march_abort = 1
        CSHORE.wetdry!(st, cfg, 1, 1, 1)
        xb = st.xb[1:st.jmax[1]]
        jsea = findlast(xi -> xi <= 25.5, xb)
        jlake = findlast(xi -> xi <= 45.5, xb)
        @test st.swash_still
        @test st.jdry >= jlake
        @test CSHORE._wet_zone_end(st, cfg, 1) == jsea
        zb0 = copy(st.zb[:, 1]); v0 = sum(st.zb[1:st.jmax[1], 1] .* st.dxc[1:st.jmax[1]])
        CSHORE.apply_subaerial_avalanche!(st, cfg, 1)
        s = slopes(st)
        @test abs(s[jsea]) <= 0.63 + 1e-12
        @test st.zb[(jsea + 2):end, 1] == zb0[(jsea + 2):end]
        @test isapprox(sum(st.zb[1:st.jmax[1], 1] .* st.dxc[1:st.jmax[1]]), v0; atol = 1e-12)
        st.jr = st.jmax[1] - 5; st.march_abort = 0
        CSHORE.wetdry!(st, cfg, 1, 1, 1)
        @test !st.swash_still
    end

    @testset "the still-water flag is cleared when the overtopping iteration marches the swash" begin
        prof(xi) = xi < 25 ? -3.0 + 2.9 * xi / 25 : xi < 26 ? -0.1 + 0.35 * (xi - 25) : xi < 30 ? 0.25 :
                   xi < 30.75 ? 0.25 - 1.0 * (xi - 30) : xi < 40 ? -0.5 : xi < 40.74 ? -0.5 + 1.0 * (xi - 40) : 0.24
        x = collect(0.0:0.5:50.0); z = prof.(x)
        mk(morph) = configure(initial = InitialConditions(x = x, z = copy(z), dx = 0.5, dx_fine = 0.0, allow_unbounded = true),
                              forcing = Forcing(time = [0.0, 3600.0], hrms = [0.3, 0.3], tp = [6.0, 6.0], swl = [0.2, 0.2]),
                              bed = Bed(friction = 0.015, morphodynamic = morph, sediment = SedimentConfig(tanphi = 0.63),
                                        slopes = SlopeRelaxationConfig(tanphi_dry = 1.732)), mode = :extended)
        cfg0 = mk(false); cfg = mk(true)
        st = CSHORE.initialize_state(cfg0); CSHORE.step_bc_window!(st, cfg0, 1)
        jr0 = findfirst(>=(15.0), st.xb); st.qo[1] = 0.0
        flags = Bool[]; jdrys = Int[]
        for iteqo in 1:3
            st.jr = jr0; st.march_abort = 1; st.wsetup[jr0] = 0.1
            st.iteqo = iteqo
            CSHORE.overtopping_rate!(st, cfg, 1, 1, iteqo)
            push!(flags, st.swash_still); push!(jdrys, st.jdry)
        end
        @test flags[1] && flags[2]
        @test jdrys[3] < jdrys[2]
        @test !flags[3]
        @test CSHORE._wet_zone_end(st, cfg, 1) == st.jdry
    end

    @testset "a collapsed swash short of the shoreline still wets the waterline face" begin
        dx = 0.5; x = collect(0.0:dx:100.0)
        zf(xi) = xi < 80 ? -3.0 + 4.0 * xi / 80 : xi < 84 ? 1.0 + 1.5 * (xi - 80) : 7.0
        mk(morph) = configure(initial = InitialConditions(allow_unbounded = true, dx = dx, dx_fine = 0.0, x = x, z = zf.(x)),
                              forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [1.0, 1.0], swl = [1.2, 1.2]),
                              bed = Bed(friction = 0.015, morphodynamic = morph, sediment = SedimentConfig(d50 = 2.5e-4, tanphi = 0.63),
                                        slopes = SlopeRelaxationConfig(tanphi_dry = 1.732)), mode = :extended)
        cfg = mk(true); cfg0 = mk(false)
        st = CSHORE.initialize_state(cfg); CSHORE.step_bc_window!(st, cfg0, 1)
        st.jr = findfirst(>=(60.0), st.xb); st.march_abort = 3
        CSHORE.wetdry!(st, cfg, 1, 1, 1)
        @test !st.swash_still && st.jdry == st.jr && st.jswl[1] - 1 > st.jr + 10
        @test CSHORE._wet_zone_end(st, cfg, 1) >= st.jswl[1] - 1
    end

    @testset ".cshore reader: [slopes] wet_face_repose" begin
        base = read(joinpath(@__DIR__, "..", "examples", "benchmarks", "template.cshore"), String)
        dir = mktempdir()
        rd(extra) = (p = joinpath(dir, "c.cshore"); write(p, base * extra); CSHORE.read_cshorejl(p; mode = :extended))
        @test rd("").user.bed.slopes.wet_face_repose
        c = rd("\n[slopes]\ntanphi_dry = 1.732\nwet_face_repose = false\n")
        @test !c.user.bed.slopes.wet_face_repose && c.user.bed.slopes.tanphi_dry == 1.732 && c.user.bed.slopes.min_thaw == 0.01
        @test rd("\n[slopes]\ntanphi_dry = 1.0\n").user.bed.slopes.wet_face_repose
        err = try rd("\n[slopes]\nwet_face_repos = false\n"); nothing catch e; e end
        @test err isa ArgumentError && occursin("unknown key `wet_face_repos` in [slopes]", err.msg)
    end
end
