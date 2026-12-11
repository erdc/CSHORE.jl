using Test
using CSHORE
using CSHORE: initialize_state, apply_initial_bathymetry!,
              CSHORE.OptionFlags, MultifractionConfig,
              ProvenanceConfig, ProvenanceState,
              init_provenance, step_provenance!, provenance_fractions,
              nfractions, run_simulation!

@testset "Provenance tracking" begin

    n_nodes = 20
    x = collect(0.0:1.0:Float64(n_nodes - 1))
    z = range(-3.0, 1.0; length=n_nodes) |> collect

    mf = MultifractionConfig(
        grain_sizes=[0.15e-3, 0.30e-3],
        nlayers=3, layer_thickness=0.1, porosity=0.4,
        initial_fractions=[0.5, 0.5],
    )
    cfg = configure(
        initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [0.15e-3, 0.30e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.5, 0.5])),
        forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [1.0, 1.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.25e-3)), mode = :extended
    )

    source_mask = [j <= 10 ? 1 : 2 for j in 1:cfg.grid.nn]
    prov_cfg = ProvenanceConfig(["offshore", "nearshore"], source_mask)

    @testset "ProvenanceConfig construction" begin
        @test prov_cfg.n_sources == 2
        @test prov_cfg.source_labels == ["offshore", "nearshore"]
        @test prov_cfg.source_mask[5] == 1
        @test prov_cfg.source_mask[15] == 2

        bad_mask = fill(1, cfg.grid.nn); bad_mask[5] = 3
        @test_throws ArgumentError ProvenanceConfig(["a", "b"], bad_mask)
    end

    @testset "init_provenance — initial assignment" begin
        state = initialize_state(cfg)

        prov = init_provenance(prov_cfg, state, cfg)
        jmax = state.jmax[1]
        nf = nfractions(CSHORE.multifraction(cfg.user))

        @test size(prov.bed_mass_src) == (cfg.grid.nn, nf, 2)

        for j in 1:10
            for k in 1:nf
                @test prov.bed_mass_src[j, k, 1] ≈ state.bed_mass[j, 1, k] atol=1e-12
                @test prov.bed_mass_src[j, k, 2] ≈ 0.0 atol=1e-12
            end
        end

        for j in 11:jmax
            for k in 1:nf
                @test prov.bed_mass_src[j, k, 1] ≈ 0.0 atol=1e-12
                @test prov.bed_mass_src[j, k, 2] ≈ state.bed_mass[j, 1, k] atol=1e-12
            end
        end
    end

    @testset "mass conservation invariant at t=0" begin
        state = initialize_state(cfg)
        prov = init_provenance(prov_cfg, state, cfg)
        jmax = state.jmax[1]
        nf = nfractions(CSHORE.multifraction(cfg.user))

        for j in 1:jmax
            for k in 1:nf
                sum_s = sum(prov.bed_mass_src[j, k, :])
                @test sum_s ≈ state.bed_mass[j, 1, k] atol=1e-10
            end
        end
    end

    @testset "step_provenance! erosion: proportional removal" begin
        state = initialize_state(cfg)
        prov = init_provenance(prov_cfg, state, cfg)

        jtest = 5
        nf_t = nfractions(CSHORE.multifraction(cfg.user))
        for k2 in 1:nf_t
            m_total = state.bed_mass[jtest, 1, k2]
            prov.bed_mass_src[jtest, k2, 1] = 0.7 * m_total
            prov.bed_mass_src[jtest, k2, 2] = 0.3 * m_total
        end

        bed_before = copy(state.bed_mass[1:state.jmax[1], 1, :])

        erosion_frac = 0.2
        for k2 in 1:nf_t
            state.bed_mass[jtest, 1, k2] *= (1.0 - erosion_frac)
        end

        step_provenance!(prov, prov_cfg, bed_before, state, cfg, 1)

        for k2 in 1:nf_t
            total_after = sum(prov.bed_mass_src[jtest, k2, :])
            frac1 = prov.bed_mass_src[jtest, k2, 1] / total_after
            frac2 = prov.bed_mass_src[jtest, k2, 2] / total_after
            @test frac1 ≈ 0.7 atol=1e-8
            @test frac2 ≈ 0.3 atol=1e-8
        end

        for j in 2:(state.jmax[1] - 1)
            for k2 in 1:nf_t
                sum_s = sum(prov.bed_mass_src[j, k2, :])
                @test sum_s ≈ state.bed_mass[j, 1, k2] atol=1e-8
            end
        end
    end

    @testset "step_provenance! deposition: donor attribution" begin
        state = initialize_state(cfg)
        prov = init_provenance(prov_cfg, state, cfg)

        jtest = 8
        nf = nfractions(CSHORE.multifraction(cfg.user))

        bed_before = copy(state.bed_mass[1:state.jmax[1], 1, :])

        dep_amount = 0.01 * state.bed_mass[jtest, 1, 1]
        for k in 1:nf
            state.bed_mass[jtest, 1, k]     += dep_amount
            state.bed_mass[jtest - 1, 1, k] -= dep_amount
        end

        step_provenance!(prov, prov_cfg, bed_before, state, cfg, 1)

        for k in 1:nf
            delta_s1 = prov.bed_mass_src[jtest, k, 1] - bed_before[jtest, k] * 1.0
            @test delta_s1 ≥ 0.0
        end

        for j in 2:(state.jmax[1] - 1)
            for k in 1:nf
                sum_s = sum(prov.bed_mass_src[j, k, :])
                @test sum_s ≈ state.bed_mass[j, 1, k] atol=1e-8
            end
        end
    end

    @testset "provenance_fractions normalisation" begin
        state = initialize_state(cfg)
        prov = init_provenance(prov_cfg, state, cfg)

        for j in [3, 8, 12, 17]
            f = provenance_fractions(prov, j, 1)
            @test length(f) == 2
            @test sum(f) ≈ 1.0 atol=1e-12
            @test all(f .≥ 0)
        end

        prov.bed_mass_src[1, 1, :] .= 0.0
        f0 = provenance_fractions(prov, 1, 1)
        @test all(f0 .== 0.0)
    end

    @testset "mass conservation invariant through full run" begin
        ntimes = 5
        cfg_run = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [0.15e-3, 0.30e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.5, 0.5])),
            forcing = Forcing(time = collect(range(0.0, 4 * 3600.0; length=ntimes)), tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.25e-3)), mode = :extended
        )

        mask_run = [j <= 10 ? 1 : 2 for j in 1:cfg_run.grid.nn]
        prov_cfg_run = ProvenanceConfig(["offshore", "nearshore"], mask_run)

        st_run = initialize_state(cfg_run)
        prov_run = init_provenance(prov_cfg_run, st_run, cfg_run)

        for itime in 1:(ntimes - 1)
            CSHORE.step_bc_window!(st_run, cfg_run, itime;
                                   prov_state=prov_run, prov_cfg=prov_cfg_run)
        end
        @test !any(isnan, st_run.zb[1:st_run.jmax[1], 1])

        jmax_l = st_run.jmax[1]
        nf = size(st_run.bed_mass, 3)
        ledger_total = 0.0
        bed_total = 0.0
        max_rel = 0.0
        for j in 1:jmax_l, k in 1:nf
            led = sum(prov_run.bed_mass_src[j, k, :])
            bed = st_run.bed_mass[j, 1, k]
            ledger_total += led
            bed_total += bed
            bed > 1e-6 && (max_rel = max(max_rel, abs(led - bed) / bed))
        end
        @test ledger_total ≈ bed_total rtol=1e-9
        @test max_rel < 1e-6
        nl = size(st_run.bed_mass, 2)
        sub_led = sum(prov_run.bed_mass_src_sub[1:jmax_l, :, :])
        sub_bed = sum(st_run.bed_mass[1:jmax_l, 2:nl, :])
        @test sub_led ≈ sub_bed rtol=1e-9
    end

    @testset "provenance mixing after transport" begin
        ntimes = 4
        cfg_mix = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [0.15e-3, 0.30e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.5, 0.5])),
            forcing = Forcing(time = collect(range(0.0, 3 * 3600.0; length=ntimes)), tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.25e-3)), mode = :extended
        )
        mask_mix = [j <= 10 ? 1 : 2 for j in 1:cfg_mix.grid.nn]
        prov_cfg_mix = ProvenanceConfig(["offshore", "nearshore"], mask_mix)

        prov_state_mix = let
            st0 = initialize_state(cfg_mix)
            ps = init_provenance(prov_cfg_mix, st0, cfg_mix)
            bed_before = copy(st0.bed_mass[1:st0.jmax[1], 1, :])
            step_provenance!(ps, prov_cfg_mix, bed_before, st0, cfg_mix, 1)
            ps
        end

        st_chk = initialize_state(cfg_mix)
        nf = nfractions(CSHORE.multifraction(cfg_mix.user))
        jmax = st_chk.jmax[1]
        prov_chk = init_provenance(prov_cfg_mix, st_chk, cfg_mix)

        for j in 1:jmax
            for k in 1:nf
                s = sum(prov_chk.bed_mass_src[j, k, :])
                @test s ≈ st_chk.bed_mass[j, 1, k] atol=1e-10
            end
        end

        for j in 1:10
            f = provenance_fractions(prov_chk, j, 1)
            @test f[1] ≈ 1.0 atol=1e-10
            @test f[2] ≈ 0.0 atol=1e-10
        end

        for j in 11:jmax
            f = provenance_fractions(prov_chk, j, 1)
            @test f[1] ≈ 0.0 atol=1e-10
            @test f[2] ≈ 1.0 atol=1e-10
        end
    end

    @testset "NetCDF provenance output round-trip" begin
        using NCDatasets
        tmp = joinpath(mktempdir(), "prov_test.nc")

        ntimes_nc = 3
        cfg_nc = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [0.15e-3, 0.30e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.5, 0.5])),
            forcing = Forcing(time = collect(range(0.0, 2 * 3600.0; length=ntimes_nc)), tp = fill(8.0, ntimes_nc), hrms = fill(0.5, ntimes_nc), swl = fill(0.0, ntimes_nc)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.25e-3)), mode = :extended
        )
        mask_nc = [j <= 10 ? 1 : 2 for j in 1:cfg_nc.grid.nn]
        prov_cfg_nc = ProvenanceConfig(["offshore", "nearshore"], mask_nc)

        run_simulation!(cfg_nc;
                        outdir=dirname(tmp), outfile=basename(tmp),
                        provenance=prov_cfg_nc)

        @test isfile(tmp)
        NCDataset(tmp, "r") do ds
            @test haskey(ds.dim, "source")
            @test Int(ds.dim["source"]) == 2
            @test haskey(ds, "bed_mass_source")

            nf_nc = nfractions(CSHORE.multifraction(cfg_nc.user))
            @test size(ds["bed_mass_source"]) == (n_nodes, nf_nc, 2, ntimes_nc)

            j_left = 5
            for k in 1:nf_nc
                src1_mass = ds["bed_mass_source"][j_left, k, 1, 1]
                src2_mass = ds["bed_mass_source"][j_left, k, 2, 1]
                total = src1_mass + src2_mass
                @test src1_mass / total ≈ 1.0 atol=1e-6
                @test src2_mass / total ≈ 0.0 atol=1e-6
            end

            j_right = 15
            for k in 1:nf_nc
                src1_mass = ds["bed_mass_source"][j_right, k, 1, 1]
                src2_mass = ds["bed_mass_source"][j_right, k, 2, 1]
                total = src1_mass + src2_mass
                @test src1_mass / total ≈ 0.0 atol=1e-6
                @test src2_mass / total ≈ 1.0 atol=1e-6
            end

            @test haskey(ds.attrib, "provenance_n_sources")
            @test Int(ds.attrib["provenance_n_sources"]) == 2

            @test !any(isnan, ds["bed_mass_source"][:, :, :, :])
        end
    end

    @testset "step_provenance! bypass transport keeps its source label" begin
        state = initialize_state(cfg)
        prov = init_provenance(prov_cfg, state, cfg)
        jmax = state.jmax[1]; nf = nfractions(CSHORE.multifraction(cfg.user))
        bed_before = copy(state.bed_mass[1:jmax, 1, :])
        src2_before = copy(prov.bed_mass_src[1:jmax, :, 2])
        fill!(state.pickup_fractions, 0.0)
        jsrc, jdep = 18, 3
        dep = zeros(nf)
        for k in 1:nf
            m = 0.02 * state.bed_mass[jsrc, 1, k]
            state.pickup_fractions[jsrc, k] =  m
            dep[k] = m * state.dxc[jsrc] / state.dxc[jdep]
            state.pickup_fractions[jdep, k] = -dep[k]
            state.bed_mass[jsrc, 1, k] -= m
            state.bed_mass[jdep, 1, k] += dep[k]
        end
        step_provenance!(prov, prov_cfg, bed_before, state, cfg, 1)
        for k in 1:nf
            @test prov.bed_mass_src[jdep, k, 2] - src2_before[jdep, k] ≈ dep[k] rtol=1e-9
            @test prov.bed_mass_src[jdep, k, 1] ≈ bed_before[jdep, k] rtol=1e-9
            for j in 4:17, s in 1:2
                @test prov.bed_mass_src[j, k, s] ≈ (s == 1 ? (j <= 10 ? bed_before[j, k] : 0.0) :
                                                              (j <= 10 ? 0.0 : bed_before[j, k])) atol=1e-10
            end
            for j in 1:jmax
                @test sum(prov.bed_mass_src[j, k, :]) ≈ state.bed_mass[j, 1, k] atol=1e-9
            end
        end
    end

    @testset "step_provenance! burial and re-exposure keep the source label" begin
        state = initialize_state(cfg)
        prov = init_provenance(prov_cfg, state, cfg)
        jmax = state.jmax[1]; j = 5; k = 1
        fill!(state.pickup_fractions, 0.0)
        before2 = prov.bed_mass_src[j, k, 2] + prov.bed_mass_src_sub[j, k, 2]
        m = 0.05 * state.bed_mass[j, 1, k]
        state.bed_mass[j, 1, k] += m; state.bed_mass[j + 1, 1, k] -= m
        prov.bed_mass_src[j + 1, k, 1] = 0.0
        prov.bed_mass_src[j + 1, k, 2] = state.bed_mass[j + 1, 1, k] + m
        step_provenance!(prov, prov_cfg, zeros(1, 1), state, cfg, 1; route_transport=false)
        @test prov.bed_mass_src[j, k, 2] ≈ m rtol=1e-9
        state.bed_mass[j, 1, k] -= m; state.bed_mass[j, 2, k] += m
        step_provenance!(prov, prov_cfg, zeros(1, 1), state, cfg, 1; route_transport=false)
        @test prov.bed_mass_src_sub[j, k, 2] > 0
        @test prov.bed_mass_src[j, k, 2] + prov.bed_mass_src_sub[j, k, 2] ≈ before2 + m rtol=1e-9
        state.bed_mass[j, 2, k] -= m; state.bed_mass[j, 1, k] += m
        step_provenance!(prov, prov_cfg, zeros(1, 1), state, cfg, 1; route_transport=false)
        @test prov.bed_mass_src[j, k, 2] + prov.bed_mass_src_sub[j, k, 2] ≈ before2 + m rtol=1e-6
        @test sum(prov.bed_mass_src[j, k, :]) ≈ state.bed_mass[j, 1, k] rtol=1e-9
    end

end

@testset "provenance: open seaward boundary is routed and booked by source" begin
    n = 20; x = collect(0.0:1.0:n-1); z = collect(range(-3.0, 1.0; length = n))
    mf = MultifractionConfig(grain_sizes = [0.15e-3, 0.30e-3], nlayers = 3, layer_thickness = 0.1,
                             porosity = 0.4, initial_fractions = [0.5, 0.5])
    mk(nt) = configure(
        initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [0.15e-3, 0.30e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.5, 0.5])),
        forcing = Forcing(time = collect(range(0.0, (nt - 1) * 3600.0; length = nt)), tp = fill(8.0, nt), hrms = fill(1.0, nt), swl = fill(0.0, nt)),
        bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = 0.25e-3)), mode = :extended
    )
    cfg = mk(2)
    @test cfg.user.bed.seaward_sediment === :open
    pc = ProvenanceConfig(["offshore", "nearshore"], [j <= 10 ? 1 : 2 for j in 1:cfg.grid.nn])
    st = initialize_state(cfg); prov = init_provenance(pc, st, cfg); jm = st.jmax[1]
    before = st.bed_mass[1:jm, 1, :]
    fill!(st.pickup_fractions, 0.0); st.pickup_fractions[15, 1] = -2.0; st.bed_mass[15, 1, 1] += 2.0
    b0 = copy(prov.bed_mass_src)
    step_provenance!(prov, pc, before, st, cfg, 1)
    @test prov.bed_mass_src[15, 1, :] .- b0[15, 1, :] ≈ [2.0, 0.0]
    @test prov.bed_mass_src[1:14, :, :] == b0[1:14, :, :]
    @test prov.imported_src[1, :] ≈ [2.0, 0.0] && all(iszero, prov.exported_src)
    nt = 5; cfg = mk(nt)
    st = initialize_state(cfg); prov = init_provenance(pc, st, cfg)
    for it in 1:nt-1; CSHORE.step_bc_window!(st, cfg, it; prov_state = prov, prov_cfg = pc); end
    mpm = (1 - mf.porosity) * CSHORE.sediment(cfg.user).sg * 1000.0
    @test st.sed_export_seaward > 0.1
    @test sum(prov.exported_src) - sum(prov.imported_src) ≈ st.sed_export_seaward * mpm rtol = 1e-10
end

@testset "provenance: aeolian transport and creep are routed" begin
    comp = BedComposition(grain_sizes = [2e-4, 4e-4], fractions = [0.5, 0.5])
    mpm = 2650.0 * 0.6
    share(ps, js, s) = sum(ps.bed_mass_src[j, k, s] for j in js, k in 1:2) / sum(ps.bed_mass_src[j, k, q] for j in js, k in 1:2, q in 1:2)
    ledger_gap(ps, st, n) = abs(sum(ps.bed_mass_src[1:n, :, :]) + sum(ps.bed_mass_src_sub[1:n, :, :]) - sum(st.bed_mass[1:n, :, :]))

    x = collect(0.0:2.0:240.0)
    z = [xi <= 120 ? -3.0 + 3.0 * xi / 120 : xi <= 180 ? 0.04 * (xi - 120) : xi <= 190 ? 2.4 + 0.2 * (xi - 180) : 4.4 for xi in x]
    nw = 4; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
    cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 2.0, dx_fine = 0.0, hardbottom_z = -20.0, composition = comp),
                    forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(6.0, nw), swl = zeros(nw),
                                      wind = WindForcing(time = t, w10 = fill(16.0, nw), wangle = zeros(nw))),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)),
                    aeolian = Aeolian(), vegetation = Vegetation(cover = DensityVegetation(vegrho = [xi >= 190 ? 0.8 : 0.0 for xi in x])),
                    mode = :extended)
    st = initialize_state(cfg); n = st.jmax[1]
    pc = ProvenanceConfig(["beach", "dune"], [st.xb[j] < 175 ? 1 : 2 for j in 1:n])
    ps = init_provenance(pc, st, cfg)
    for it in 1:nw - 1; CSHORE.step_bc_window!(st, cfg, it; prov_state = ps, prov_cfg = pc); end
    dz = st.zb[1:n, 1] .- st.zb0[1:n, 1]
    dep = [j for j in 1:n if dz[j] > 0.002 && pc.source_mask[j] == 2]
    @test !isempty(dep)
    @test share(ps, dep, 1) > 0.05
    @test st.line_budget[4, 1] > 0.0
    @test sum(ps.exported_src) ≈ st.line_budget[4, 1] * mpm rtol = 1e-9
    @test ledger_gap(ps, st, n) < 1e-9 * sum(st.bed_mass[1:n, :, :])

    x = collect(0.0:1.0:80.0); z = [xi <= 30 ? -2.0 + 0.1 * xi : xi <= 40 ? 1.0 + 0.4 * (xi - 30) : 5.0 for xi in x]
    nw = 3; t = collect(0.0:3600.0:(nw - 1) * 3600.0)
    cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = 0.0, hardbottom_z = -20.0, composition = comp),
                    forcing = Forcing(time = t, hrms = fill(0.2, nw), tp = fill(6.0, nw), swl = zeros(nw)),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4),
                              slopes = SlopeRelaxationConfig(creep = DiffusionConfig(D_base = 20.0))),
                    mode = :extended)
    st = initialize_state(cfg); n = st.jmax[1]
    pc = ProvenanceConfig(["low", "high"], [st.zb[j, 1] < 3.0 ? 1 : 2 for j in 1:n])
    ps = init_provenance(pc, st, cfg)
    for it in 1:nw - 1; CSHORE.step_bc_window!(st, cfg, it; prov_state = ps, prov_cfg = pc); end
    dz = st.zb[1:n, 1] .- st.zb0[1:n, 1]
    gain = [j for j in 1:n if dz[j] > 0.005 && pc.source_mask[j] == 1]
    @test !isempty(gain)
    @test share(ps, gain, 2) > 0.2
    @test ledger_gap(ps, st, n) < 1e-9 * sum(st.bed_mass[1:n, :, :])

    st = initialize_state(cfg); ps = init_provenance(pc, st, cfg)
    jm = st.jmax[1]; pk = zeros(jm, 2); m = 0.5
    pk[jm - 2, 1] = m; st.bed_mass[jm - 2, 1, 1] -= m
    step_provenance!(ps, pc, zeros(0, 0), st, cfg, 1; pickup = pk, outlet = :landward)
    @test ps.exported_src[1, :] ≈ [0.0, m * st.dxc[jm - 2]]
    @test all(iszero, ps.imported_src)
end
