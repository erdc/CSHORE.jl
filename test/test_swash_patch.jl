# Tests for the dynamic nested swash patch (SwashPatchConfig).
@testset "Swash patch" begin
    # Shared synthetic bluff profile: -6 m offshore ramp → steep face → +9 m top
    bluff_x = collect(0.0:2.0:400.0)
    bluff_z = [xi < 300 ? -6.0 + 0.02 * xi :
               (xi < 320 ? 0.45 * (xi - 300) : 9.0) for xi in bluff_x]
    function bluff_config(spc; nwin=3, dx=2.0)
        build_config(dx=dx, bathymetry_x=bluff_x, bathymetry_z=bluff_z,
            timebc=collect(0.0:3600.0:nwin * 3600.0),
            hrmsbc=fill(1.0, nwin + 1), tpbc=fill(8.0, nwin + 1),
            swlbc=fill(0.5, nwin + 1),
            options=OptionFlags(iprofl=1, iover=1, ilab=0),
            swash_patch=spc)
    end

    @testset "config + validation guards" begin
        spc = SwashPatchConfig()
        @test spc.refine_factor == 10
        @test spc.n_before == 20
        @test spc.n_after == 10

        # Default nothing: config builds and carries no patch
        cfg = bluff_config(nothing)
        @test cfg.swash_patch === nothing

        # Attached patch survives build_config
        cfg = bluff_config(SwashPatchConfig(refine_factor=4, n_before=8, n_after=5))
        @test cfg.swash_patch !== nothing
        @test cfg.swash_patch.refine_factor == 4

        # Out-of-scope flags are rejected
        bad = build_config(dx=2.0, bathymetry_x=bluff_x, bathymetry_z=bluff_z,
            timebc=[0.0, 3600.0], hrmsbc=[1.0, 1.0], tpbc=[8.0, 8.0],
            swlbc=[0.5, 0.5],
            options=OptionFlags(iprofl=1, iover=1, ilab=0, iangle=1),
            swash_patch=SwashPatchConfig())
        @test_throws ArgumentError CSHORE.validate(bad)
        # invalid parameter ranges
        @test_throws ArgumentError CSHORE.validate(
            bluff_config(SwashPatchConfig(refine_factor=0)))
        @test_throws ArgumentError CSHORE.validate(
            bluff_config(SwashPatchConfig(n_before=6)))
    end

    @testset "TOML [swash_patch] section" begin
        dir = mktempdir()
        open(joinpath(dir, "bathy.csv"), "w") do io
            println(io, "x,z")
            for (xi, zi) in zip(bluff_x, bluff_z)
                println(io, "$xi,$zi")
            end
        end
        open(joinpath(dir, "waves.csv"), "w") do io
            println(io, "time,hrms,tp,swl")
            for t in 0.0:3600.0:7200.0
                println(io, "$t,1.0,8.0,0.5")
            end
        end
        open(joinpath(dir, "case.cshore"), "w") do io
            print(io, """
            [grid]
            dx = 2.0
            [bathymetry]
            file = "bathy.csv"
            [boundary]
            bc_file = "waves.csv"
            [options]
            iprofl = 1
            iover = 1
            [swash_patch]
            refine_factor = 6
            n_before = 12
            n_after = 7
            """)
        end
        cfg = read_cshorejl(joinpath(dir, "case.cshore"))
        @test cfg.swash_patch !== nothing
        @test cfg.swash_patch.refine_factor == 6
        @test cfg.swash_patch.n_before == 12
        @test cfg.swash_patch.n_after == 7

        # active = false disables the section
        open(joinpath(dir, "case_off.cshore"), "w") do io
            print(io, """
            [grid]
            dx = 2.0
            [bathymetry]
            file = "bathy.csv"
            [boundary]
            bc_file = "waves.csv"
            [options]
            iprofl = 1
            [swash_patch]
            active = false
            refine_factor = 6
            """)
        end
        @test read_cshorejl(joinpath(dir, "case_off.cshore")).swash_patch === nothing
    end

    @testset "patch construction geometry" begin
        R = 5
        cfg = bluff_config(SwashPatchConfig(refine_factor=R, n_before=10, n_after=6);
                           nwin=1)
        st = run_simulation!(cfg)
        ws = st.swash_patch_ws
        @test ws isa CSHORE.SwashPatchWorkspace
        @test ws.n_applied > 0

        ps, pc = ws.state, ws.config
        # Patch config: telescoping-flagged, no recursion, coarse-only
        # submodules stripped
        @test CSHORE.is_telescoping(pc.grid)
        @test pc.swash_patch === nothing
        @test pc.thermal === nothing && pc.diffusion === nothing &&
              pc.aeolian === nothing
        # Same physics sub-configs shared with the parent
        @test pc.sediment === cfg.sediment
        @test pc.boundary === cfg.boundary

        # Fine grid: node 1 and the last node coincide with coarse nodes;
        # every coarse face is subdivided into R equal parts
        n_fine = ps.jmax[1]
        @test (n_fine - 1) % R == 0
        n_span = (n_fine - 1) ÷ R           # coarse cells spanned
        j0 = findfirst(j -> st.xb[j] ≈ ps.xb[1], 1:st.jmax[1])
        @test j0 !== nothing
        @test ps.xb[n_fine] ≈ st.xb[j0 + n_span]
        for j in 0:(n_span - 1)             # each coarse face
            dxj = st.dxf[j0 + j] / R
            for m in 1:R
                i = j * R + m
                @test ps.dxf[i] ≈ dxj
                @test ps.xb[i + 1] - ps.xb[i] ≈ dxj
            end
            # subdivision endpoints hit the coarse nodes exactly
            @test ps.xb[j * R + 1] ≈ st.xb[j0 + j]
        end
        # Fine bed is a linear interpolant within each coarse face. (The
        # patch bed is a snapshot from the last sub-step BEFORE the final
        # Exner update, so we test the linearity property rather than
        # comparing against the post-run coarse zb.)
        for j in 0:(n_span - 1), m in 1:(R - 1)
            ia = j * R + 1            # face's seaward fine node (coarse node)
            ib = ia + R               # face's landward fine node (coarse node)
            i = ia + m
            t = m / R
            zexp = ps.zb[ia, 1] + t * (ps.zb[ib, 1] - ps.zb[ia, 1])
            @test ps.zb[i, 1] ≈ zexp atol=1e-9
        end
    end

    @testset "conservative aggregation" begin
        # Fabricated 3-coarse-cell patch, refine 4, non-uniform pickup
        R = 4
        j0, j1 = 3, 6                       # coarse nodes 3..6 (cells 4,5 restricted)
        xc = collect(0.0:5.0:50.0)          # coarse nodes, dx=5
        dxfc = fill(5.0, length(xc))
        dxcc = fill(5.0, length(xc))
        n_fine = (j1 - j0) * R + 1
        xf = [xc[j0] + (i - 1) * 5.0 / R for i in 1:n_fine]
        nf = 2

        # (a) constant pickup → every interior row equals the constant
        pf = fill(0.0, n_fine, nf)
        pf[:, 1] .= 3.5
        pf[:, 2] .= -1.25
        agg = zeros(j1 - j0 + 2, nf)
        CSHORE._aggregate_patch_pickup!(agg, xf, pf, n_fine, xc, dxfc, dxcc,
                                        j0, j1, nf)
        for row in 1:(j1 - 1 - j0)
            @test agg[row, 1] ≈ 3.5 atol=1e-12
            @test agg[row, 2] ≈ -1.25 atol=1e-12
        end

        # (b) conservation: Σ_row agg·dxc == Σ_i pickup_fine·overlap for a
        # random field, computed independently against the coarse window
        pf = randn(n_fine, nf)
        fill!(agg, 0.0)
        CSHORE._aggregate_patch_pickup!(agg, xf, pf, n_fine, xc, dxfc, dxcc,
                                        j0, j1, nf)
        wl = xc[j0 + 1] - 0.5 * dxfc[j0]       # coarse window left edge
        wr = xc[j1 - 1] + 0.5 * dxfc[j1 - 1]   # coarse window right edge
        for k in 1:nf
            expected = 0.0
            for i in 1:n_fine
                el = i == 1 ? xf[1] : 0.5 * (xf[i - 1] + xf[i])
                er = i == n_fine ? xf[n_fine] : 0.5 * (xf[i] + xf[i + 1])
                ov = min(er, wr) - max(el, wl)
                ov > 0 && (expected += ov * pf[i, k])
            end
            got = sum(agg[row, k] * dxcc[j0 + row] for row in 1:(j1 - 1 - j0))
            @test got ≈ expected rtol=1e-12
        end

        # (c) refine_factor=1 (fine == coarse nodes): interior rows are the
        # identity restriction
        n1 = j1 - j0 + 1
        xf1 = xc[j0:j1]
        pf1 = randn(n1, nf)
        fill!(agg, 0.0)
        CSHORE._aggregate_patch_pickup!(agg, xf1, pf1, n1, xc, dxfc, dxcc,
                                        j0, j1, nf)
        for (row, j) in enumerate((j0 + 1):(j1 - 1))
            for k in 1:nf
                @test agg[row, k] ≈ pf1[j - j0 + 1, k] rtol=1e-12
            end
        end
    end

    @testset "refine_factor=1 consistency" begin
        # Patch with refine_factor=1 must reproduce the patch-off run to
        # near round-off in the final bed (the patch recomputes the same
        # physics on the same nodes; only BC-transfer and edge-blend
        # rounding differ).
        s_off = run_simulation!(bluff_config(nothing; nwin=3))
        s_r1  = run_simulation!(bluff_config(
            SwashPatchConfig(refine_factor=1, n_before=10, n_after=6); nwin=3))
        jm = s_off.jmax[1]
        dz = maximum(abs.(s_off.zb[1:jm, 1] .- s_r1.zb[1:jm, 1]))
        @test dz < 1e-3           # < 1 mm after 3 h of storm forcing
        # and the run genuinely used the patch
        @test s_r1.swash_patch_ws.n_applied > 0
    end

    @testset "default-off leaves state untouched" begin
        st = run_simulation!(bluff_config(nothing; nwin=1))
        @test st.swash_patch_ws === nothing
        @test st.jdecay_override == 0
    end
end
