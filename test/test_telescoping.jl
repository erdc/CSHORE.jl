# Tests for non-uniform (telescoping) cross-shore grid support.
@testset "Telescoping grid" begin
    @testset "generate_grid_nodes" begin
        # Uniform: identical to legacy x0 + (j-1)*dx arithmetic (bit-exact)
        gu = GridConfig(dx=5.0)
        xu = CSHORE.generate_grid_nodes(gu, 0.0, 303.0)
        @test length(xu) == 61
        @test xu == Float64[0.0 + (j - 1) * 5.0 for j in 1:61]
        @test !CSHORE.is_telescoping(gu)

        # Telescoping: dx_fine inside window, dx outside, monotone spacing ramp
        gt = GridConfig(dx=5.0, dx_fine=1.0, refine_x0=100.0, refine_x1=150.0,
                        transition_length=20.0)
        @test CSHORE.is_telescoping(gt)
        xt = CSHORE.generate_grid_nodes(gt, 0.0, 300.0)
        d = diff(xt)
        @test issorted(xt)
        @test minimum(d) ≥ 1.0 - 1e-12
        @test maximum(d) ≤ 5.0 + 1e-12
        # All faces fully inside the window are dx_fine
        infine = [d[j] for j in 1:length(d) if xt[j] ≥ 100.0 && xt[j+1] ≤ 150.0]
        @test all(isapprox.(infine, 1.0; atol=1e-9))
        # Faces well outside window ± transition are coarse
        incoarse = [d[j] for j in 1:length(d) if xt[j+1] ≤ 70.0 || xt[j] ≥ 180.0]
        @test all(isapprox.(incoarse, 5.0; atol=1e-9))
        @test xt[end] ≤ 300.0
    end

    @testset "state dxf/dxc fill" begin
        x = collect(0.0:10.0:400.0)
        z = @. -6.0 + 0.02 * x
        # Uniform: dxf/dxc are the exact scalar dx everywhere
        cfg_u = build_config(dx=5.0, bathymetry_x=x, bathymetry_z=z,
                             timebc=[0.0, 3600.0], hrmsbc=[0.5, 0.5],
                             tpbc=[6.0, 6.0], swlbc=[0.0, 0.0])
        st_u = initialize_state(cfg_u)
        CSHORE.apply_initial_bathymetry!(st_u, cfg_u)
        @test all(st_u.dxf .== 5.0)
        @test all(st_u.dxc .== 5.0)

        # Telescoping: dxf from node coordinates; dxc consistent
        cfg_t = build_config(dx=5.0, dx_fine=1.0, refine_x0=150.0,
                             refine_x1=250.0, transition_length=25.0,
                             bathymetry_x=x, bathymetry_z=z,
                             timebc=[0.0, 3600.0], hrmsbc=[0.5, 0.5],
                             tpbc=[6.0, 6.0], swlbc=[0.0, 0.0])
        st_t = initialize_state(cfg_t)
        CSHORE.apply_initial_bathymetry!(st_t, cfg_t)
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
        # Bathymetry is resampled onto the nodes (linear profile → exact)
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
        # dx_fine must be < dx
        @test_throws ArgumentError build_config(; dx=5.0, dx_fine=6.0,
            refine_x0=100.0, refine_x1=200.0, common...) |> CSHORE.validate
        # window must be finite and ordered
        @test_throws ArgumentError build_config(; dx=5.0, dx_fine=1.0,
            common...) |> CSHORE.validate
        @test_throws ArgumentError build_config(; dx=5.0, dx_fine=1.0,
            refine_x0=200.0, refine_x1=100.0, common...) |> CSHORE.validate
        # aeolian module is guarded
        @test_throws ArgumentError build_config(; dx=5.0, dx_fine=1.0,
            refine_x0=100.0, refine_x1=200.0,
            aeolian=AeolianConfig(vegetation=ContourVegetation()),
            common...) |> CSHORE.validate
    end

    @testset "telescoped run vs uniform-fine run (fixed bed)" begin
        # Planar beach, fixed bed (iprofl=0): wave field on the telescoped
        # grid should track the uniform fine-grid solution closely.
        x = collect(0.0:10.0:500.0)
        z = @. -8.0 + 0.016 * x
        bc = (timebc=[0.0, 3600.0], hrmsbc=[1.0, 1.0], tpbc=[8.0, 8.0],
              swlbc=[0.0, 0.0])
        cfg_f = build_config(; dx=1.0, bathymetry_x=x, bathymetry_z=z,
                             options=OptionFlags(iprofl=0), bc...)
        st_f = run_simulation!(cfg_f)
        cfg_t = build_config(; dx=5.0, dx_fine=1.0, refine_x0=300.0,
                             refine_x1=450.0, transition_length=30.0,
                             bathymetry_x=x, bathymetry_z=z,
                             options=OptionFlags(iprofl=0), bc...)
        st_t = run_simulation!(cfg_t)
        # Compare hrms in the refined window on the fine grid's nodes
        jm_f = st_f.jmax[1]; jm_t = st_t.jmax[1]
        for xq in 310.0:10.0:420.0
            h_f = CSHORE.interp1(st_f.xb[1:jm_f], st_f.hrms[1:jm_f], xq)
            h_t = CSHORE.interp1(st_t.xb[1:jm_t], st_t.hrms[1:jm_t], xq)
            @test isapprox(h_t, h_f; atol=0.08)  # < 8 cm on ~1 m Hrms
        end
    end
end
