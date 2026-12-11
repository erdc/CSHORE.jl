using Test
using Logging
using CSHORE
import NCDatasets
using CSHORE: lwave_dispersion, trapz_integrate, smooth_tridiagonal!,
              extrapolate_boundary!, interp1, time_series_interp, erfcc,
              fall_velocity, critical_shields, hiding_multiplier,
              GRAV, PI2, SQR8,
              nfractions, validate, initialize_state, apply_initial_bathymetry!,
              dbreak!, friction_coefficients, longshore_vstgby,
              compute_derived_constants!, compute_bed_slope!,
              transform_waves!, run_simulation!, WaveParams,
              sedtra!, compute_timestep!, update_bed_composition!,
              CSHORE.OptionFlags, MultifractionConfig, VegetationInput, surface_d50,
              veg_dissipation!, apply_veg_friction!,
              DiffusionConfig, apply_hillslope_diffusion!,
              ProvenanceConfig, ProvenanceState,
              init_provenance, step_provenance!, provenance_fractions

CSHORE.DEFAULT_FACE_BAND[] = false

@testset "CSHORE.jl" begin

    @testset "unified smoothing-length convention" begin
        @test CSHORE.smoothing_passes(0.0, 5.0, 7) == 7
        @test CSHORE.smoothing_passes(-1.0, 5.0, 3) == 3
        @test CSHORE.smoothing_passes(5.0, 5.0, 99) == 2
        @test CSHORE.smoothing_passes(10.0, 5.0, 99) == 8
        @test CSHORE.smoothing_passes(1.0, 5.0, 99) == 1
        mf = MultifractionConfig(grain_sizes=[2e-4],
                                 composition_smoothing_length=7.5)
        @test mf.composition_smoothing_length == 7.5
    end


    @testset "utilities" begin
        @testset "trapz_integrate" begin
            x = range(0, π; length=1001)
            dx = step(x)
            y = sin.(x)
            @test trapz_integrate(collect(y), float(dx)) ≈ 2.0 atol=1e-5

            @test trapz_integrate(fill(3.0, 11), 1.0) ≈ 30.0

            @test trapz_integrate(Float64[], 1.0) == 0.0
            @test trapz_integrate([5.0], 1.0) == 0.0
        end

        @testset "smooth_tridiagonal!" begin
            v = Float64[1, 10, 1, 10, 1, 10, 1]
            v0 = copy(v)
            smooth_tridiagonal!(v, 1)
            @test v[1] == v0[1]
            @test v[end] == v0[end]
            v2 = copy(v0)
            smooth_tridiagonal!(v2, 1)
            @test v2[3] ≈ 0.25 * (v0[2] + 2*v0[3] + v0[4])
            v3 = copy(v0)
            smooth_tridiagonal!(v3, 0)
            @test v3 == v0
        end

        @testset "extrapolate_boundary!" begin
            v = [0.0, 2.0, 4.0, 6.0, 0.0]
            extrapolate_boundary!(v)
            @test v[1] ≈ 2*2.0 - 4.0
            @test v[end] ≈ 2*6.0 - 4.0
        end

        @testset "interp1" begin
            x = [0.0, 1.0, 3.0, 4.0]
            y = [0.0, 2.0, 6.0, 4.0]
            @test interp1(x, y, 0.0) == 0.0
            @test interp1(x, y, 4.0) == 4.0
            @test interp1(x, y, 2.0) ≈ 4.0
            @test interp1(x, y, 3.5) ≈ 5.0
            @test interp1(x, y, -1.0) == 0.0
            @test interp1(x, y, 10.0) == 4.0
        end

        @testset "time_series_interp" begin
            t = [0.0, 10.0, 20.0, 30.0]
            v = [1.0, 2.0, 3.0, 4.0]
            @test time_series_interp(t, v, 5.0) == 1.0
            @test time_series_interp(t, v, 15.0) == 2.0
            @test time_series_interp(t, v, 10.0) == 2.0
            @test time_series_interp(t, v, -1.0) == 1.0
            @test time_series_interp(t, v, 100.0) == 4.0
        end

        @testset "erfcc delegation" begin
            @test erfcc(0.0) == 1.0
            @test erfcc(1e10) ≈ 0.0 atol=1e-12
        end
    end

    @testset "lwave_dispersion" begin
        tp = 8.0
        ω = PI2 / tp
        wkpo = ω^2 / GRAV
        h_deep = 100.0
        d = lwave_dispersion(h_deep, wkpo, tp)
        @test d.wkp ≈ wkpo rtol=1e-4
        @test d.wn ≈ 0.5 rtol=1e-3
        @test d.cp ≈ GRAV / ω rtol=1e-4

        h_shallow = 0.05
        tp2 = 10.0
        ω2 = PI2 / tp2
        wkpo2 = ω2^2 / GRAV
        d2 = lwave_dispersion(h_shallow, wkpo2, tp2)
        expected_k = ω2 / sqrt(GRAV * h_shallow)
        @test d2.wkp ≈ expected_k rtol=5e-3
        @test d2.wn ≈ 1.0 rtol=5e-3
        @test d2.cp ≈ sqrt(GRAV * h_shallow) rtol=5e-3

        h_int = 5.0
        d3 = lwave_dispersion(h_int, wkpo, tp)
        lhs = ω^2
        rhs = GRAV * d3.wkp * tanh(d3.wkp * h_int)
        @test lhs ≈ rhs rtol=1e-6

        d4 = lwave_dispersion(h_int, wkpo, tp; x0=d3.x)
        @test d4.wkp ≈ d3.wkp rtol=1e-12
    end

    @testset "fractions helpers" begin
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = collect(0.0:1.0:10.0), z = fill(-1.0, 11), composition = BedComposition(grain_sizes = [0.15e-3, 0.25e-3, 0.5e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.3, 0.5, 0.2])),
            forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [1.0, 1.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026), transport = TransportOptions(size_dependent_shields = true)), mode = :extended
        )

        ws_fine   = fall_velocity(0.15e-3, cfg)
        ws_medium = fall_velocity(0.25e-3, cfg)
        ws_coarse = fall_velocity(0.5e-3, cfg)
        @test ws_fine < ws_medium < ws_coarse
        @test ws_fine > 0
        @test ws_coarse < 0.5

        θ_fine   = critical_shields(0.15e-3, cfg)
        θ_coarse = critical_shields(2.0e-3, cfg)
        @test 0.01 < θ_fine < 0.1
        @test θ_coarse < θ_fine
        @test θ_coarse > 0.03
        @test θ_coarse < 0.1

        @test hiding_multiplier(:egiazaroff, 0.3e-3, θ_fine, 0.3e-3, 0.3e-3, 1.0) ≈ 1.0
    end

    @testset "state initialization + bed_mass" begin
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = collect(0.0:1.0:20.0), z = range(-5.0, 2.0; length=21) |> collect, composition = BedComposition(grain_sizes = [0.2e-3, 0.4e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.6, 0.4])),
            forcing = Forcing(time = [0.0, 3600.0], tp = [6.0, 6.0], hrms = [0.8, 0.8], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )

        state = initialize_state(cfg)
        @test state.jmax[1] == 21
        @test state.zb[1, 1] ≈ -5.0 atol=1e-12
        @test state.zb[21, 1] ≈ 2.0 atol=1e-12
        @test size(state.bed_mass) == (cfg.grid.nn, 3, 2)
        j = 5
        @test state.bed_mass[j, 1, 1] > 0
        @test state.bed_mass[j, 1, 2] > 0
        total = state.bed_mass[j, 1, 1] + state.bed_mass[j, 1, 2]
        @test state.bed_mass[j, 1, 1] / total ≈ 0.6 atol=1e-12

        @test all(state.ws_fractions .> 0)
        @test all(state.theta_cr_fractions .> 0)

        @test state.bed_mass[100, 1, 1] == 0.0
    end

    @testset "friction_coefficients (GBXAGF)" begin
        gbx0, gf0 = friction_coefficients(1.0, 0.0, 0.0, 0.0, 0)
        @test gbx0 ≈ 0.0 atol=1e-12
        @test gf0 ≈ 2 * sqrt(2/π) rtol=1e-12

        for u in (0.3, 1.2, 2.5)
            gxp, gfp = friction_coefficients(1.0, u,  0.0, 0.0, 0)
            gxm, gfm = friction_coefficients(1.0, -u, 0.0, 0.0, 0)
            @test gxp ≈ -gxm rtol=1e-12
            @test gfp ≈  gfm rtol=1e-12
        end
    end

    @testset "longshore_vstgby (VSTGBY)" begin
        @test longshore_vstgby(1.0, 0.0, 0.0, 0.0) == 0.0
        v_pos = longshore_vstgby(1.0, 0.0, 0.2, 0.1)
        v_neg = longshore_vstgby(1.0, 0.0, 0.2, -0.1)
        @test v_pos ≥ 0
        @test v_neg ≤ 0
    end

    @testset "DBREAK" begin
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = collect(0.0:1.0:50.0), z = range(-5.0, 1.0; length=51) |> collect),
            forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [1.5, 1.5], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        st = initialize_state(cfg)
        compute_bed_slope!(st, cfg, 1)

        st.wkp = 0.1
        st.ctheta[5] = 1.0
        wd = 20.0
        dbreak!(st, cfg, 5, 1, 0.5, wd, 8.0)
        @test st.qbreak[5] ≥ 0.0
        @test st.qbreak[5] < 0.1
        @test st.dbsta[5]  ≥ 0.0

        γ = cfg.user.hydro.breaking.gamma
        hm = 0.88 / st.wkp * tanh(γ * st.wkp * wd / 0.88)
        dbreak!(st, cfg, 6, 1, 1.5 * hm, wd, 8.0)
        @test st.qbreak[6] == 1.0
        @test st.dbsta[6]  > st.dbsta[5]
    end

    @testset "gamma_method = :steepness_sr" begin
        cfg_sr = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = collect(0.0:1.0:50.0), z = range(-5.0, 1.0; length=51) |> collect),
            forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [1.5, 1.5], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)),
            hydro = Hydrodynamics(breaking = Breaking(method = :steepness_sr, sr_slope = 3.9)), mode = :extended
        )
        @test cfg_sr.user.hydro.breaking.method === :steepness_sr
        @test cfg_sr.user.hydro.breaking.sr_slope == 3.9

        st_sr = initialize_state(cfg_sr)
        compute_bed_slope!(st_sr, cfg_sr, 1)
        st_sr.wkp = 0.4
        st_sr.ctheta[5] = 1.0
        wd = 5.0; whrms = 0.7
        dbreak!(st_sr, cfg_sr, 5, 1, whrms, wd, 8.0)
        Hs_over_L = sqrt(2.0) * whrms * st_sr.wkp / (2π)
        γ_expected = clamp(3.9 * sqrt(Hs_over_L), cfg_sr.user.hydro.breaking.min, cfg_sr.user.hydro.breaking.max)
        hm_expected = 0.88 / st_sr.wkp * tanh(γ_expected * st_sr.wkp * wd / 0.88)
        @test 0.0 < st_sr.qbreak[5] < 1.0
        @test st_sr.dbsta[5] > 0.0
        cfg_const = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = collect(0.0:1.0:50.0), z = range(-5.0, 1.0; length=51) |> collect),
            forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [1.5, 1.5], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)),
            hydro = Hydrodynamics(breaking = Breaking(gamma = γ_expected, method = :constant)), mode = :extended
        )
        st_c = initialize_state(cfg_const)
        compute_bed_slope!(st_c, cfg_const, 1)
        st_c.wkp = 0.4; st_c.ctheta[5] = 1.0
        dbreak!(st_c, cfg_const, 5, 1, whrms, wd, 8.0)
        @test isapprox(st_sr.qbreak[5], st_c.qbreak[5]; atol=1e-6)
    end

    @testset "PARAM (compute_derived_constants!)" begin
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = collect(0.0:1.0:20.0), z = range(-3.0, 1.0; length=21) |> collect),
            forcing = Forcing(time = [0.0, 3600.0], tp = [10.0, 10.0], hrms = [1.0, 1.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(wf = 0.026)), mode = :extended
        )
        st = initialize_state(cfg)
        dc = compute_derived_constants!(st, cfg)
        @test dc.wkpo ≈ (PI2 / 10.0)^2 / GRAV rtol=1e-12
        @test dc.sqrg1_pi ≈ sqrt(2/π) rtol=1e-12
        @test st.rbzero == 0.1
    end

    @testset "end-to-end: fixed-bed planar beach" begin
        x = collect(0.0:1.0:500.0)
        z = range(-5.0, 2.0; length=length(x)) |> collect
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = z),
            forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [1.0, 1.0], swl = [0.0, 0.0]),
            bed = Bed(sediment = SedimentConfig(wf = 0.026), friction = 0.002), mode = :extended
        )
        st = run_simulation!(cfg)

        jr = st.jr
        @test jr > 10
        @test jr ≤ st.jmax[1]

        @test st.hrms[1] ≈ 1.0 atol=1e-12

        hrms_vals = @view st.hrms[1:jr]
        @test all(h -> isfinite(h) && h ≥ 0, hrms_vals)
        @test maximum(hrms_vals) < 5.0

        h_vals = @view st.h[1:jr]
        @test all(h -> isfinite(h) && h > 0, h_vals)

        @test st.wsetup[1] < 0.05
        @test any(st.wsetup[2:jr] .> st.wsetup[1])

        bslope_vals = st.bslope[1:st.jmax[1], 1]
        @test count(<=(0), bslope_vals) < 5
        @test sum(bslope_vals) / length(bslope_vals) > 0.01

        @test st.hrms[1]  ≈ 1.00 atol=1e-6
        @test maximum(st.hrms[1:jr]) ≈ 1.052 atol=0.02
        @test st.hrms[jr] < 0.1
        @test st.wsetup[jr] > 0.1
        @test st.wsetup[jr] < 0.3
        @test minimum(st.umean[1:jr]) < 0
        @test maximum(st.qbreak[1:jr]) ≈ 1.0 atol=1e-6
    end

    @testset "make_sediment derived constants" begin
        sed = SedimentConfig(d50=0.3e-3, sg=2.65, sporo1=0.6, shield=0.05, blp=2e-3)
        @test sed.d50 == 0.3e-3
        @test sed.sg == 2.65
        @test sed.sporo1 == 0.6
        @test sed.gsgm1 ≈ 9.81 * 1.65 rtol=1e-12
        @test sed.gsd50s ≈ 9.81 * 1.65 * 0.3e-3 * 0.05 rtol=1e-12
        @test sed.bld ≈ 2e-3 / (9.81 * 1.65) rtol=1e-12
        @test sed.wf > 0
        @test sed.wf < 0.1
    end

    @testset "SEDTRA single-grain wet zone" begin
        x = collect(0.0:1.0:500.0)
        z = range(-5.0, 2.0; length=length(x)) |> collect
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = z),
            forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [1.0, 1.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        st = run_simulation!(cfg)
        sedtra!(st, cfg, 1)
        jr = st.jr

        @test any(st.qbx[1:jr, 1] .!= 0.0)
        @test any(st.qsx[1:jr, 1] .!= 0.0)

        @test all(0 .≤ st.pb[1:jr, 1] .≤ 1)
        @test all(0 .≤ st.ps[1:jr, 1] .≤ 1)

        @test all(st.ps[1:jr, 1] .≤ st.pb[1:jr, 1] .+ 1e-12)

        @test all(st.gslope[1:st.jmax[1]] .!= 0.0)
        @test all(st.aslope[1:st.jmax[1]] .> 0)

        @test minimum(st.qsx[1:jr, 1]) < 0

        @test st.q_total[jr ÷ 2] != 0.0
    end

    @testset "compute_timestep! + update_bed_composition! single sub-step" begin
        x = collect(0.0:1.0:500.0)
        z = range(-5.0, 2.0; length=length(x)) |> collect
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = z),
            forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [1.0, 1.0], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        st = run_simulation!(cfg)
        sedtra!(st, cfg, 1)
        st.time = 0.0
        st.supply_factor_applied = true
        result = compute_timestep!(st, cfg, 1, 3600.0)
        @test result.delt > 0
        @test result.delt ≤ 3600.0

        @test st.supply_factor_applied == false

        update_bed_composition!(st, cfg, 1, result.delt)
        jmax = st.jmax[1]
        @test isfinite(st.delzb[100, 1])
        @test isfinite(st.delzb[300, 1])
        @test minimum(st.bed_mass[1:jmax, :, :]) > -1e-6
        ρs = CSHORE.sediment(cfg.user).sg * 1000.0
        one_minus_n = 1 - CSHORE.multifraction(cfg.user).porosity
        m_target = CSHORE.multifraction(cfg.user).layer_thickness * ρs * one_minus_n
        for j in [10, 100, 300]
            m_active = sum(st.bed_mass[j, 1, :])
            @test m_active ≤ m_target + 1e-6
        end
    end

    @testset "end-to-end: morphodynamic 1-day run (iprofl=1)" begin
        x = collect(0.0:1.0:500.0)
        z0 = range(-5.0, 2.0; length=length(x)) |> collect
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = collect(range(0.0, 86400.0; length=25)), tp = fill(8.0, 25), hrms = fill(1.0, 25), swl = fill(0.0, 25)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]
        dzb = st.zb[1:jmax, 1] .- z0[1:jmax]

        @test st.zb[1, 1] ≈ z0[1] atol=1e-6
        @test abs(sum((st.zb[1:jmax, 1] .- z0[1:jmax]) .* st.dxc[1:jmax]) + st.sed_export_seaward) < 1e-9

        @test maximum(abs, dzb) > 0
        @test maximum(abs, dzb) < 1.0
        @test all(isfinite, st.zb[1:jmax, 1])

        j_max_ac = argmax(dzb)
        @test 200 ≤ x[j_max_ac] ≤ 400
    end

    @testset "supply factor guard" begin
        x = collect(0.0:1.0:100.0)
        z = range(-3.0, 1.0; length=length(x)) |> collect
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = z),
            forcing = Forcing(time = [0.0, 3600.0], tp = [8.0, 8.0], hrms = [0.5, 0.5], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        st = run_simulation!(cfg)
        sedtra!(st, cfg, 1)
        st.supply_factor_applied = false
        err = try
            compute_timestep!(st, cfg, 1, 3600.0)
            nothing
        catch e
            e
        end
        @test err isa ErrorException
        @test occursin("supply factor was not applied", err.msg)

        st.supply_factor_applied = true
        compute_timestep!(st, cfg, 1, 3600.0)
        @test st.supply_factor_applied == false
    end

    @testset "multifraction end-to-end (3 grain sizes, 1-day case)" begin
        x = collect(0.0:1.0:500.0)
        z0 = range(-5.0, 2.0; length=length(x)) |> collect
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0), composition = BedComposition(grain_sizes = [0.15e-3, 0.25e-3, 0.50e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.3, 0.5, 0.2])),
            forcing = Forcing(time = collect(range(0.0, 86400.0; length=25)), tp = fill(8.0, 25), hrms = fill(1.0, 25), swl = fill(0.0, 25)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), transport = TransportOptions(size_dependent_shields = true)), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]
        nf = 3

        @test size(st.bed_mass) == (cfg.grid.nn, 3, nf)
        @test size(st.qbx) == (cfg.grid.nn, nf)
        @test size(st.pickup_fractions) == (cfg.grid.nn, nf)

        @test any(st.qbx[100:400, 1] .!= 0)
        @test any(st.qbx[100:400, 2] .!= 0)
        @test any(st.qbx[100:400, 3] .!= 0)

        @test all(st.bed_mass[1:jmax, :, :] .≥ -1e-9)

        @test st.zb[1, 1] ≈ z0[1] atol=1e-6
        @test abs(sum((st.zb[1:jmax, 1] .- z0[1:jmax]) .* st.dxc[1:jmax]) + st.sed_export_seaward) < 1e-9

        for j in [100, 200, 300, 400]
            tot = sum(st.bed_mass[j, 1, :])
            @test isfinite(tot)
            @test tot ≥ 0
        end

        for j in [50, 150, 250, 350]
            d = surface_d50(st, cfg, j)
            @test 0.15e-3 ≤ d ≤ 0.50e-3
        end
    end

    @testset "multifraction sorting visible after 14 days" begin
        x = collect(0.0:1.0:500.0)
        z0 = range(-5.0, 2.0; length=length(x)) |> collect
        ntimes = 14*24 + 1
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0), composition = BedComposition(grain_sizes = [0.15e-3, 0.25e-3, 0.50e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.3, 0.5, 0.2])),
            forcing = Forcing(time = collect(range(0.0, 14*86400.0; length=ntimes)), tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), transport = TransportOptions(size_dependent_shields = true)), mode = :extended
        )
        st = run_simulation!(cfg)

        active = 100:400
        d50s = [surface_d50(st, cfg, j) for j in active]
        d50_range = maximum(d50s) - minimum(d50s)

        @test d50_range > 0.01e-3

        @test minimum(d50s) < 0.27e-3
        @test maximum(d50s) > 0.27e-3

        max_drift = 0.0
        for j in active
            tot = sum(st.bed_mass[j, 1, :])
            if tot > 0
                f = st.bed_mass[j, 1, :] ./ tot
                max_drift = max(max_drift,
                                abs(f[1] - 0.3),
                                abs(f[2] - 0.5),
                                abs(f[3] - 0.2))
            end
        end
        @test max_drift > 0.05

        jmax = st.jmax[1]
        dzb = st.zb[1:jmax, 1] .- z0[1:jmax]
        @test abs(sum(dzb .* st.dxc[1:jmax]) + st.sed_export_seaward) < 1e-9
    end

    @testset "multifraction BUG FIX #26: single-grain nf=1 degenerate" begin
        x = collect(0.0:1.0:500.0)
        z0 = range(-5.0, 2.0; length=length(x)) |> collect
        make_cfg = comp -> configure(
            initial = InitialConditions(x = x, z = copy(z0), dx = 1.0, allow_unbounded = true, composition = comp),
            forcing = Forcing(time = collect(range(0.0, 86400.0; length = 25)),
                              hrms = fill(1.0, 25), tp = fill(8.0, 25), swl = fill(0.0, 25)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = 0.3e-3)), mode = :extended)
        cfg_default = make_cfg(BedComposition())
        st_default = run_simulation!(cfg_default)

        cfg_nf1 = make_cfg(BedComposition(grain_sizes = [0.3e-3], nlayers = 3, layer_thickness = 0.1,
                                          porosity = 0.4, fractions = [1.0]))
        st_nf1 = run_simulation!(cfg_nf1)

        jmax = st_default.jmax[1]
        @test maximum(abs, st_default.zb[1:jmax, 1] .- st_nf1.zb[1:jmax, 1]) < 1e-9
    end

    @testset "hardbottom clamp + BRF supply limitation (rock outcrop)" begin
        x  = collect(0.0:1.0:500.0)
        z0 = range(-5.0, 2.0; length=length(x)) |> collect

        zh = fill(-1e30, length(x))
        bump = (x .≥ 250.0) .& (x .≤ 280.0)
        zh[bump] .= z0[bump] .- 0.05

        mf = MultifractionConfig(
            grain_sizes=[0.15e-3, 0.25e-3, 0.50e-3],
            nlayers=3, layer_thickness=0.1, porosity=0.4,
            initial_fractions=[0.3, 0.5, 0.2],
            use_size_dependent_shields=true,
        )
        ntimes = 25
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0), hardbottom_z = zh, composition = BedComposition(grain_sizes = [0.15e-3, 0.25e-3, 0.50e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.3, 0.5, 0.2])),
            forcing = Forcing(time = collect(range(0.0, 86400.0; length=ntimes)), tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), transport = TransportOptions(size_dependent_shields = true)), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]

        for j in 1:jmax
            if st.zb_hard[j, 1] > -1e20
                @test st.zb[j, 1] ≥ st.zb_hard[j, 1] - 1e-9
            end
        end

        bump_idx = findall(j -> st.zb_hard[j, 1] > -1e20, 1:jmax)
        @test !isempty(bump_idx)
        max_bump_erosion = maximum(z0[j] - st.zb[j, 1] for j in bump_idx)
        @test max_bump_erosion ≤ 0.05 + 1e-6

        for j in 1:jmax
            zh_j = st.zb_hard[j, 1]
            if zh_j > -1e20
                expected = max(0.0, st.zb[j, 1] - zh_j)
                @test isapprox(st.hp[j, 1], expected; atol=1e-9)
            end
        end

        ρs = CSHORE.sediment(cfg.user).sg * 1000.0
        one_minus_n = 1.0 - mf.porosity
        window = mf.nlayers * mf.layer_thickness * ρs * one_minus_n
        for j in 1:jmax
            total = sum(st.bed_mass[j, :, :])
            zh = st.zb_hard[j, 1]
            cover = zh > -1e20 ? max(0.0, st.zb[j, 1] - zh) * ρs * one_minus_n : Inf
            @test total ≤ window * (1 + 1e-9)
            @test abs(total - min(window, cover)) ≤ 0.02 * window
        end

        off_bump = setdiff(1:jmax, bump_idx)
        off_change = maximum(abs, st.zb[off_bump, 1] .- z0[off_bump])
        @test off_change > 1e-3
    end

    @testset "thermal permafrost active-layer coupling" begin
        x  = collect(0.0:2.0:400.0)
        z0 = range(-4.0, 3.0; length=length(x)) |> collect

        DAYS = 30
        ntimes = DAYS + 1
        timebc = collect(range(0.0, DAYS*86400.0; length=ntimes))
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 2.0, x = x, z = copy(z0), T_init = -5.0, T_lower = -5.0),
            forcing = Forcing(time = timebc, tp = fill(6.0, ntimes), hrms = fill(0.4, ntimes), swl = fill(0.0, ntimes), thermal = ThermalForcing(time = timebc, T_air = fill(10.0, ntimes), T_water = fill(6.0, ntimes))),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)),
            thermal = Thermal(moisture = 0.3),
            numerics = Numerics(thermal_nz = 20, thermal_dz = 0.1), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]

        @test maximum(st.thermal.ALT[1:jmax]) > 0.1
        @test maximum(st.thermal.ALT[1:jmax]) < 2.0
        @test all(st.thermal.ALT[1:jmax] .≥ 0)

        for j in 1:jmax
            @test isfinite(st.zb_hard[j, 1])
            @test st.zb_hard[j, 1] ≤ st.zb[j, 1] + 1e-9
        end

        @test any(st.thermal.ALT[1:jmax] .> 0.2)

        mf = CSHORE.multifraction(cfg.user)
        ρs = CSHORE.sediment(cfg.user).sg * 1000.0
        one_minus_n = 1.0 - mf.porosity
        window = mf.nlayers * mf.layer_thickness * ρs * one_minus_n
        for j in 1:jmax
            total = sum(st.bed_mass[j, :, :])
            cover = max(0.0, st.zb[j, 1] - st.zb_hard[j, 1]) * ρs * one_minus_n
            @test total ≤ window * (1 + 1e-9)
            @test abs(total - min(window, cover)) ≤ 0.02 * window
        end

        cfg2 = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 2.0, x = x, z = copy(z0)),
            forcing = Forcing(time = timebc, tp = fill(6.0, ntimes), hrms = fill(0.4, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        st2 = run_simulation!(cfg2)
        @test all(st2.zb_hard[1:st2.jmax[1], 1] .== -Inf)
        @test st2.thermal === nothing
    end


    @testset "vegetation IVEG=1 friction enhancement" begin
        x  = collect(0.0:1.0:400.0)
        z0 = range(-4.0, 1.5; length=length(x)) |> collect
        np = length(x)

        vegn = zeros(np, 1); vegb = zeros(np, 1)
        vegd = zeros(np, 1); vegh = zeros(np, 1)
        for i in 1:np
            if x[i] ≥ 200.0
                vegn[i, 1] = 100.0
                vegb[i, 1] = 0.01
                vegd[i, 1] = 0.3
                vegh[i, 1] = 0.3
            end
        end
        veg = VegetationInput(vegcd=1.0, vegcdm=1.0,
                               vegn=vegn, vegb=vegb, vegd=vegd, vegh=vegh)

        ntimes = 25
        t = collect(range(0.0, 86400.0; length=ntimes))

        cfg_veg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)),
            vegetation = Vegetation(drag = veg, mode = 1), mode = :extended
        )
        st_veg = run_simulation!(cfg_veg)

        cfg_bare = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        st_bare = run_simulation!(cfg_bare)

        jveg_start = findfirst(j -> x[j] ≥ 200.0, 1:length(x))
        jr_common = min(st_veg.jr, st_bare.jr)
        @test jveg_start !== nothing && jveg_start < jr_common
        @test sum(st_veg.hrms[jveg_start:jr_common]) < sum(st_bare.hrms[jveg_start:jr_common])
    end

    @testset "vegetation IVEG=3 Mendez-Losada wave attenuation" begin
        x  = collect(0.0:1.0:300.0)
        z0 = range(-4.0, 1.0; length=length(x)) |> collect
        np = length(x)

        vegn = fill(500.0, np, 1)
        vegb = fill(0.005, np, 1)
        vegd = fill(0.5, np, 1)
        vegh = fill(0.5, np, 1)
        vegrd = fill(0.3, np, 1)
        veg = VegetationInput(vegcd=1.0, vegcdm=1.0,
                               vegn=vegn, vegb=vegb, vegd=vegd, vegh=vegh, vegrd=vegrd)

        ntimes = 25
        t = collect(range(0.0, 86400.0; length=ntimes))

        cfg_veg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)),
            hydro = Hydrodynamics(dissipation = 1),
            vegetation = Vegetation(drag = veg, mode = 3), mode = :extended
        )
        st_veg = run_simulation!(cfg_veg)

        cfg_bare = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        st_bare = run_simulation!(cfg_bare)

        jmax = min(st_veg.jmax[1], st_bare.jmax[1])
        hrms_veg_mid  = st_veg.hrms[div(jmax, 2)]
        hrms_bare_mid = st_bare.hrms[div(jmax, 2)]
        @test hrms_veg_mid < hrms_bare_mid

        @test any(st_veg.dvegsta[1:jmax] .> 0)

        n_active = count(>(0.0), st_veg.dvegsta[1:jmax])
        @test n_active > div(jmax, 2)
        @test hrms_veg_mid < 0.97 * hrms_bare_mid

        vegh_alive = count(>(0.0), st_veg.vegh[1:jmax, 1])
        @test vegh_alive > div(jmax, 2)
    end

    @testset "thermal column follows accretion (floor holds absolute elevation)" begin
        th = ThermalConfig(nz = 100, dz = 0.05, T_init = -3.0, T_lower = -2.0,
                           moisture = 0.5,
                           alt_lateral_max = 1.0)
        nz = th.nz
        T = fill(-2.0, nz); ice = fill(1.0, nz)
        for i in 1:6
            T[i] = 2.0; ice[i] = 0.0
        end
        alt0 = CSHORE._column_alt(T, ice, th, nz)
        @test isapprox(alt0, 0.30; atol = 1e-9)

        CSHORE._shift_column_down!(T, ice, 5, th, nz, 4.0)
        alt1 = CSHORE._column_alt(T, ice, th, nz)
        @test isapprox(alt1, 0.55; atol = 1e-9)
        @test isapprox((0.25 - alt1) - (0.0 - alt0), 0.0; atol = 1e-12)
        @test all(ice[1:5] .== 0.0)

        CSHORE._shift_column_up!(T, ice, 5, th, nz)
        @test isapprox(CSHORE._column_alt(T, ice, th, nz), alt0; atol = 1e-9)
    end

    @testset "iv_transport warning is formula-aware" begin
        x = collect(0.0:5.0:300.0)
        z = collect(range(-6.0, 2.0; length = length(x)))
        t = collect(range(0.0, 3600.0; length = 3)); n = length(t)
        mk(f) = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [2e-4], fractions = [1.0])),
            forcing = Forcing(time = t, tp = fill(8.0, n), hrms = fill(1.0, n), swl = fill(0.0, n)),
            bed = Bed(friction = 0.01, sediment = SedimentConfig(d50 = 2e-4), transport = TransportOptions(formula = f)),
            hydro = Hydrodynamics(angle = false, v_transport = true), mode = :extended
        )
        warned(f) = begin
            io = IOBuffer()
            Logging.with_logger(Logging.SimpleLogger(io, Logging.Warn)) do
                CSHORE.validate(mk(f))
            end
            occursin("no effect", String(take!(io)))
        end
        @test warned(:original)
        @test warned(:soulsby_vanrijn)
        @test !warned(:size_adaptive)
    end

    @testset "variable friction (per-node vector)" begin
        x  = collect(0.0:1.0:400.0)
        z0 = range(-4.0, 1.5; length=length(x)) |> collect
        np = length(x)

        fric = [xi < 200.0 ? 0.002 : 0.004 for xi in x]

        ntimes = 25
        t = collect(range(0.0, 86400.0; length=ntimes))

        cfg_var = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = fric, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        st_var = run_simulation!(cfg_var)

        cfg_lo = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        st_lo = run_simulation!(cfg_lo)

        jmax = min(st_var.jmax[1], st_lo.jmax[1])
        mid = div(jmax, 2)
        jw = min(st_var.jr, st_lo.jr) - 1
        @test st_var.hrms[jw] ≤ st_lo.hrms[jw] + 0.01
        j_high = findfirst(j -> x[j] > 210.0, 1:np)
        @test st_var.fb2[j_high, 1] > st_lo.fb2[j_high, 1]
    end

    @testset "vegetation + multifraction integration (7-day)" begin
        x  = collect(0.0:1.0:500.0)
        z0 = range(-5.0, 2.0; length=length(x)) |> collect
        np = length(x)

        vegn = zeros(np, 1); vegb = zeros(np, 1)
        vegd = zeros(np, 1); vegh = zeros(np, 1)
        for i in 1:np
            if x[i] ≥ 300.0
                vegn[i, 1] = 50.0
                vegb[i, 1] = 0.02
                vegd[i, 1] = 0.25
                vegh[i, 1] = 0.25
            end
        end
        veg = VegetationInput(vegcd=1.0, vegcdm=1.0,
                               vegn=vegn, vegb=vegb, vegd=vegd, vegh=vegh)

        mf = MultifractionConfig(
            grain_sizes=[0.15e-3, 0.30e-3],
            nlayers=3, layer_thickness=0.1, porosity=0.4,
            initial_fractions=[0.4, 0.6],
        )
        ntimes = 7 * 24 + 1
        t = collect(range(0.0, 7.0 * 86400.0; length=ntimes))

        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0), composition = BedComposition(grain_sizes = [0.15e-3, 0.30e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.4, 0.6])),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(0.8, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.25e-3)),
            vegetation = Vegetation(drag = veg, mode = 1), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]

        ρs = CSHORE.sediment(cfg.user).sg * 1000.0
        base_mass = ρs * (1 - mf.porosity) * mf.layer_thickness
        expected_per_node = base_mass * mf.nlayers
        m_final = [sum(st.bed_mass[j, :, :]) for j in 1:jmax]
        vol_drift = abs(sum(m_final) - jmax * expected_per_node) / (jmax * expected_per_node)
        @test vol_drift < 1e-6

        @test !any(isnan, st.hrms[1:jmax])
        @test !any(isnan, st.h[1:jmax])
    end


    @testset "oblique wave sediment transport (IANGLE=1)" begin
        x  = collect(0.0:1.0:400.0)
        z0 = range(-4.0, 1.5; length=length(x)) |> collect
        ntimes = 25
        t = collect(range(0.0, 86400.0; length=ntimes))
        angle_deg = 30.0

        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes), wang = fill(angle_deg, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)),
            hydro = Hydrodynamics(angle = true), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]

        qby_max = maximum(abs(st.qby[j, 1]) for j in 1:jmax)
        @test qby_max > 0

        qbx_max = maximum(abs(st.qbx[j, 1]) for j in 1:jmax)
        @test qbx_max > 0

        @test !any(isnan, st.hrms[1:jmax])
        @test !any(isnan, st.zb[1:jmax, 1])
    end


    @testset "overtopping on low dune (IOVER=1)" begin
        x  = collect(0.0:1.0:400.0)
        z0 = [xi <= 360 ? -4.0 + 6.0 * xi / 360 : 2.0 - 0.05 * (xi - 360) for xi in x]
        t = [0.0, 3600.0, 7200.0]
        cfg = configure(
            initial = InitialConditions(dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, 3), hrms = fill(1.0, 3), swl = fill(1.5, 3)),
            bed = Bed(friction = 0.002), structures = Structures(crest_height = 2.0), mode = :extended)
        st = run_simulation!(cfg)
        @test st.qo[1] > 0.0
        @test 1.9 < st.rcrest[1] <= 2.0
        @test !any(isnan, st.hrms[1:st.jmax[1]])
    end

    @testset "no overtopping on high crest (IOVER=1)" begin
        x  = collect(0.0:1.0:400.0)
        z0 = range(-4.0, 5.0; length=length(x)) |> collect
        ntimes = 10
        t = collect(range(0.0, 86400.0; length=ntimes))

        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(0.5, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)),
            structures = Structures(crest_height = 5.0), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]

        @test st.qo[1] < 0.01
        @test !any(isnan, st.zb[1:jmax, 1])
    end

    @testset "overtopping mass conservation (7-day)" begin
        x  = collect(0.0:1.0:500.0)
        z0 = range(-5.0, 2.0; length=length(x)) |> collect
        ntimes = 7 * 24 + 1
        t = collect(range(0.0, 7 * 86400.0; length=ntimes))

        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0)),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(0.8, ntimes), swl = fill(1.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)),
            structures = Structures(crest_height = 2.0), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]

        @test !any(isnan, st.hrms[1:jmax])
        @test !any(isnan, st.zb[1:jmax, 1])

        @test abs(CSHORE.mass_budget_terms(st, cfg, 1).residual) < 1e-9
    end


    @testset "nonlinear dispersion: energy flux and radiation stress use the corrected k" begin
        x = collect(0.0:5.0:300.0); z = -6.0 .+ 0.02 .* x
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 5.0, allow_unbounded = true),
                        forcing = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
                        bed = Bed(friction = 0.015, morphodynamic = false), hydro = Hydrodynamics(nl_dispersion = true),
                        mode = :extended)
        st = CSHORE.initialize_state(cfg); wave = CSHORE._current_wave_params(cfg, 1)
        CSHORE.lwave!(st, cfg, 1, 1, 4.0, wave; hrms_j = 1.0)
        lin = CSHORE.lwave_dispersion(4.0, wave.wkpo, wave.tp)
        @test st.wkp_arr[1] < lin.wkp
        @test st.fe ≈ st.wn[1] * st.cp[1] * st.wt[1]
        @test st.fsx ≈ 2.0 * st.wn[1] - 0.5
    end

    @testset "tide-driven longshore current without waves: uniform-flow balance" begin
        x = collect(0.0:5.0:500.0); z = fill(-3.0, length(x)); z[end-5:end] .= [-2.0, -1.0, 0.0, 1.0, 2.0, 3.0]
        t = [0.0, 3600.0]; fb = 0.015; detady = 2e-6
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 5.0),
                        forcing = Forcing(time = t, hrms = fill(0.003, 2), tp = fill(8.0, 2), swl = zeros(2), wang = zeros(2),
                                          tide = TidalInput(time = t, detady = fill(detady, 2))),
                        bed = Bed(friction = fb), hydro = Hydrodynamics(angle = true), mode = :extended)
        st = run_simulation!(cfg)
        @test st.jr ≥ 3
        @test abs(st.vmean[3]) ≈ sqrt(CSHORE.GRAV * st.h[3] * detady / (0.5 * fb)) rtol = 0.02
    end

    @testset "hillslope diffusion: thin cover over a floor is not minted" begin
        xc = collect(0.0:1.0:300.0)
        zc = [xi < 200 ? -4.0 + 6.0 * xi / 200 : (xi < 250 ? 2.0 + 0.6 * (xi - 200) : (xi < 260 ? 32.0 - 2.0 * (xi - 250) : 12.0)) for xi in xc]
        zh = copy(zc) .- 0.01
        zh[xc .< 200] .= -20.0
        for edge in (:closed, :open)
            cfg = configure(initial = InitialConditions(x = xc, z = copy(zc), dx = 1.0, hardbottom_z = zh),
                            forcing = Forcing(time = [0.0, 86400.0, 2 * 86400.0], hrms = fill(0.3, 3), tp = fill(6.0, 3), swl = zeros(3)),
                            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3), landward_sediment = edge,
                                      slopes = SlopeRelaxationConfig(tanphi_dry = 0.0, underwater = false, min_thaw = 0.0,
                                                                     creep = DiffusionConfig(D_base = 5.0, max_diffusivity = 50.0))),
                            numerics = Numerics(mass_budget_check = :off), mode = :extended)
            st = run_simulation!(cfg)
            jm = st.jmax[1]
            @test abs(CSHORE.mass_budget_terms(st, cfg, 1).residual) < 1e-9
            @test all(st.zb[1:jm, 1] .>= st.zb_hard[1:jm, 1] .- 1e-12)
        end
    end

    @testset "hillslope diffusion: frozen zone blocks diffusion" begin
        x = collect(0.0:1.0:300.0)
        z = [xi < 200.0 ? (-3.0 + xi * 3.0/200.0) : 5.0 for xi in x]
        zh = [xi < 200.0 ? -1e30 : z[i] for (i, xi) in enumerate(x)]
        ntimes = 25
        t = collect(range(0.0, 86400.0; length=ntimes))

        dcfg = DiffusionConfig(D_base=1.0); min_thaw_dc = 0.01
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), hardbottom_z = zh),
            forcing = Forcing(time = t, tp = fill(6.0, ntimes), hrms = fill(0.3, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), slopes = SlopeRelaxationConfig(min_thaw = min_thaw_dc, creep = dcfg)), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]

        jf = findall(j -> x[j] ≥ 200.0, 1:jmax)
        @test maximum(abs, st.zb[jf, 1] .- z[jf]) < 1e-9
        @test !any(isnan, st.zb[1:jmax, 1])
    end

    @testset "hillslope diffusion: mass conservation" begin
        x = collect(0.0:1.0:400.0)
        z = [-4.0 + xi * 4.0/400.0 + 3.0 * exp(-(xi - 250)^2 / 800.0) for xi in x]
        ntimes = 25
        t = collect(range(0.0, 3 * 86400.0; length=ntimes))

        dcfg = DiffusionConfig(D_base=0.5); min_thaw_dc = 0.0
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z)),
            forcing = Forcing(time = t, tp = fill(6.0, ntimes), hrms = fill(0.3, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), slopes = SlopeRelaxationConfig(min_thaw = min_thaw_dc, creep = dcfg)), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]

        @test abs(CSHORE.mass_budget_terms(st, cfg, 1).residual) < 1e-9
        @test !any(isnan, st.zb[1:jmax, 1])
    end

    @testset "hillslope diffusion: integration with thermal" begin
        x, z_init = arctic_bluff_profile(; bluff_slope=0.5, dx=5.0)
        np = length(x)
        ntimes = 7 * 24 + 1
        t = collect(range(0.0, 7 * 86400.0; length=ntimes))

        dcfg = DiffusionConfig(D_base=0.1); min_thaw_dc = 0.01
        thcfg = ThermalConfig(T_init=-2.0, T_lower=-5.0, moisture=0.35)

        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 5.0, x = x, z = copy(z_init), T_init = -2.0, T_lower = -5.0),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(0.5, ntimes), swl = fill(0.0, ntimes), thermal = ThermalForcing(time = t, T_air = fill(10.0, ntimes), T_water = fill(5.0, ntimes))),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), slopes = SlopeRelaxationConfig(min_thaw = min_thaw_dc, creep = dcfg)),
            thermal = Thermal(moisture = 0.35), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]

        @test jmax > 10
        @test !any(isnan, st.zb[1:jmax, 1])
        max_slope_init = maximum(abs(z_init[j+1] - z_init[j]) / 5.0 for j in 1:np-1)
        max_slope_final = maximum(abs(st.zb[j+1, 1] - st.zb[j, 1]) / 5.0 for j in 1:jmax-1)
        @test max_slope_final < max_slope_init
    end


    @testset "SvR transport runs for sand" begin
        x = collect(0.0:1.0:400.0)
        z0 = range(-4.0, 1.5; length=length(x)) |> collect
        ntimes = 10
        t = collect(range(0.0, 86400.0; length=ntimes))
        mf = MultifractionConfig(grain_sizes=[0.3e-3], initial_fractions=[1.0],
            transport_formula=:soulsby_vanrijn)
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0), composition = BedComposition(grain_sizes = [0.3e-3], fractions = [1.0])),
            forcing = Forcing(time = t, tp = fill(8.0, ntimes), hrms = fill(1.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), transport = TransportOptions(formula = :soulsby_vanrijn)), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]
        @test maximum(abs.(st.qbx[1:jmax, 1])) > 0
        @test maximum(abs.(st.qsx[1:jmax, 1])) > 0
        @test !any(isnan, st.zb[1:jmax, 1])
        d = 0.3e-3; sg1 = 1.65; g = CSHORE.GRAV
        j = findfirst(i -> st.h[i] < 1.5 && abs(st.umean[i]) > 0.05, 1:st.jr)
        h = st.h[j]; U = st.umean[j]
        Cd = (0.40 / (log(h / 0.006) - 1.0))^2
        Ueff = sqrt(U^2 + 0.018 / Cd * st.ustd[j]^2)
        Ucr = 0.19 * d^0.1 * log10(4h / d)
        Dstar = d * (sg1 * g / 1e-12)^(1 / 3)
        excess = (Ueff - Ucr)^2.4
        Asb = 0.005 * h * (d / h)^1.2 / (sg1 * g * d)^1.2
        Ass = 0.012 * d * Dstar^-0.6 / (sg1 * g * d)^1.2
        qb, qs = CSHORE._transport_kernel(CSHORE.SvrTransport(), st, cfg, j, 1, 1, 1.0, 0.0, 0.0, 0.0, 0.0, 0)
        @test Ueff > Ucr
        @test qb ≈ Asb * abs(U) * excess * st.gslope[j] rtol = 1e-10
        @test qs ≈ sign(U) * Ass * abs(U) * excess * st.aslope[j] rtol = 1e-10
    end

    @testset "size-adaptive: sand+gravel mixed" begin
        x = collect(0.0:1.0:400.0)
        z0 = range(-4.0, 1.5; length=length(x)) |> collect
        ntimes = 15
        t = collect(range(0.0, 86400.0; length=ntimes))
        mf = MultifractionConfig(grain_sizes=[0.3e-3, 2.0e-3], initial_fractions=[0.5, 0.5],
            transport_formula=:size_adaptive)
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z0), composition = BedComposition(grain_sizes = [0.3e-3, 2.0e-3], fractions = [0.5, 0.5])),
            forcing = Forcing(time = t, tp = fill(10.0, ntimes), hrms = fill(2.0, ntimes), swl = fill(0.0, ntimes)),
            bed = Bed(friction = 0.01, sediment = SedimentConfig(d50=0.3e-3), transport = TransportOptions(formula = :size_adaptive)),
            hydro = Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = true, closure = :ruessink)), mode = :extended
        )
        st = run_simulation!(cfg)
        jmax = st.jmax[1]
        @test maximum(abs.(st.qsx[1:jmax, 1])) > 0
        @test maximum(abs.(st.qbx[1:jmax, 1])) > 0
        @test maximum(abs.(st.qbx[1:jmax, 2])) > 0
        @test !any(isnan, st.zb[1:jmax, 1])
    end

    @testset "WaveNonlinearityConfig" begin
        @test fieldnames(WaveNonlinearityConfig) == (:enabled, :closure, :skewness, :asymmetry)
        d = WaveNonlinearityConfig()
        @test !d.enabled && d.closure === :ruessink && d.skewness == 1.0 && d.asymmetry == 0.0
        @test_throws MethodError WaveNonlinearityConfig(:ruessink)
        for kw in (:coupling => :parametric, :phase_lead => 51.0, :intrawave_slope => :cshore,
                   :suspended_skewness => 0.1, :suspended_slope_diffusion => 0.1,
                   :suspended_skewness_taper => :none, :suspended_skewness_layer => 0.3,
                   :spatial_weighting => true, :ur_reference => 0.2, :alpha_crest => 0.1,
                   :biphase_relax_length => 10.0, :K_as => 0.4, :smooth_diss_window => 3,
                   :diss_grad_cap => 0.8, :experimental => true)
            @test_throws MethodError WaveNonlinearityConfig(; kw)
        end

        x = collect(0.0:1.0:300.0)
        z = range(-3.0, 1.0; length=length(x)) |> collect
        t = collect(range(0.0, 3600.0; length=4))
        mf = MultifractionConfig(grain_sizes=[0.3e-3], initial_fractions=[1.0])
        sed = SedimentConfig(d50=0.3e-3)

        @test_throws MethodError CSHORE.Hydrodynamics(alpha_sk = 0.1)
        @test_throws MethodError CSHORE.Hydrodynamics(facSK = 0.7, facAS = 0.3)

        cfg_new = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [0.3e-3], fractions = [1.0])),
            forcing = Forcing(time = t, tp = fill(8.0, 4), hrms = fill(0.8, 4), swl = fill(0.0, 4)),
            bed = Bed(friction = 0.002, sediment = sed, morphodynamic = false),
            hydro = Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = true, asymmetry = 1.0,
                                                               skewness = 0.6)), mode = :extended
        )
        nl2 = CSHORE.nonlinearity(cfg_new)
        @test nl2 === cfg_new.user.hydro.nonlinearity
        @test nl2.enabled
        @test nl2.skewness == 0.6
        @test nl2.asymmetry == 1.0
        @test nl2.closure == :ruessink

        cfg_off = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [0.3e-3], fractions = [1.0])),
            forcing = Forcing(time = t, tp = fill(8.0, 4), hrms = fill(0.8, 4), swl = fill(0.0, 4)),
            bed = Bed(friction = 0.002, sediment = sed),
            hydro = Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = false)), mode = :extended
        )
        st_off = run_simulation!(cfg_off)
        jm = st_off.jmax[1]
        @test !any(isnan, st_off.zb[1:jm, 1])
    end

    include("test_netcdf.jl")
    include("test_bmi.jl")
    include("test_bmi_inject_dmass.jl")
    include("test_infile_parser.jl")

    include("test_provenance.jl")

    include("test_ensemble.jl")


    include("test_telescoping.jl")

    include("test_groundwater_sedex2.jl")

    include("test_hardbottom.jl")
    include("test_nhi_floors.jl")
    include("test_nhi_thermal_arrays.jl")
    include("test_nhi_porous.jl")
    include("test_erdc_benchmarks.jl")

    include("test_physics_gate.jl")

    include("test_driver_structure.jl")

    include("test_slope_relaxation.jl")
    include("test_wet_face_repose.jl")
    include("test_bed_exchange.jl")
    include("test_aeolian_supply.jl")
    include("test_aeolian_calm.jl")
    include("test_aeolian_windshear.jl")
    include("test_configure.jl")
    include("test_config_checks.jl")
    include("test_aeolian_reader.jl")
    include("test_setups.jl")
    include("test_parity_fixes.jl")
    include("test_fortran_flags.jl")
    include("test_multiline.jl")
    include("test_fraction_conservation.jl")
    include("test_floor_through_flow.jl")
    include("test_read_config.jl")
    include("test_presets.jl")
    include("test_vegetation_nhi.jl")
    include("test_reader_equivalence.jl")
    include("test_cshore_fractions.jl")
    include("test_scarp_stall.jl")
    include("test_friction_grain.jl")
    include("test_gravel_fingerprints.jl")
    include("test_hiding.jl")
    include("test_compact_slope.jl")
    include("test_kobayashi_gravel.jl")
    include("test_frozen_cover.jl")
    include("test_wave_nonlinearity.jl")
    include("test_xbeach_reader.jl")
    include("test_input_readers.jl")
    include("test_calm_swash.jl")
    include("test_swash_start_gap.jl")
    include("test_swash_rules.jl")
    include("test_physics_options_surface.jl")
    include("test_fortran_output.jl")
    include("test_fortran_flags_output.jl")
    include("test_examples_cshore.jl")
    include("test_default_mode.jl")
    include("test_bed_thermal_fixes.jl")
    include("test_numerics_isolation.jl")
    include("test_provenance_guards.jl")
    include("test_netcdf_lines.jl")
    include("test_run_io.jl")
    include("test_input_checks.jl")
end
