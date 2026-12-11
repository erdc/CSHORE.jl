@testset "hardbottom (ISEDAV) end-to-end" begin
    infile = joinpath(@__DIR__, "data", "hardbottom.infile")
    @test isfile(infile)
    cfg = read_infile(infile; strict=false, mode = :extended)

    @test CSHORE.legacy_option_flags(cfg).isedav == 1
    zh = cfg.bathymetry.zhinp
    @test !isempty(zh)
    @test count(isfinite, zh) == cfg.bathymetry.nbinp[1]

    x  = cfg.bathymetry.xbinp[:, 1]
    zb = cfg.bathymetry.zbinp[:, 1]
    band = findall(j -> 300.0 <= x[j] <= 430.0, 1:cfg.bathymetry.nbinp[1])
    thick_band = [zb[j] - zh[j, 1] for j in band]
    @test maximum(thick_band) < 0.06
    @test minimum(thick_band) > 0.04

    @test CSHORE.sediment(cfg.user).bedlm == 1.0

    st = run_simulation!(cfg)
    n  = st.jmax[1]
    penetration = minimum(st.zb[j, 1] - st.zb_hard[j, 1]
                          for j in 1:n if isfinite(st.zb_hard[j, 1]))
    @test penetration > -1e-9
    @test st.hardbottom_injected == 0.0
end

function _budget_case(; floor_kind::Symbol, seaward::Symbol, tele::Bool,
                        years::Float64 = 0.75, dx::Float64 = 5.0)
    x = collect(0.0:dx:400.0)
    z = [xi < 250 ? -8.0 + 8.0 * (xi / 250) : (xi - 250) * 0.02 for xi in x]

    dtb    = 3 * 3600.0
    ntimes = Int(round(years * 365.25 * 86400 / dtb)) + 1
    t      = collect(range(0.0, (ntimes - 1) * dtb; length = ntimes))

    Ta = [5.5 - 18.5 * cos(2pi * (ti / 86400 - 15) / 365.25) for ti in t]
    Tw = [1.5 -  3.0 * cos(2pi * (ti / 86400 - 15) / 365.25) for ti in t]
    H  =[2.0 * (0.85 + 0.9 * max(0.0, sin(2pi * ti / (30 * 86400)))^4) for ti in t]

    thermal_on = floor_kind === :thermal
    cfg = configure(
        initial = InitialConditions(x = x, z = copy(z), dx = dx, allow_unbounded = true,
                                    hardbottom_z = floor_kind === :static ? (z .- 0.30) : floor_kind === :none ? -30.0 : nothing,
                                    dx_fine = tele ? 1.0 : 0.0, refine = :manual,
                                    refine_x0 = tele ? 180.0 : NaN, refine_x1 = tele ? 330.0 : NaN, transition_length = 20.0,
                                    composition = BedComposition(grain_sizes = [4.5e-5, 2e-4, 8e-4], fractions = [1/3, 1/3, 1/3]),
                                    T_init = -3.0, T_lower = -2.0),
        forcing = Forcing(time = t, hrms = H, tp = fill(8.0, ntimes), swl = fill(0.5, ntimes),
                          thermal = thermal_on ? ThermalForcing(time = t, T_air = Ta, T_water = Tw) : nothing),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4, effb = 1.8e-5, efff = 9e-4),
                  transport = TransportOptions(formula = :size_adaptive), seaward_sediment = seaward),
        thermal = thermal_on ? Thermal(moisture = 0.5, alt_lateral_max = 1.0) : nothing,
        numerics = Numerics(max_dzb_per_step = 0.02, thermal_nz = 60, thermal_dz = 0.05), mode = :extended)

    st = run_simulation!(cfg)
    n  = st.jmax[1]
    dV   = sum((st.zb[j, 1] - st.zb0[j, 1]) * st.dxc[j] for j in 1:n)
    debt = sum(st.dzb_debt[j, 1] * st.dxc[j] for j in 1:n)
    (st = st, n = n, dV = dV, debt = debt,
     resid = dV + debt + st.sed_export_seaward)
end

@testset "conservative budget closes: $(fk) floor, $(sw) seaward, telescoping=$(pt)" for
        (fk, sw, pt) in ((:thermal, :closed, false),
                         (:thermal, :closed, true),
                         (:thermal, :open,   false),
                         (:thermal, :open,   true),
                         (:static,  :closed, false),
                         (:static,  :open,   false))

    r  = _budget_case(floor_kind = fk, seaward = sw, tele = pt)
    st, n = r.st, r.n

    @test all(isfinite, st.zb_hard[1:n, 1])
    @test maximum(abs.(st.zb[1:n, 1] .- st.zb0[1:n, 1])) > 0.5

    @test minimum(st.zb[j, 1] - st.zb_hard[j, 1] for j in 1:n) > -1e-9
    @test st.hardbottom_injected == 0.0

    @test abs(r.resid) < 1e-6

    if sw === :open
        @test abs(st.sed_export_seaward) > 1.0
        @test abs(r.dV) > 1.0
    else
        @test st.sed_export_seaward == 0.0
    end

    @test st.bed_supply_shortfall >= 0.0
    @test isfinite(st.bed_supply_shortfall)
end

@testset "runup statistics in NetCDF" begin
    infile = joinpath(@__DIR__, "..", "examples", "benchmarks", "erdc_usace",
                      "cases", "frf_runup_2.infile")
    if isfile(infile)
        cfg = read_infile(infile; strict=false, mode = :extended)
        tmp = mktempdir()
        run_simulation!(cfg; outdir=tmp, outfile="r.nc", output_interval_s=3600.0)
        NCDatasets.NCDataset(joinpath(tmp, "r.nc")) do ds
            for v in ("runup_R2p", "runup_R1p", "runup_R13",
                      "twl_R2p", "twl_R1p", "twl_R13",
                      "runup_kappa", "overtopping_probability")
                @test haskey(ds, v)
            end
            r2p = filter(isfinite, collect(skipmissing(ds["runup_R2p"][:])))
            r13 = filter(isfinite, collect(skipmissing(ds["runup_R13"][:])))
            r1p = filter(isfinite, collect(skipmissing(ds["runup_R1p"][:])))
            @test !isempty(r2p)
            @test all(r13 .<= r2p .+ 1e-9)
            @test all(r2p .<= r1p .+ 1e-9)
            @test all(r2p .>= 0.0)
            @test all(isfinite, r2p)
            twl = filter(isfinite, collect(skipmissing(ds["twl_R2p"][:])))
            @test length(twl) == length(r2p)
            unclamped = findall(>(0.0), r2p)
            @test !isempty(unclamped)
            swl_back = twl[unclamped] .- r2p[unclamped]
            swlbc = cfg.boundary.swlbc
            @test all(any(abs(sb - s) < 1e-6 for s in swlbc) for sb in swl_back)
        end

        tmp2 = mktempdir()
        run_simulation!(cfg; outdir=tmp2, outfile="r2.nc",
                        output_interval_s=3600.0, write_runup_stats=false)
        NCDatasets.NCDataset(joinpath(tmp2, "r2.nc")) do ds
            @test !haskey(ds, "runup_R2p")
        end
    end
end

@testset "hillslope diffusion: landward edge $(lw)" for lw in (:closed, :open)
    x =collect(0.0:2.0:300.0)
    z = [xi < 150 ? -4.0 + 9.0 * (xi / 150) :
         xi < 260 ? 5.0 : 5.0 - (xi - 260) * 5.0 / 40 for xi in x]
    dtb = 3 * 3600.0; ntimes = 17
    t = collect(range(0.0, (ntimes - 1) * dtb; length = ntimes))
    cfg = configure(
        initial = InitialConditions(allow_unbounded = true, dx = 2.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [2e-4], fractions = [1.0])),
        forcing = Forcing(time = t, tp = fill(6.0, ntimes), hrms = fill(0.3, ntimes), swl = fill(0.0, ntimes)),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4, effb = 1.8e-5, efff = 9e-4), landward_sediment = lw, slopes = SlopeRelaxationConfig(min_thaw = 0.0, creep = DiffusionConfig(D_base = 5.0))), mode = :extended
    )
    st = run_simulation!(cfg)
    n  = st.jmax[1]
    b  = mass_budget_terms(st, cfg, 1)

    jb = findfirst(xi -> xi >= 262.0, x)
    @test st.zb[jb, 1] < st.zb0[jb, 1] - 0.05
    @test abs(b.residual) < 1e-6
    if lw === :closed
        @test st.sed_export_landward == 0.0
        @test st.zb[n, 1] > st.zb0[n, 1]
    else
        @test st.sed_export_landward > 0.01
        @test st.zb[n, 1] == st.zb0[n, 1]
    end
end

@testset "landward_sediment validation" begin
    x = collect(0.0:1.0:50.0); z = collect(range(-2.0, 2.0; length=length(x)))
    t = [0.0, 3600.0]
    @test_throws ArgumentError configure(
        initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = z),
        forcing = Forcing(time = t, tp = fill(6.0, 2), hrms = fill(0.3, 2), swl = fill(0.0, 2)),
        bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), landward_sediment = :sideways), mode = :extended
    )
end

@testset "thermal floor = max(thaw front, hardbottom_z)" begin
    dx = 5.0
    x  = collect(0.0:dx:400.0)
    z  = [xi < 250 ? -8.0 + 8.0 * (xi / 250) : (xi - 250) * 0.02 for xi in x]
    dtb, ntimes = 3 * 3600.0, 400
    t  = collect(range(0.0, (ntimes - 1) * dtb; length = ntimes))
    Ta = [5.5 - 18.5 * cos(2pi * (ti / 86400 - 15) / 365.25) for ti in t]
    Tw = [1.5 -  3.0 * cos(2pi * (ti / 86400 - 15) / 365.25) for ti in t]
    H  = fill(1.5, ntimes)
    nz, dz = 60, 0.05

    mk(hb) = configure(
        initial = InitialConditions(allow_unbounded = true, dx = dx, x = x, z = copy(z), hardbottom_z = hb, T_init = -3.0, T_lower = -2.0),
        forcing = Forcing(time = t, tp = fill(6.0, ntimes), hrms = H, swl = fill(0.0, ntimes), thermal = ThermalForcing(time = t, T_air = Ta, T_water = Tw)),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4, effb = 1.8e-5, efff = 9e-4)),
        thermal = Thermal(moisture = 0.5),
        numerics = Numerics(thermal_nz = nz, thermal_dz = dz), mode = :extended
    )

    jj = 30:40
    hb = fill(-1e30, length(x)); hb[jj] .= z[jj]
    st_a = run_simulation!(mk(hb))
    @test all(st_a.zb[jj, 1] .>= hb[jj] .- 1e-9)
    @test all(st_a.zb_hard[jj, 1] .>= hb[jj] .- 1e-9)

    st_b = run_simulation!(mk(-12.0))
    jm = st_b.jmax[1]
    @test all(st_b.zb_hard[1:jm, 1] .>= -12.0 - 1e-6)
    near = count(st_b.zb_hard[1:jm, 1] .> st_b.zb[1:jm, 1] .- (nz * dz + 0.05))
    @test near > jm ÷ 2
    @test !all(isapprox.(st_b.zb_hard[1:jm, 1], -12.0; atol = 1e-6))
end

@testset "surface-normal projection excludes fresh deposits" begin
    dx = 1.0
    x  = collect(0.0:dx:200.0)
    z  = [xi < 150 ? -6.0 + 6.0 * (xi / 150) : xi < 160 ? (xi - 150) * 0.8 : 8.0 for xi in x]
    nt = 4; t = collect(0.0:1800.0:(nt - 1) * 1800.0)
    cfg = configure(
        initial = InitialConditions(allow_unbounded = true, dx = dx, x = x, z = z, T_init = -3.0, T_lower = -5.0),
        forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(0.5, nt), swl = fill(0.0, nt),
                          thermal = ThermalForcing(time = t, T_air = fill(8.0, nt), T_water = fill(4.0, nt))),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4)),
        thermal = Thermal(moisture = 0.5, alt_lateral_max = 5.0),
        numerics = Numerics(thermal_nz = 60, thermal_dz = 0.05), mode = :extended)
    st = CSHORE.initialize_state(cfg)
    CSHORE.step_bc_window!(st, cfg, 1)
    thc = CSHORE.thermal_config(cfg.user); dzc = thc.dz
    jm = st.jmax[1]
    j = findfirst(jj -> st.xb[jj] > 152.0 && jj > st.jr && st.zb[jj, 1] > 0.0, 1:jm)
    @test j !== nothing
    floor0 = st.zb_hard[j, 1]; alt0 = st.thermal.ALT[j]
    st.zb[j, 1] += 1.4
    CSHORE.update_thermal!(st, cfg, thc, st.thermal, 8.0, 4.0, 1800.0, 1)
    @test st.thermal.ALT[j] >= 1.4 - dzc - 1e-9
    @test isapprox(st.thermal.deposit[j], 1.4; atol = dzc + 1e-9)
    @test st.zb_hard[j, 1] >= floor0 - 5.0 * (alt0 + 2 * dzc) - 1e-9
    @test st.zb_hard[j, 1] <= floor0 + dzc + 1e-9
    st.zb[j, 1] -= 1.4
    CSHORE.update_thermal!(st, cfg, thc, st.thermal, 8.0, 4.0, 1800.0, 1)
    @test st.thermal.deposit[j] <= dzc + 1e-9
end

