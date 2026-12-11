using Test, CSHORE

function _zigzag(v)
    D = diff(v); s = sign.(D); z = 0.0
    for i in 1:length(D) - 3
        ch = (s[i] * s[i+1] < 0) + (s[i+1] * s[i+2] < 0) + (s[i+2] * s[i+3] < 0)
        ch >= 2 && (z = max(z, minimum(abs.(D[i:i+3]))))
    end
    return z
end

@testset "thaw depth is continuous in the ice fraction" begin
    thc = Thermal(moisture = 0.5)
    th = CSHORE.ThermalConfig(; nz = 10, dz = 0.05)
    T = fill(-1.0, 10)
    alt(ice) = CSHORE._column_alt(T, ice, th, 10)
    @test alt([0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]) ≈ 0.10
    @test alt(ones(10)) == 0.0
    @test alt(zeros(10)) ≈ 0.50
    @test alt([0.0, 0.0, 0.3, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]) ≈ 0.135
    a = alt([0.0, 0.0, 0.5 + 1e-9, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])
    b = alt([0.0, 0.0, 0.5 - 1e-9, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])
    @test abs(a - b) < 1e-6
    v = [alt([0.0, 0.0, f, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]) for f in 1.0:-0.05:0.0]
    @test all(diff(v) .>= -1e-12)
end

@testset "the floor stays where the frozen ground is" begin
    dx = 1.0
    x = collect(0.0:dx:120.0); z = [-4.0 + 0.06 * xi for xi in x]
    nt = 3; t = collect(0.0:1800.0:(nt - 1) * 1800.0)
    cfg = configure(
        initial = InitialConditions(allow_unbounded = true, dx = dx, x = x, z = z, T_init = -3.0, T_lower = -5.0),
        forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(0.5, nt), swl = fill(0.0, nt),
                          thermal = ThermalForcing(time = t, T_air = fill(8.0, nt), T_water = fill(4.0, nt))),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2e-4)),
        thermal = Thermal(moisture = 0.5),
        numerics = Numerics(thermal_nz = 60, thermal_dz = 0.05), mode = :extended)
    st = CSHORE.initialize_state(cfg)
    thc = CSHORE.thermal_config(cfg.user)
    CSHORE.update_thermal!(st, cfg, thc, st.thermal, 8.0, 4.0, 3 * 86400.0, 1)
    j = findfirst(jj -> st.thermal.ALT[jj] > 0.1, 1:st.jmax[1])
    @test j !== nothing
    f0 = st.zb_hard[j, 1]
    st.zb[j, 1] -= 0.02
    CSHORE.update_thermal!(st, cfg, thc, st.thermal, 8.0, 4.0, 1.0, 1)
    @test abs(st.zb_hard[j, 1] - f0) < 1e-3
    k = findfirst(jj -> st.thermal.ALT[jj] == 0.0, 1:st.jmax[1])
    if k !== nothing
        fk = st.zb_hard[k, 1]
        st.zb[k, 1] += 0.03
        CSHORE.update_thermal!(st, cfg, thc, st.thermal, -10.0, -1.0, 1.0, 1)
        @test st.zb_hard[k, 1] <= fk + 1e-9
        @test st.zb[k, 1] - st.zb_hard[k, 1] >= 0.03 - 1e-9
    end
    @test all(st.zb_hard[1:st.jmax[1], 1] .<= st.zb[1:st.jmax[1], 1] .+ 1e-12)
end

@testset "a two-cell sawtooth on the beach decays" begin
    dx = 0.5
    x = collect(0.0:dx:80.0); z0 = [-2.5 + 0.04 * xi for xi in x]
    z = copy(z0)
    surf = findall(xi -> 30.0 <= xi <= 55.0, x)
    for j in surf; z[j] += 0.03 * (isodd(j) ? 1.0 : -1.0); end
    nt = 4; t = collect(0.0:1800.0:(nt - 1) * 1800.0)
    band = CSHORE.DEFAULT_FACE_BAND[]; CSHORE.DEFAULT_FACE_BAND[] = false
    cfg = try
        configure(
            initial = InitialConditions(allow_unbounded = true, dx = dx, x = x, z = z),
            forcing = Forcing(time = t, tp = fill(8.0, nt), hrms = fill(0.6, nt), swl = fill(0.0, nt)),
            bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)), mode = :extended)
    finally
        CSHORE.DEFAULT_FACE_BAND[] = band
    end
    st = CSHORE.initialize_state(cfg)
    a0 = _zigzag(st.zb[surf, 1])
    for it in 1:nt - 1
        CSHORE.step_bc_window!(st, cfg, it)
    end
    a1 = _zigzag(st.zb[surf, 1])
    @test a0 > 0.03
    @test a1 < 0.25 * a0
    @test isapprox(CSHORE.mass_budget_terms(st, cfg, 1).residual, 0.0; atol = 1e-9)
end
