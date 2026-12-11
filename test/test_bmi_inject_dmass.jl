using Test
using CSHORE
using CSHORE: OptionFlags, MultifractionConfig, CshoreBMI
using CSHORE: bmi_inject_dmass!, nfractions

function _make_model(; nf::Int = 1)
    x = collect(0.0:1.0:60.0)
    z = collect(range(-3.0, 1.0; length = length(x)))
    comp = nf == 1 ? BedComposition() :
        BedComposition(
            grain_sizes = [0.15e-3, 0.35e-3, 0.80e-3][1:nf],
            nlayers = 3, layer_thickness = 0.1, porosity = 0.4,
            fractions = [0.4, 0.4, 0.2][1:nf] ./ sum([0.4, 0.4, 0.2][1:nf]),
        )
    cfg = configure(
        initial = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true, composition = comp),
        forcing = Forcing(time = collect(range(0.0, 3 * 3600.0; length = 4)),
                          hrms = fill(0.5, 4), tp = fill(6.0, 4), swl = fill(0.0, 4)),
        bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = 0.3e-3)), mode = :extended)
    return CshoreBMI(cfg)
end

@testset "bmi_inject_dmass! deposition → deepest layer, zb consistent (nf=1)" begin
    m = _make_model(nf = 1)
    nn = m.state.jmax[1]; nl = size(m.state.bed_mass, 2)
    sed = CSHORE.sediment(m.config.user); sporo = sed.sporo1; rho_s = sed.sg * 1000.0
    dmass = zeros(nn, 1); dmass[10:20, 1] .= 5.0
    zb0 = copy(m.state.zb[1:nn, 1]); bm0 = copy(m.state.bed_mass[1:nn, :, 1])
    bmi_inject_dmass!(m, dmass)
    @test all(m.state.bed_mass[10:20, nl, 1] .≈ bm0[10:20, nl] .+ 5.0)
    nl > 1 && @test all(m.state.bed_mass[10:20, 1, 1] .== bm0[10:20, 1])
    @test all(m.state.bed_mass[1:9, :, 1] .== bm0[1:9, :])
    @test all(m.state.bed_mass[21:nn, :, 1] .== bm0[21:nn, :])
    dz_exp = 5.0 / (rho_s * sporo)
    @test all(isapprox.(m.state.zb[10:20, 1] .- zb0[10:20], dz_exp; atol = 1e-12))
    @test all(m.state.zb[1:9, 1] .== zb0[1:9])
end

@testset "bmi_inject_dmass! preserves grain information (nf=3)" begin
    m = _make_model(nf = 3)
    nf = nfractions(CSHORE.multifraction(m.config.user)); nn = m.state.jmax[1]; nl = size(m.state.bed_mass, 2)
    sed = CSHORE.sediment(m.config.user); sporo = sed.sporo1; rho_s = sed.sg * 1000.0
    dmass = zeros(nn, nf); dmass[15, 1] = 8.0; dmass[25, 2] = -2.0
    bm0 = copy(m.state.bed_mass[1:nn, :, :]); zb0 = copy(m.state.zb[1:nn, 1])
    bmi_inject_dmass!(m, dmass)
    @test m.state.bed_mass[15, nl, 1] ≈ bm0[15, nl, 1] + 8.0
    @test m.state.bed_mass[15, nl, 2] == bm0[15, nl, 2]
    @test m.state.bed_mass[15, nl, 3] == bm0[15, nl, 3]
    @test sum(m.state.bed_mass[25, :, 2]) ≈ sum(bm0[25, :, 2]) - 2.0
    @test all(m.state.bed_mass[25, :, 1] .== bm0[25, :, 1])
    @test all(m.state.bed_mass[25, :, 3] .== bm0[25, :, 3])
    @test m.state.zb[15, 1] - zb0[15] ≈ 8.0 / (rho_s * sporo) atol = 1e-12
    @test m.state.zb[25, 1] - zb0[25] ≈ -2.0 / (rho_s * sporo) atol = 1e-12
end

@testset "bmi_inject_dmass! erosion beyond the stack: bed_mass floors at 0, zb takes the FULL request" begin
    m = _make_model(nf = 2)
    nn = m.state.jmax[1]; nf = nfractions(CSHORE.multifraction(m.config.user))
    sed = CSHORE.sediment(m.config.user); sporo = sed.sporo1; rho_s = sed.sg * 1000.0
    avail = sum(m.state.bed_mass[10, :, 1])
    dmass = zeros(nn, nf); dmass[10, 1] = -2 * avail
    zb0 = m.state.zb[10, 1]
    bmi_inject_dmass!(m, dmass)
    @test all(m.state.bed_mass[10, :, 1] .>= 0.0)
    @test sum(m.state.bed_mass[10, :, 1]) ≈ 0.0 atol = 1e-12
    @test m.state.zb[10, 1] - zb0 ≈ -2 * avail / (rho_s * sporo) atol = 1e-12
end

@testset "bmi_inject_dmass! net-zero alternating injections conserve profile volume under waves" begin
    x = collect(0.0:5.0:800.0); xl = 800 .- x
    z = @. 4.0 - 0.02 * xl - 8.0 * (1 - exp(-xl / 350))
    nwin = 60; tb = collect(0.0:86400.0:(nwin * 86400.0))
    mf = MultifractionConfig(grain_sizes = [1.33e-4, 3.04e-4], nlayers = 3, layer_thickness = 0.1,
                             porosity = 0.4, initial_fractions = [0.5, 0.5])
    cfg = configure(
        initial = InitialConditions(allow_unbounded = true, dx = 5.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [1.33e-4, 3.04e-4], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.5, 0.5])),
        forcing = Forcing(time = tb, tp = fill(8.0, nwin + 1), hrms = fill(1.0 / sqrt(2), nwin + 1), swl = fill(0.0, nwin + 1)),
        bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = 1.9e-4, effb = 0.004, efff = 0.004, blp = 1e-3)),
        hydro = Hydrodynamics(angle = true), mode = :extended
    )
    m = CshoreBMI(cfg); m.config.boundary.wangbc .= 15.0
    vol(m) = (nn = m.state.jmax[1]; sum(@view(m.state.zb[1:nn])) * m.config.grid.dx)
    sed = CSHORE.sediment(m.config.user); rho_s = sed.sg * 1000.0; sporo = sed.sporo1; dx = m.config.grid.dx
    v0 = vol(m); amp = 20.0; gross = 0.0
    for k in 1:nwin
        CSHORE.BMI.update(m)
        nn = m.state.jmax[1]; s = isodd(k) ? 1.0 : -1.0
        idx = [j for j in 1:nn if -3.0 < m.state.zb[j, 1] < 0.5]; isempty(idx) && continue
        dV = s * amp / length(idx)
        dm = zeros(nn, 2); for j in idx, kk in 1:2; dm[j, kk] = 0.5 * dV * sporo * rho_s / dx; end
        bmi_inject_dmass!(m, dm); gross += amp
    end
    @test abs(vol(m) - v0) < 0.02 * gross
end

@testset "bmi_inject_dmass! dimension checks" begin
    m = _make_model(nf = 2)
    nn = m.state.jmax[1]
    @test_throws Exception bmi_inject_dmass!(m, zeros(nn, 1))
    @test_throws Exception bmi_inject_dmass!(m, zeros(3, 2))
end
