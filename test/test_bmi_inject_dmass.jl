#==============================================================================
test_bmi_inject_dmass.jl — Validate the per-fraction mass-injection BMI hook
(bmi_inject_dmass!) added for ASHORE-driven longshore coupling. The hook writes
per-fraction Δmass into the top (active) bed layer and updates zb consistently.
==============================================================================#

using Test
using CSHORE
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig, CshoreBMI
using CSHORE: bmi_inject_dmass!, nfractions

function _make_model(; nf::Int = 1)
    x = collect(0.0:1.0:60.0)
    z = collect(range(-3.0, 1.0; length = length(x)))
    mf = nf == 1 ? MultifractionConfig() :
        MultifractionConfig(
            grain_sizes = [0.15e-3, 0.35e-3, 0.80e-3],
            nlayers = 3, layer_thickness = 0.1, porosity = 0.4,
            initial_fractions = [0.4, 0.4, 0.2],
        )
    cfg = build_config(
        dx = 1.0, bathymetry_x = x, bathymetry_z = copy(z), friction = 0.002,
        timebc = collect(range(0.0, 3 * 3600.0; length = 4)),
        tpbc = fill(6.0, 4), hrmsbc = fill(0.5, 4), swlbc = fill(0.0, 4),
        options = OptionFlags(iprofl = 1),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = mf,
    )
    return CshoreBMI(cfg)
end

@testset "bmi_inject_dmass! mass↔zb consistency (single fraction)" begin
    m = _make_model(nf = 1)
    nn = m.state.jmax[1]
    sed = m.config.sediment
    sporo = sed.sporo1; rho_s = sed.sg * 1025.0

    # add 5 kg/m² to nodes 10:20 (single fraction)
    dmass = zeros(nn, 1)
    dmass[10:20, 1] .= 5.0
    zb0  = copy(m.state.zb[1:nn, 1])
    bm0  = copy(m.state.bed_mass[1:nn, 1, 1])
    bmi_inject_dmass!(m, dmass)

    @test all(m.state.bed_mass[10:20, 1, 1] .≈ bm0[10:20] .+ 5.0)
    @test all(m.state.bed_mass[1:9, 1, 1]  .== bm0[1:9])              # untouched
    @test all(m.state.bed_mass[21:nn, 1, 1] .== bm0[21:nn])
    dz_exp = 5.0 / (rho_s * sporo)
    @test all(isapprox.(m.state.zb[10:20, 1] .- zb0[10:20], dz_exp;
                        atol = 1e-12))
    @test all(m.state.zb[1:9, 1] .== zb0[1:9])
end

@testset "bmi_inject_dmass! preserves grain information (nf=3)" begin
    m = _make_model(nf = 3)
    nf = nfractions(m.config.multifraction); nn = m.state.jmax[1]
    sed = m.config.sediment; sporo = sed.sporo1; rho_s = sed.sg * 1025.0

    # write a fraction-specific signal: only the fine fraction (k=1) at one node
    dmass = zeros(nn, nf)
    dmass[15, 1] = 8.0                  # deposit only the fines
    dmass[25, 2] = -2.0                 # erode only the mid fraction
    bm0 = copy(m.state.bed_mass[1:nn, 1, :])
    zb0 = copy(m.state.zb[1:nn, 1])
    bmi_inject_dmass!(m, dmass)

    # Per-fraction targeting is preserved (NOT proportionally rescaled)
    @test m.state.bed_mass[15, 1, 1] ≈ bm0[15, 1] + 8.0
    @test m.state.bed_mass[15, 1, 2] == bm0[15, 2]   # other fractions untouched
    @test m.state.bed_mass[15, 1, 3] == bm0[15, 3]
    @test m.state.bed_mass[25, 1, 2] ≈ bm0[25, 2] - 2.0
    @test m.state.bed_mass[25, 1, 1] == bm0[25, 1]
    @test m.state.bed_mass[25, 1, 3] == bm0[25, 3]
    # zb tracks Σ_k Δmass / (ρ_s · sporo)
    @test m.state.zb[15, 1] - zb0[15] ≈ 8.0 / (rho_s * sporo) atol = 1e-12
    @test m.state.zb[25, 1] - zb0[25] ≈ -2.0 / (rho_s * sporo) atol = 1e-12
end

@testset "bmi_inject_dmass! clips erosion at active-layer mass" begin
    m = _make_model(nf = 2)
    nn = m.state.jmax[1]; nf = nfractions(m.config.multifraction)

    avail = m.state.bed_mass[10, 1, 1]
    dmass = zeros(nn, nf)
    dmass[10, 1] = -2 * avail                       # request 2× available erosion
    bmi_inject_dmass!(m, dmass)
    @test m.state.bed_mass[10, 1, 1] ≈ 0.0          # clipped, not negative
    @test m.state.bed_mass[10, 1, 1] >= 0.0
end

@testset "bmi_inject_dmass! dimension checks" begin
    m = _make_model(nf = 2)
    nn = m.state.jmax[1]
    @test_throws Exception bmi_inject_dmass!(m, zeros(nn, 1))   # wrong nf
    @test_throws Exception bmi_inject_dmass!(m, zeros(3, 2))    # too few rows
end
