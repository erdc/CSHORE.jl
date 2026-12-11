function _thermal_nbs_state(; dx_fine, Q = nothing, R = nothing)
    x, z = beach_dune_profile(dune_height = 3.0, upland_elev = 2.5)
    t = collect(0.0:3600.0:6 * 3600.0); nt = length(t)
    Qv = Q === nothing ? nbs_thermosyphon(x; x_start = 632.0, x_end = 650.0) : Q
    Rv = R === nothing ? nbs_sod_insulation(x; x_start = 635.0, x_end = 660.0) : R
    cfg = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, dx_fine = dx_fine, hardbottom_z = -10.0),
                    forcing = Forcing(time = t, hrms = fill(1.0, nt), tp = fill(8.0, nt), swl = fill(0.5, nt),
                                      thermal = ThermalForcing(time = t, T_air = fill(5.0, nt), T_water = fill(2.0, nt))),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)),
                    thermal = Thermal(Q_thermosyphon = Qv, R_insulation = Rv), mode = :extended)
    return x, initialize_state(cfg)
end

_extent(xb, v, thr) = (xb[findfirst(>(thr), v)], xb[findlast(>(thr), v)])

@testset "thermal NBS arrays: same extent on uniform and band grids" begin
    x, su = _thermal_nbs_state(dx_fine = 0.0)
    _, sb = _thermal_nbs_state(dx_fine = 0.1)
    nu, nb = su.jmax[1], sb.jmax[1]
    @test nb > nu + 100
    @test sb.xb[findfirst(j -> sb.xb[j + 1] - sb.xb[j] < 0.2, 1:nb-1)] < 630.0
    qu = su.thermal.Q_thermosyphon[1:nu]; qb = sb.thermal.Q_thermosyphon[1:nb]
    ru = su.thermal.R_insulation[1:nu];   rb = sb.thermal.R_insulation[1:nb]
    eu = _extent(su.xb[1:nu], qu, 1.0); eb = _extent(sb.xb[1:nb], qb, 1.0)
    @test abs(eu[1] - eb[1]) <= 1.0 && abs(eu[2] - eb[2]) <= 1.0
    eu = _extent(su.xb[1:nu], ru, 0.5); eb = _extent(sb.xb[1:nb], rb, 0.5)
    @test abs(eu[1] - 635.0) <= 1.0 && abs(eu[2] - 660.0) <= 1.0
    @test abs(eu[1] - eb[1]) <= 1.0 && abs(eu[2] - eb[2]) <= 1.0
    @test maximum(qb) ≈ maximum(qu) rtol = 0.05
    @test qu == nbs_thermosyphon(x; x_start = 632.0, x_end = 650.0)
    _, sn = _thermal_nbs_state(dx_fine = 0.1, Q = nbs_thermosyphon(sb.xb[1:nb]; x_start = 632.0, x_end = 650.0))
    @test sn.thermal.Q_thermosyphon[1:nb] == nbs_thermosyphon(sb.xb[1:nb]; x_start = 632.0, x_end = 650.0)
    @test_throws DimensionMismatch _thermal_nbs_state(dx_fine = 0.1, Q = ones(17))
end
