using Test, CSHORE, Logging

function _gfp_cfg(case::Symbol; transport_kw = (;), x = collect(0.0:0.5:120.0), z = nothing, nt = 5,
                  swl_amp = 0.3, solver_kw = (;), kw...)
    dx = x[2] - x[1]
    z = z === nothing ? [-4.0 + 0.05 * xi for xi in x] : z
    t = collect(0.0:1800.0:(nt - 1) * 1800.0); swl = swl_amp .* sin.(2π .* t ./ 44712.0)
    case === :original || error("unknown case $case")
    return configure(initial = InitialConditions(x = x, z = copy(z), dx = dx, dx_fine = 0.0, hardbottom_z = -6.0,
                                                 composition = BedComposition(grain_sizes = [3e-4], fractions = [1.0])),
        forcing = Forcing(time = t, hrms = fill(0.8, nt), tp = fill(7.0, nt), swl = swl),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4), transport = TransportOptions(; transport_kw...)),
        solver = Solver(; solver_kw...); kw..., mode = :extended)
end
function _gfp_run(cfg; check = nothing)
    st = CSHORE.initialize_state(cfg)
    for it in 1:(length(cfg.user.forcing.time) - 1)
        CSHORE.step_bc_window!(st, cfg, it)
        check === nothing || check(st)
    end
    return st
end
function _gfp_hash(A)
    h = 0xcbf29ce484222325
    for v in A, b in reinterpret(NTuple{8,UInt8}, Float64(v))
        h = (h ⊻ UInt64(b)) * 0x00000100000001b3
    end
    return string(h; base = 16, pad = 16)
end
function _gfp_hashes(st)
    jm = st.jmax[1]
    return (zb = _gfp_hash(st.zb[1:jm, 1]), q = _gfp_hash(st.q[1:jm, :]),
            qb_mag = _gfp_hash(st.qb_mag[1:jm, :]), bed_mass = _gfp_hash(st.bed_mass[1:jm, :, :]))
end

@testset "default transport is bit-identical to the base" begin
    golden = Dict(
        :original => (zb = "0209abf77c75d282", q = "f0a7350068a6571a", qb_mag = "30d55dbfe2b6cfc5", bed_mass = "d1370140f8bf930e"))
    ref_machine = Sys.isapple() && Sys.ARCH === :aarch64
    for c in (:original,)
        st = with_logger(NullLogger()) do; _gfp_run(_gfp_cfg(c)); end
        if ref_machine
            @test _gfp_hashes(st) == golden[c]
        else
            @test_skip _gfp_hashes(st) == golden[c]
        end
    end
    @test CSHORE.GRAVEL_D === 2.0e-3
    @test CSHORE.SizeAdaptiveTransport().gravel_threshold === 2.0e-3
end
