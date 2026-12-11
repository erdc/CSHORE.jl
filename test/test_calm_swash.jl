@testset "calm windows: no swash bore in still water" begin
    x = collect(0.0:1.0:600.0); z = @. -5.0 + 6.0 * x / 600
    mk(fn) = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0),
        forcing = Forcing(time = [0.0, 3600.0], hrms = [0.3, 0.3], tp = [6.0, 6.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.015, morphodynamic = false), solver = Solver(fortran_numerics = fn), mode = :extended)
    for fn in (false, true)
        cfg = mk(fn)
        st = CSHORE.initialize_state(cfg); CSHORE.step_bc_window!(st, cfg, 1)
        st.jr = 50; st.march_abort = 1
        CSHORE.wetdry!(st, cfg, 1, 1, 1)
        if !fn
            @test st.jwd == 51
            js = st.jswl[1]
            @test all(st.sigwd[51:js] .== 0.0)
            @test st.hwd[200] ≈ st.swldep[200, 1] + st.wsetup[50] atol = 1e-12
            @test st.jdry >= js
        else
            @test st.jwd == 50
        end
    end
end
