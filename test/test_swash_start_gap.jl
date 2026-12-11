@testset "swash_start_gap: swash runs when the march ends just short of the shoreline" begin
    x = collect(0.0:1.0:300.0); z = @. -5.0 + 8.0 * x / 300
    mk(gap, fn) = configure(initial = InitialConditions(x = x, z = copy(z), dx = 1.0, hardbottom_z = -10.0),
        forcing = Forcing(time = [0.0, 3600.0], hrms = [1.0, 1.0], tp = [8.0, 8.0], swl = [0.0, 0.0]),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(wf = 0.026)), solver = Solver(swash_start_gap = gap, fortran_numerics = fn), mode = :extended)
    function limit(gap, fn, short)
        cfg = mk(gap, fn); st = CSHORE.initialize_state(cfg); CSHORE.step_bc_window!(st, cfg, 1)
        js = st.jswl[1]
        st.jr = js - short; st.march_abort = 2
        CSHORE.wetdry!(st, cfg, 1, 1, 1)
        return st.jdry, st.jr, js
    end
    jd, jr, js = limit(0, false, 1); @test jd == jr && jd < js
    jd, jr, js = limit(1, false, 1); @test jd > jr && jd >= js
    jd, jr, js = limit(1, false, 3); @test jd == jr
    jd, jr, js = limit(3, false, 3); @test jd > jr
    jd, jr, js = limit(1, true, 1);  @test jd == jr
    @test_throws ArgumentError CSHORE.initialize_state(mk(-1, false))
end
