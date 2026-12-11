using Test, CSHORE

@testset "fine-grid scarp toe does not stall" begin
    R = CSHORE._rebuild
    b0 = read_infile(joinpath(@__DIR__, "data", "scarp_stall.infile"); strict = false, mode = :extended).user
    u = R(b0; initial = R(b0.initial; dx_fine = 0.1, refine = :manual, refine_x0 = 60.0,
                          refine_x1 = 88.0, transition_length = 5.0),
        bed = R(b0.bed; slopes = R(b0.bed.slopes; tanphi_dry = 1.732)),
        numerics = R(b0.numerics; max_dzb_per_step = 0.02))
    cfg = CSHORE._construct(u)
    st = CSHORE.initialize_state(cfg)
    for it in 1:2
        CSHORE.step_bc_window!(st, cfg, it)
    end
    j = st.jmax[1]
    @test abs(CSHORE.mass_budget_terms(st, cfg, 1).residual) < 1e-9
    @test maximum(abs.(st.dzb_debt[1:j, 1])) < 1e-9
end
