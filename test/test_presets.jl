using Test, CSHORE
@testset "quick_run presets" begin
    st = quick_run(profile = :planar_beach, sediment = :medium_sand, waves = :constant, duration_days = 0.05)
    @test st.jmax[1] > 10 && !any(isnan, st.zb[1:st.jmax[1], 1])
    @test st.time > 0
    d = mktempdir()
    st2 = quick_run(profile = :beach_dune, sediment = :fine_sand, waves = :storm, duration_days = 0.1,
                    outfile = joinpath(d, "q.nc"))
    @test isfile(joinpath(d, "q.nc")) && st2.jmax[1] > 10
end
