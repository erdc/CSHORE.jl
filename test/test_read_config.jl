using Test, CSHORE
@testset "read_config dispatches by path" begin
    here = @__DIR__
    a = read_config(joinpath(here, "data", "simple.infile"); mode = :extended)
    b = read_config(joinpath(here, "..", "examples", "benchmarks", "erdc_usace", "cases", "lstf.cshore"); mode = :extended)
    @test a isa CshoreConfig && b isa CshoreConfig
    @test read_config(joinpath(here, "data", "simple.infile"); fortran = true).user.solver.fortran_numerics
    @test_throws ArgumentError read_config(joinpath(here, "no_such_file.cshore"); mode = :extended)
end
