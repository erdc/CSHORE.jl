using Test, CSHORE

const _FOUT_DIR = joinpath(@__DIR__, "data", "fortran_output")

function _fortran_output_run(case)
    meta = Dict{Symbol,Any}()
    cfg = read_infile(joinpath(_FOUT_DIR, case, "infile"); strict = false, fortran = true, meta = meta)
    out = mktempdir()
    run_simulation!(cfg; outdir = mktempdir(), fortran_output = out, fortran_meta = meta)
    return out
end

function _fortran_file_diff(a::AbstractString, b::AbstractString)
    la = readlines(a); lb = readlines(b)
    length(la) == length(lb) || return (false, Inf)
    dmax = 0.0
    for (x, y) in zip(la, lb)
        x == y && continue
        length(x) == length(y) || return (false, Inf)
        tx = split(x); ty = split(y)
        length(tx) == length(ty) || return (false, Inf)
        for (p, q) in zip(tx, ty)
            p == q && continue
            vp = tryparse(Float64, p); vq = tryparse(Float64, q)
            (vp === nothing || vq === nothing) && return (false, Inf)
            dmax = max(dmax, abs(vp - vq))
        end
    end
    return (true, dmax)
end

@testset "cshore.f output files" begin
    @testset "Fortran edit descriptors" begin
        @test CSHORE._fF(0.5, 17, 9) == "      0.500000000"
        @test CSHORE._fF(-0.00001, 10, 3) == "    -0.000"
        @test CSHORE._fF(0.5, 4, 3) == ".500"
        @test CSHORE._fF(12345.6, 5, 1) == "*****"
        @test CSHORE._fI(42, 8) == "      42"
        @test CSHORE._fE(1.294e-3, 11, 4) == " 0.1294E-02"
        @test CSHORE._fE(-25.0, 11, 4) == "-0.2500E+02"
    end
    for (case, tol) in (("base", 0.0), ("angle", 0.0))
        out = _fortran_output_run(case)
        @testset "$case" begin
            for f in sort(readdir(joinpath(_FOUT_DIR, case)))
                f == "infile" && continue
                same, d = _fortran_file_diff(joinpath(_FOUT_DIR, case, f), joinpath(out, f))
                @test same
                @test d <= tol
            end
            @test isfile(joinpath(out, "OMESSG"))
        end
    end
    @testset "lab units: every window is written" begin
        cfg = read_infile(joinpath(@__DIR__, "data", "quan_iveg1.infile"); strict = false, fortran = true)
        out = mktempdir()
        run_simulation!(cfg; outdir = mktempdir(), fortran_output = out)
        ts = [parse(Float64, split(l)[2]) for l in readlines(joinpath(out, "OTIMSE"))]
        @test length(ts) == 11
        @test ts[end] == 4200.0
    end
end
