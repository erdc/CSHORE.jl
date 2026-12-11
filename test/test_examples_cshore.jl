using Test, CSHORE

function _cfg_diff(a, b, path = "user", out = String[])
    if typeof(a) != typeof(b)
        push!(out, "$path: $(typeof(a)) vs $(typeof(b))")
    elseif a isa AbstractArray
        isequal(a, b) || push!(out, path)
    elseif a isa Union{Number,Symbol,AbstractString,Nothing,Function} || isempty(fieldnames(typeof(a)))
        isequal(a, b) || push!(out, "$path: $a vs $b")
    else
        for f in fieldnames(typeof(a))
            _cfg_diff(getfield(a, f), getfield(b, f), "$path.$f", out)
        end
    end
    return out
end

@testset "examples/**/*.cshore" begin
    root = joinpath(@__DIR__, "..", "examples")
    files = String[]
    for (dir, _, fs) in walkdir(root), f in fs
        endswith(f, ".cshore") && push!(files, joinpath(dir, f))
    end
    @test !isempty(files)
    for p in files
        rel = relpath(p, root)
        @testset "$rel" begin
            cfg = @test_logs min_level = Base.CoreLogging.Warn CSHORE.read_cshorejl(p; mode = :extended)
            @test cfg isa CshoreConfig
            infile = joinpath(dirname(p), splitext(basename(p))[1] * ".infile")
            isfile(infile) || (infile = joinpath(dirname(p), "infile"))
            if isfile(infile)
                d = _cfg_diff(cfg.user, read_infile(infile; mode = :extended).user)
                isempty(d) || @info "$rel differs from its infile at" d
                @test isempty(d)
            end
        end
    end
end
