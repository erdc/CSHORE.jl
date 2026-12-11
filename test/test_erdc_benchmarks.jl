include(joinpath(@__DIR__, "..", "examples", "benchmarks", "erdc_usace", "compare_utils.jl"))

@testset "ERDC USACE testbed — mode = :extended" begin
    for case in CASES
        @testset "$(case.name)" begin
            r = run_and_compare(case; strict=false, mode = :extended)

            if !r.ok
                @test false
                @error "ERDC benchmark failed" case=case.name msg=r.err_msg
                continue
            end

            hrms_thresh = case.name == "GEE laboratory" ? 0.07 : 0.05
            @test r.rms_hrms  < hrms_thresh

            if case.name == "GEE laboratory"
                @test r.rms_dzb   < 0.85
                @test r.rms_umean < 0.18
            else
                @test r.rms_dzb   < (case.name == "FRF general morpho 070" ? 0.11 : 0.10)
                @test r.rms_umean < 0.16
            end
        end
    end
end

@testset "ERDC USACE testbed — default mode (cshore.f)" begin
    for case in CASES
        @testset "$(case.name)" begin
            r = run_and_compare(case; strict = false)
            @test r.ok
            r.ok || continue
            @test r.rms_hrms  < 0.01
            @test r.rms_dzb   < 0.05
            @test r.rms_umean < 0.02
        end
    end
end
