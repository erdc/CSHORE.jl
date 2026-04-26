#==============================================================================
test_erdc_benchmarks.jl — ERDC USACE testbed regression suite.

Runs each of the 8 standard benchmark cases through Julia CSHORE and compares
against pre-computed FORTRAN CSHORE_USACE reference outputs.  The tests are
organized as a single @testset so they appear under the parent "CSHORE.jl"
suite in the standard test report.

Pass/fail thresholds (RMS errors):
  Hrms  < 0.05 m   — wave height
  Δzb   < 0.10 m   — bed-level change
  umean < 0.15 m/s — mean cross-shore velocity
  setup              skipped (threshold loose; SWL extraction is approximate
                     for field cases with time-varying tide)
==============================================================================#

include(joinpath(@__DIR__, "..", "examples", "benchmarks", "erdc_usace", "compare_utils.jl"))

@testset "ERDC USACE testbed" begin
    for case in CASES
        @testset "$(case.name)" begin
            r = run_and_compare(case; strict=false)

            if !r.ok
                @test false  # surface the error message
                @error "ERDC benchmark failed" case=case.name msg=r.err_msg
                continue
            end

            @test r.rms_hrms  < 0.05   # RMS Hrms (m)
            @test r.rms_dzb   < 0.10   # RMS Δzb  (m)
            @test r.rms_umean < 0.15   # RMS umean (m/s)
        end
    end
end
