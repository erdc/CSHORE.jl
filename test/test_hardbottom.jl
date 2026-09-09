#==============================================================================
test_hardbottom.jl — non-erodible substrate (ISEDAV) end-to-end.

Guards three failure modes that all shipped silently at some point:

  1. read_infile parsed the NPINP hardbottom block and then DROPPED it, so
     every ISEDAV infile ran with no constraint at all.
  2. bedlm was not derived from the ISEDAV sign (FORTRAN: >=1 -> 1.0,
     -1 -> 0.0).
  3. Under sediment_scheme=:conservative the face-flux supply limiter must
     make the hardbottom clamp unreachable — i.e. it must inject exactly
     zero volume.

Case: plane 1:50 slope, Hrms0 2.5 m, 6 h, with a non-erodible layer only
5 cm below the initial bed over x = 300-430 m, so the constraint binds.
==============================================================================#

@testset "hardbottom (ISEDAV) end-to-end" begin
    infile = joinpath(@__DIR__, "data", "hardbottom_infile")
    @test isfile(infile)
    cfg = read_infile(infile; strict=false)

    # (1) the hardbottom must actually reach the config
    @test cfg.options.isedav == 1
    zh = cfg.bathymetry.zhinp
    @test !isempty(zh)
    @test count(isfinite, zh) == cfg.bathymetry.nbinp[1]

    # it must describe the thin band we asked for
    x  = cfg.bathymetry.xbinp[:, 1]
    zb = cfg.bathymetry.zbinp[:, 1]
    band = findall(j -> 300.0 <= x[j] <= 430.0, 1:cfg.bathymetry.nbinp[1])
    thick_band = [zb[j] - zh[j, 1] for j in band]
    @test maximum(thick_band) < 0.06        # ~5 cm cover
    @test minimum(thick_band) > 0.04

    # (2) bedlm follows the ISEDAV sign on the infile path
    @test cfg.sediment.bedlm == 1.0

    # (3) run it: the bed may never go below the hardbottom, and under the
    #     conservative scheme the clamp must inject nothing.
    cfg_c = CshoreConfig(; (f => (f === :sediment_scheme ? :conservative :
                                  f === :multifraction ?
                                      MultifractionConfig(;
                                          (g => (g === :pickup_smoother ? false :
                                                 getfield(cfg.multifraction, g))
                                           for g in fieldnames(MultifractionConfig))...) :
                                  getfield(cfg, f))
                            for f in fieldnames(CshoreConfig))...)
    st = run_simulation!(cfg_c)
    n  = st.jmax[1]
    penetration = minimum(st.zb[j, 1] - st.zb_hard[j, 1]
                          for j in 1:n if isfinite(st.zb_hard[j, 1]))
    @test penetration > -1e-9                      # never below the hardbottom
    @test st.hardbottom_injected == 0.0            # clamp never fired
end

@testset "runup statistics in NetCDF" begin
    # R2% etc. are computed in QORATE's ICALL=1 block; before this they had
    # no output path at all — reachable only from the live state object.
    infile = joinpath(@__DIR__, "..", "examples", "benchmarks", "erdc_usace",
                      "cases", "frf_runup_2", "infile")
    if isfile(infile)
        cfg = read_infile(infile; strict=false)
        tmp = mktempdir()
        run_simulation!(cfg; outdir=tmp, outfile="r.nc", output_interval_s=3600.0)
        NCDatasets.NCDataset(joinpath(tmp, "r.nc")) do ds
            for v in ("runup_R2p", "runup_R1p", "runup_R13",
                      "twl_R2p", "twl_R1p", "twl_R13",
                      "runup_kappa", "overtopping_probability")
                @test haskey(ds, v)
            end
            r2p = filter(isfinite, collect(skipmissing(ds["runup_R2p"][:])))
            r13 = filter(isfinite, collect(skipmissing(ds["runup_R13"][:])))
            r1p = filter(isfinite, collect(skipmissing(ds["runup_R1p"][:])))
            @test !isempty(r2p)
            # exceedance ordering must hold: R1/3 <= R2% <= R1%
            @test all(r13 .<= r2p .+ 1e-9)
            @test all(r2p .<= r1p .+ 1e-9)
            # R2% is the RUNUP COMPONENT (excursion above SWL), so it is
            # >= 0 by definition. The elevation relative to datum is the
            # separate twl_* group, and TWL - runup must recover the SWL.
            @test all(r2p .>= 0.0)
            @test all(isfinite, r2p)
            twl = filter(isfinite, collect(skipmissing(ds["twl_R2p"][:])))
            @test length(twl) == length(r2p)
            # TWL - runup recovers the SWL, but ONLY where the runup was not
            # clamped at zero (there twl - 0 = twl, not the SWL).
            unclamped = findall(>(0.0), r2p)
            @test !isempty(unclamped)
            swl_back = twl[unclamped] .- r2p[unclamped]
            # This case has a time-varying tide, so the recovered SWL must
            # track the boundary SWL series rather than be constant: every
            # recovered value has to be one of the prescribed swlbc values.
            swlbc = cfg.boundary.swlbc
            @test all(any(abs(sb - s) < 1e-6 for s in swlbc) for sb in swl_back)
        end

        # opt-out must actually omit them
        tmp2 = mktempdir()
        run_simulation!(cfg; outdir=tmp2, outfile="r2.nc",
                        output_interval_s=3600.0, write_runup_stats=false)
        NCDatasets.NCDataset(joinpath(tmp2, "r2.nc")) do ds
            @test !haskey(ds, "runup_R2p")
        end
    end
end
