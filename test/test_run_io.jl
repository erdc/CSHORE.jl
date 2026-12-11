using Test, CSHORE, NCDatasets
import BasicModelInterface as BMI

@testset "run and BMI I/O" begin
    x = collect(0.0:1.0:100.0); z = collect(range(-3.0, 1.0; length = length(x)))
    bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = 0.3e-3))
    ic = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true)
    mk(t; mode = :extended, lab = false) = configure(initial = ic, bed = bed, mode = mode,
        forcing = Forcing(time = t, hrms = fill(0.5, length(t)), tp = fill(6.0, length(t)),
                          swl = fill(0.0, length(t)), lab_units = lab))

    @testset "a failing fortran_output does not leave the NetCDF file open" begin
        d = mktempdir(); blocker = joinpath(d, "notadir"); write(blocker, "x")
        @test_throws Exception run_simulation!(mk([0.0, 3600.0]); outdir = d, outfile = "out.nc",
                                               fortran_output = joinpath(blocker, "fo"))
        @test (NCDataset(close, joinpath(d, "out.nc"), "c"); true)
    end

    @testset "BMI writes NetCDF under NETCDF_IO_LOCK" begin
        d = mktempdir()
        m = CSHORE.CshoreBMI(mk([0.0, 3600.0, 7200.0]); outdir = d, outfile = "b.nc")
        lock(CSHORE.NETCDF_IO_LOCK)
        tk = @async BMI.update(m)
        sleep(1.0)
        blocked = !istaskdone(tk)
        unlock(CSHORE.NETCDF_IO_LOCK)
        wait(tk)
        @test blocked
        lock(CSHORE.NETCDF_IO_LOCK)
        tk = @async BMI.finalize(m)
        sleep(1.0)
        blocked = !istaskdone(tk)
        unlock(CSHORE.NETCDF_IO_LOCK)
        wait(tk)
        @test blocked
    end

    @testset "the clock starts at the first forcing time" begin
        t = [86400.0, 90000.0, 93600.0]
        d = mktempdir()
        st = run_simulation!(mk(t); outdir = d, outfile = "t.nc", output_interval_s = 7200.0)
        @test NCDataset(ds -> ds["time"].var[:], joinpath(d, "t.nc")) == [86400.0, 93600.0]
        @test initialize_state(mk(t)).time == 86400.0
        z0 = run_simulation!(mk(t .- 86400.0))
        @test st.zb[1:st.jmax[1], 1] ≈ z0.zb[1:z0.jmax[1], 1] atol = 1e-9
        m = CSHORE.CshoreBMI(mk(t))
        @test BMI.get_start_time(m) == BMI.get_current_time(m) == 86400.0
        BMI.update(m)
        @test BMI.get_current_time(m) == 90000.0
        @test BMI.get_end_time(m) == 93600.0
        err = try initialize_state(mk(t; mode = :cshore_f)); nothing catch e; e end
        @test err isa ArgumentError && occursin("start", err.msg)
        @test initialize_state(mk(t .- 86400.0; mode = :cshore_f)).time == 0.0
    end

    @testset "BMI runs the windows run_simulation! runs" begin
        for (t, lab, iv) in (([0.0, 600.0, 1200.0], true, 0.0), ([0.0, 3600.0, 7200.0, 10800.0], false, 7200.0),
                             ([0.0, 3600.0, 7200.0], false, 0.0))
            for mode in (:cshore_f, :extended)
                d = mktempdir()
                ref = run_simulation!(mk(t; mode, lab); outdir = d, outfile = "r.nc", output_interval_s = iv)
                m = CSHORE.CshoreBMI(mk(t; mode, lab); outdir = d, outfile = "b.nc", output_interval_s = iv)
                @test BMI.get_end_time(m) == ref.time
                BMI.update_until(m, BMI.get_end_time(m))
                @test BMI.get_current_time(m) == ref.time
                @test m.itime == ref.itime
                @test_throws ErrorException BMI.update(m)
                @test m.state.zb[1:ref.jmax[1], 1] == ref.zb[1:ref.jmax[1], 1]
                BMI.finalize(m)
                tr, zr = NCDataset(ds -> (ds["time"].var[:], ds["zb"][:, :]), joinpath(d, "r.nc"))
                tb, zbm = NCDataset(ds -> (ds["time"].var[:], ds["zb"][:, :]), joinpath(d, "b.nc"))
                @test tb == tr
                @test zbm == zr
            end
        end
    end
end

@testset "extended runs do not depend on the start time" begin
    for case in ("ipond", "perm_igmild")
        c = read_infile(joinpath(@__DIR__, "data", "fortran_flags", case * ".infile"); strict = false, mode = :extended)
        u = c.user
        us = CSHORE._rebuild(u; forcing = CSHORE._rebuild(u.forcing; time = u.forcing.time .+ 86400.0))
        a = run_simulation!(CSHORE._construct(u); outdir = mktempdir())
        b = run_simulation!(CSHORE._construct(us); outdir = mktempdir())
        jm = a.jmax[1]
        @test maximum(abs.(a.zb[1:jm, 1] .- b.zb[1:jm, 1])) < 1e-7
    end
end

@testset "NetCDF output is compressed" begin
    x = collect(0.0:2.0:200.0); z = [-4.0 + 0.05 * xi for xi in x]; t = collect(0.0:3600.0:4 * 3600.0)
    cfg = configure(initial = InitialConditions(x = x, z = z, dx = 2.0, hardbottom_z = -8.0),
                    forcing = Forcing(time = t, hrms = fill(0.8, 5), tp = fill(8.0, 5), swl = zeros(5)),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3e-4)), mode = :extended)
    d = mktempdir(); run_simulation!(cfg; outdir = d, outfile = "o.nc")
    NCDataset(joinpath(d, "o.nc")) do ds
        for v in ("zb", "hrms", "h", "runup_x")
            @test NCDatasets.deflate(ds[v])[2]
        end
    end
end
