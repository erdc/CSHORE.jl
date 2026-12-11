using Test
using CSHORE
using NCDatasets
using CSHORE: run_simulation!, OptionFlags,
              MultifractionConfig, open_netcdf, write_step!, close_netcdf!,
              initialize_state, apply_initial_bathymetry!, compute_derived_constants!

@testset "NetCDF output" begin
    @testset "single-grain round trip" begin
        tmp = joinpath(mktempdir(), "sg_roundtrip.nc")
        x = collect(0.0:1.0:200.0)
        z = range(-3.0, 1.0; length=length(x)) |> collect
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z)),
            forcing = Forcing(time = [0.0, 3600.0], tp = [6.0, 6.0], hrms = [0.5, 0.5], swl = [0.0, 0.0]),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), morphodynamic = false), mode = :extended
        )
        state = run_simulation!(cfg; outdir=dirname(tmp), outfile=basename(tmp))
        @test isfile(tmp)

        NCDataset(tmp, "r") do ds
            @test Int(ds.dim["x"]) == length(x)
            @test Int(ds.dim["time"]) == 2
            @test Int(ds.dim["fraction"]) == 1
            @test Int(ds.dim["layer"]) == 3

            @test ds.attrib["Conventions"] == "CF-1.10"
            @test occursin("CSHORE.jl", ds.attrib["source"])

            @test ds["time"].var[1] == 0.0
            @test ds["time"].var[2] ≈ 3600.0 atol=1e-6
            @test ds["time"].attrib["units"] == "s" && !haskey(ds["time"].attrib, "calendar")
            @test !haskey(ds.attrib, "sediment_d50_m") && !haskey(ds.attrib, "sediment_porosity")
            @test eltype(ds["time"][:]) == Float64 && ds["time"][2] ≈ 3600.0

            @test ds["x"][:] ≈ x

            @test ds["zb"][:, 1] ≈ z atol=1e-9
            @test ds["zb"][:, 2] ≈ z atol=1e-9

            @test all(ds["hrms"][:, 2] .≥ 0)
            @test any(ds["hrms"][:, 2] .> 0.1)
            @test ds["hrms"].attrib["units"] == "m"

            @test !haskey(ds, "bed_mass")
            @test !haskey(ds, "d50_surface")
        end
    end

    @testset "multifraction round trip" begin
        tmp = joinpath(mktempdir(), "mf_roundtrip.nc")
        x = collect(0.0:1.0:200.0)
        z = range(-3.0, 1.0; length=length(x)) |> collect
        mf = MultifractionConfig(
            grain_sizes=[0.15e-3, 0.25e-3, 0.50e-3],
            nlayers=3, layer_thickness=0.1, porosity=0.4,
            initial_fractions=[0.3, 0.5, 0.2],
            use_size_dependent_shields=true,
        )
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z), composition = BedComposition(grain_sizes = [0.15e-3, 0.25e-3, 0.50e-3], nlayers = 3, layer_thickness = 0.1, porosity = 0.4, fractions = [0.3, 0.5, 0.2])),
            forcing = Forcing(time = collect(range(0.0, 86400.0; length=25)), tp = fill(6.0, 25), hrms = fill(0.5, 25), swl = fill(0.0, 25)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3), transport = TransportOptions(size_dependent_shields = true)), mode = :extended
        )
        state = run_simulation!(cfg; outdir=dirname(tmp), outfile=basename(tmp))
        @test isfile(tmp)

        NCDataset(tmp, "r") do ds
            @test Int(ds.dim["fraction"]) == 3
            @test Int(ds.dim["time"]) == 25
            @test ds.attrib["sediment_d50_m"] == 0.3e-3
            @test haskey(ds, "bed_mass")
            @test haskey(ds, "d50_surface")

            @test ds["fraction"][:] ≈ [0.15e-3, 0.25e-3, 0.50e-3]

            @test size(ds["bed_mass"]) == (length(x), 3, 3, 25)

            total_init = 2650 * 0.6 * 0.1
            j = 100
            @test sum(ds["bed_mass"][j, 1, :, 1]) ≈ total_init atol=1e-6
            @test ds["bed_mass"][j, 1, 1, 1] / total_init ≈ 0.3 atol=1e-9
            @test ds["bed_mass"][j, 1, 2, 1] / total_init ≈ 0.5 atol=1e-9
            @test ds["bed_mass"][j, 1, 3, 1] / total_init ≈ 0.2 atol=1e-9

            @test sum(ds["bed_mass"][j, 2, :, 1]) ≈ total_init atol=1e-6
            @test sum(ds["bed_mass"][j, 3, :, 1]) ≈ total_init atol=1e-6

            expected_d50 = 0.3 * 0.15e-3 + 0.5 * 0.25e-3 + 0.2 * 0.50e-3
            @test ds["d50_surface"][j, 1] ≈ expected_d50 atol=1e-9

            @test ds["d50_bulk"][j, 1] ≈ expected_d50 atol=1e-9

            jmax = state.jmax[1]
            @test ds["zb"][1:jmax, end] ≈ state.zb[1:jmax, 1] atol=1e-9

            @test size(ds["qbx"]) == (length(x), 3, 25)
            @test any(ds["qbx"][:, :, end] .!= 0)
        end
    end

    @testset "output_interval_s decimation" begin
        tmp = joinpath(mktempdir(), "decimated.nc")
        x = collect(0.0:1.0:100.0)
        z = range(-3.0, 1.0; length=length(x)) |> collect
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = copy(z)),
            forcing = Forcing(time = collect(range(0.0, 86400.0; length=25)), tp = fill(6.0, 25), hrms = fill(0.5, 25), swl = fill(0.0, 25)),
            bed = Bed(friction = 0.002, sediment = SedimentConfig(d50=0.3e-3)), mode = :extended
        )
        run_simulation!(cfg; outdir=dirname(tmp), outfile=basename(tmp),
                         output_interval_s=4 * 3600.0)
        NCDataset(tmp, "r") do ds
            @test Int(ds.dim["time"]) == 7
            @test ds["time"].var[1] == 0.0
            @test ds["time"].var[end] ≈ 86400.0 atol=1.0
            ts = ds["time"].var[:]
            diffs = diff(ts)
            @test all(diffs .≥ 4 * 3600.0 - 1e-6)
        end
    end

    @testset "no output when outfile=nothing" begin
        x = collect(0.0:1.0:50.0)
        z = range(-2.0, 0.5; length=length(x)) |> collect
        cfg = configure(
            initial = InitialConditions(allow_unbounded = true, dx = 1.0, x = x, z = z),
            forcing = Forcing(time = [0.0, 3600.0], tp = [6.0, 6.0], hrms = [0.5, 0.5], swl = [0.0, 0.0]),
            bed = Bed(sediment = SedimentConfig(wf = 0.026), friction = 0.002), mode = :extended
        )
        tmpdir = mktempdir()
        state = run_simulation!(cfg; outdir=tmpdir)
        @test state isa CshoreState
        @test isempty(readdir(tmpdir))
    end
end

@testset "NetCDF output from a worker thread prints no HDF5 diagnostics" begin
    d = mktempdir()
    script = """
        using CSHORE
        x = collect(0.0:2.0:100.0)
        cfg = configure(initial = InitialConditions(x = x, z = -3.0 .+ 0.04 .* x, dx = 2.0),
                        forcing = Forcing(time = [0.0, 3600.0], hrms = [0.5, 0.5], tp = [6.0, 6.0], swl = [0.0, 0.0]),
                        bed = Bed(friction = 0.015, morphodynamic = false))
        Threads.@threads :static for i in 1:2
            run_simulation!(cfg; outdir = ARGS[1], outfile = "m\$i.nc")
        end
        """
    cmd = `$(Base.julia_cmd()) --threads=2 --startup-file=no --project=$(Base.active_project()) -e $script $d`
    err = IOBuffer()
    run(pipeline(cmd; stdout = devnull, stderr = err))
    @test isfile(joinpath(d, "m1.nc")) && isfile(joinpath(d, "m2.nc"))
    @test !occursin("HDF5-DIAG", String(take!(err)))
end
