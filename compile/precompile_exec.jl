#==============================================================================
precompile_exec.jl — Representative workload traced by PackageCompiler.

Anything executed here gets baked into the sysimage, so the compiled binary
starts up with the hot paths already specialized. Keep it small but exercise:
  • config construction (preset → CshoreConfig)
  • initialize_state + apply_initial_bathymetry!
  • the inner step_bc_window! loop (waves + hydro + sediment + Exner)
  • NetCDF writer open/write/close
  • the .cshore TOML reader

Each block is wrapped in a try/catch so a single failing path doesn't tank
the whole build — PackageCompiler still gets useful tracing data from the
calls that succeed before the throw.
==============================================================================#

using CSHORE

mktempdir() do dir
    cd(dir) do
        # 1. Preset → run_simulation! (covers initialize_state, driver, NetCDF I/O)
        # Use duration_days=1.0 (86400 s) and hourly output so the time grid
        # has plenty of samples — workloads shorter than the output interval
        # can trip range()/linspace edge cases in the writer.
        try
            x, z = CSHORE.planar_beach()
            mf   = CSHORE.sediment_medium_sand()
            wf   = CSHORE.constant_waves(; duration_days=1.0)
            config = CSHORE.build_config(; bathymetry_x=x, bathymetry_z=z,
                                           multifraction=mf, dx=1.0, wf...)
            run_simulation!(config; outdir=dir, outfile="precompile.nc",
                            output_interval_s=3600.0)
            @info "precompile_exec: run_simulation! (preset) — OK"
        catch e
            @warn "precompile_exec: run_simulation! (preset) failed — continuing" exception=(e, catch_backtrace())
        end

        # 2. .cshore TOML reader path
        try
            x, _ = CSHORE.planar_beach()
            _, z = CSHORE.planar_beach()
            bathy_path = joinpath(dir, "bathy.csv")
            open(bathy_path, "w") do io
                write(io, "x,z\n")
                for (xi, zi) in zip(x, z)
                    write(io, string(xi, ",", zi, "\n"))
                end
            end
            waves_path = joinpath(dir, "waves.csv")
            open(waves_path, "w") do io
                write(io, "time,hrms,tp,swl\n")
                write(io, "0,1.0,8.0,0.0\n")
                write(io, "43200,1.0,8.0,0.0\n")
                write(io, "86400,1.0,8.0,0.0\n")
            end
            toml_path = joinpath(dir, "precompile.cshore")
            open(toml_path, "w") do io
                write(io, """
                [grid]
                dx = 1.0

                [bathymetry]
                file = "bathy.csv"

                [boundary]
                bc_file = "waves.csv"

                [sediment]
                d50 = 3e-4
                """)
            end
            cfg2 = read_cshorejl(toml_path)
            run_simulation!(cfg2; outdir=dir, outfile="precompile_toml.nc",
                            output_interval_s=3600.0)
            @info "precompile_exec: read_cshorejl + run_simulation! — OK"
        catch e
            @warn "precompile_exec: TOML path failed — continuing" exception=(e, catch_backtrace())
        end
    end
end

@info "precompile_exec: done"
