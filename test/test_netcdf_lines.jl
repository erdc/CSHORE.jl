using Test, CSHORE, NCDatasets

struct _GrabLines
    d::Dict{Tuple{Int,Int},NamedTuple}
end
function CSHORE.write_fortran_output!(g::_GrabLines, state::CSHORE.CshoreState, config::CSHORE.CshoreConfig,
                                      itime::Int, l::Int)
    jr = state.jr
    g.d[(itime, l)] = (jr = jr, h = state.h[1:jr], hrms = state.hrms[1:jr], umean = state.umean[1:jr],
                       qbreak = state.qbreak[1:jr], zb = state.zb[1:state.jmax[l], l], qotf = state.qotf)
    return nothing
end

@testset "NetCDF lines and fill" begin
    @testset "multi-line run: every line written from its own arrays" begin
        x = collect(0.0:1.0:80.0)
        zf(dz) = [-3.0 + 4.0 * xi / 80 + dz * xi / 80 for xi in x]
        t = collect(0.0:1800.0:3 * 3600.0); nt = length(t)
        f = Forcing(time = t, hrms = fill(0.6, nt), tp = fill(6.0, nt), swl = zeros(nt), wang = fill(15.0, nt))
        L3 = [CrossShoreLine(x = x, z = zf(0.0), y = 0.0, angle = 0.0),
              CrossShoreLine(x = x, z = zf(0.6), y = 30.0, angle = 5.0),
              CrossShoreLine(x = x[1:end-5], z = zf(-0.4)[1:end-5], y = 70.0, angle = -5.0)]
        cfg = configure(initial = InitialConditions(x = x, z = zf(0.0), dx = 1.0, hardbottom_z = -3.5, lines = L3),
                        forcing = f, bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4)),
                        hydro = Hydrodynamics(angle = true), mode = :extended)
        path = joinpath(mktempdir(), "ml.nc")
        st = initialize_state(cfg)
        g = _GrabLines(Dict{Tuple{Int,Int},NamedTuple}())
        w = open_netcdf(path, cfg, st)
        write_step!(w, st, st.time)
        for it in 1:nt-1
            step_bc_window!(st, cfg, it; fortran_output = g)
            write_step!(w, st, st.time)
        end
        close_netcdf!(w)
        jm = st.jmax
        @test jm[3] < jm[1]
        NCDataset(path) do ds
            @test Int(ds.dim["line"]) == 3
            @test Int(ds.dim["x"]) == maximum(jm)
            @test ds["x"][:] == st.xb[1:maximum(jm)]
            @test size(ds["h"]) == (maximum(jm), 3, nt)
            @test size(ds["runup_x"]) == (3, nt)
            for it in 1:nt-1, l in 1:3
                c = g.d[(it, l)]
                @test ds["zb"][1:jm[l], l, it + 1] == c.zb
                @test ds["h"][1:c.jr, l, it + 1] == c.h
                @test ds["hrms"][1:c.jr, l, it + 1] == c.hrms
                @test ds["umean"][1:c.jr, l, it + 1] == c.umean
                @test ds["qbreak"][1:c.jr, l, it + 1] == c.qbreak
                @test ds["overtopping_flux"][l, it + 1] == c.qotf
            end
            @test all(isnan, ds["zb"][jm[3]+1:end, 3, :])
            @test all(isnan, ds["h"][jm[3]+1:end, 3, :])
            @test ds["h"][1:5, 1, end] != ds["h"][1:5, 2, end]
        end
        s2 = run_simulation!(cfg; outdir = dirname(path), outfile = "ml2.nc")
        NCDataset(joinpath(dirname(path), "ml2.nc")) do ds
            for l in 1:3
                @test ds["zb"][1:jm[l], l, end] == s2.zb[1:jm[l], l]
            end
        end
    end

    @testset "hydrodynamics landward of the window's last computed node are fill" begin
        x = collect(0.0:1.0:200.0); z = [xi < 150 ? -3.0 + 3.0 * xi / 150 : 0.06 * (xi - 150) for xi in x]
        t = collect(0.0:3600.0:4 * 3600.0); nt = length(t)
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 1.0, allow_unbounded = true),
                        forcing = Forcing(time = t, hrms = fill(0.6, nt), tp = fill(7.0, nt),
                                          swl = [1.5, 1.5, -0.5, -0.5, -0.5]),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 3.0e-4), morphodynamic = false))
        d = mktempdir()
        st = run_simulation!(cfg; outdir = d, outfile = "fill.nc")
        jm = st.jmax[1]; jr = st.jr; jd = max(st.jr, st.jdry)
        @test jd < jm - 10
        NCDataset(joinpath(d, "fill.nc")) do ds
            for v in ("h", "hrms", "wsetup", "sigma", "umean", "ustd", "vmean")
                a = ds[v][:, end]
                @test all(isfinite, a[1:jd]) && all(isnan, a[jd+1:jm])
                @test all(isnan, ds[v][:, 1])
            end
            @test ds["h"][1:jd, end] == st.h[1:jd]
            @test ds["qbreak"][1:jr, end] == st.qbreak[1:jr] && all(isnan, ds["qbreak"][jr+1:jm, end])
            @test all(isfinite, ds["zb"][:, :]) && all(isfinite, ds["q_total"][:, end])
            @test any(isfinite, ds["h"][jd+1:jm, 2])
        end
    end
end
