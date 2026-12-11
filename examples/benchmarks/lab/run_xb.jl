using CSHORE, Printf
D = joinpath(ARGS[1], "examples/benchmarks/xbeach/data"); out = ARGS[2]; mode = length(ARGS) > 2 ? ARGS[3] : "default"
for (name, pf) in (("Boers_1C", "params_BOI.txt"), ("GWK98_F1", "params_F1.txt"), ("DUROS_7000308", "params.txt"))
    try
        cfg = read_xbeach_params(joinpath(D, name); params_file = pf, mode = :extended)
        if mode == "mechfine"
            R = CSHORE._rebuild; u = cfg.user
            cfg = CSHORE._construct(R(u; bed = R(u.bed; slopes = R(u.bed.slopes; tanphi_dry = 0.5)),
                initial = R(u.initial; dx_fine = 0.1 * u.initial.dx, refine = :elevation, refine_z0 = cfg.boundary.swlbc[1] - 1.0,
                            refine_margin_landward = 5.0, transition_length = 5.0)))
        end
        t0 = time(); st = run_simulation!(cfg; outdir = mktempdir())
        j = st.jmax[1]; z0 = [CSHORE.interp1(cfg.bathymetry.xbinp[:, 1], cfg.bathymetry.zbinp[:, 1], x) for x in st.xb[1:j]]
        dV = sum((st.zb[1:j, 1] .- z0) .* st.dxc[1:j])
        open(joinpath(out, "$(name).csv"), "w") do io; println(io, "x,z0,zb,hrms"); for i in 1:j; println(io, st.xb[i], ",", z0[i], ",", st.zb[i, 1], ",", st.hrms[i]); end; end
        @printf("%-8s %-14s ok  wall %.0fs  t_end %.0f  dV %.3f m3/m  export %.3f  max|dz| %.2f\n", mode, name, time() - t0, st.time, dV, st.sed_export_seaward, maximum(abs.(st.zb[1:j, 1] .- z0)))
    catch e
        println(name, " FAILED: ", sprint(showerror, e)[1:min(end, 300)])
    end
end
