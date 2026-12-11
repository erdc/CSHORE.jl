using CSHORE, Printf
length(ARGS) == 3 || error("usage: run_case.jl <infile> <outprefix> <mode>")
infile, pre, mode = ARGS
mode == "default" && error("run_case.jl: the mode \"default\" was renamed \"extended\" (the package default is now cshore.f: \"cshore_f\")")
cfg = mode in ("cshore_f", "fortran") ? read_infile(infile; strict = false) :
                                        read_infile(infile; strict = false, mode = :extended)
if startswith(mode, "ladder:")
    R = CSHORE._rebuild
    J = read_infile(infile; strict = false, mode = :extended).user
    F = read_infile(infile; strict = false).user
    u = R(F; solver = R(F.solver; exner = :finite_volume))
    for t in split(mode[8:end], "+")
        global u
        t == "" && continue
        t == "base" && continue
        u = t == "shields"   ? R(u; bed = R(u.bed; transport = R(u.bed.transport; size_dependent_shields = J.bed.transport.size_dependent_shields))) :
            t == "avalanche" ? R(u; bed = R(u.bed; slopes = R(u.bed.slopes; underwater = J.bed.slopes.underwater))) :
            t == "dry05"     ? R(u; bed = R(u.bed; slopes = R(u.bed.slopes; tanphi_dry = 0.5))) :
            t == "hwdmin"    ? R(u; solver = R(u.solver; swash_hwdmin = J.solver.swash_hwdmin)) :
            t == "wcflux"    ? R(u; solver = R(u.solver; wave_current_flux = J.solver.wave_current_flux)) :
            t == "fnum"      ? R(u; solver = R(u.solver; fortran_numerics = J.solver.fortran_numerics)) :
            t == "dzb"       ? R(u; numerics = R(u.numerics; max_dzb_per_step = J.numerics.max_dzb_per_step, dzb_dt_control = J.numerics.dzb_dt_control)) :
            t == "faceflux"  ? R(u; numerics = R(u.numerics; n_face_flux_smooth = J.numerics.n_face_flux_smooth)) :
            t == "smoothop"  ? R(u; solver = R(u.solver; smoothing_operator = J.solver.smoothing_operator)) :
            t == "halfwin"   ? R(u; solver = R(u.solver; half_window_cap = J.solver.half_window_cap)) :
            t == "rawbed"    ? R(u; initial = R(u.initial; smooth_bottom = J.initial.smooth_bottom)) :
            t == "segment"   ? R(u; initial = R(u.initial; segment_inputs = J.initial.segment_inputs)) :
            t == "fine"      ? R(u; initial = R(u.initial; dx_fine = 0.1, refine = :elevation, refine_z0 = -1.0,
                                                  refine_margin_landward = 5.0, transition_length = 5.0)) :
            t == "autofine"  ? R(u; initial = R(u.initial; dx_fine = u.initial.dx / 10, refine = :auto,
                                                  refine_margin_landward = 5.0, transition_length = 5.0)) :
            error("unknown ladder step $t")
    end
    global cfg = CSHORE._construct(u)
end
if mode in ("mech", "mechfine")
    R = CSHORE._rebuild; u = cfg.user
    bed = R(u.bed; slopes = R(u.bed.slopes; tanphi_dry = 0.5))
    ic = mode == "mechfine" ? R(u.initial; dx_fine = 0.1, refine = :elevation, refine_z0 = -1.0,
                                 refine_margin_landward = 5.0, transition_length = 5.0) : u.initial
    cfg = CSHORE._construct(R(u; bed = bed, initial = ic))
end
if mode == "dzb01"
    n = cfg.user.numerics
    cfg = CSHORE._rebuild(cfg; user = CSHORE._rebuild(cfg.user; numerics = CSHORE._rebuild(n; max_dzb_per_step = 0.1)))
end
t0 = time()
st = run_simulation!(cfg; outdir = dirname(pre), outfile = basename(pre) * ".nc", output_interval_s = 900.0)
wall = time() - t0
j = st.jmax[1]
qy = vec(sum(st.qby[1:j, :], dims = 2) .+ sum(st.qsy[1:j, :], dims = 2))
open(pre * ".csv", "w") do io
    println(io, "x,zb,hrms,setup,vmean,qy")
    for i in 1:j
        @printf(io, "%.6f,%.6f,%.6f,%.6f,%.6f,%.6e\n", st.xb[i], st.zb[i, 1], st.hrms[i], st.wsetup[i], st.vmean[i], qy[i])
    end
end
res = try
    CSHORE.mass_budget_terms(st, cfg, 1).residual
catch
    NaN
end
open(pre * ".txt", "w") do io
    @printf(io, "wall=%.1f t_end=%.0f residual=%.3e max_dzb=%g\n", wall, st.time, res, cfg.user.numerics.max_dzb_per_step)
end
println("DONE ", pre, " wall=", round(wall, digits = 1))
