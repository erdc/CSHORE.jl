import Pkg; Pkg.activate(joinpath(@__DIR__, "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              CurrentInput
import CairoMakie
const CM = CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

DX = 1.0
x  = collect(0.0:DX:400.0)
slope = 1.0 / 50.0
z0 = [-5.0 + slope * xi for xi in x]

Hrms0 = 1.0 / sqrt(2.0)
Tp = 8.0
swl = 0.0
theta0_deg = 20.0

ntimes = 5
timebc = collect(range(0.0, 3600.0; length = ntimes))

function run_case(; icurrent::Int, vbc_value::Float64)
    cfg = configure(
        initial = InitialConditions(x = x, z = copy(z0), dx = DX),
        forcing = Forcing(time = timebc, hrms = fill(Hrms0, ntimes), tp = fill(Tp, ntimes), swl = fill(swl, ntimes), wang = fill(theta0_deg, ntimes),
                          current = icurrent == 1 ? CurrentInput(time = [timebc[1], timebc[end]], vbc = [vbc_value, vbc_value]) : nothing),
        bed     = Bed(friction = 0.003),
        hydro   = Hydrodynamics(angle = true), mode = :extended)
    state = initialize_state(cfg)
    for l in 1:cfg.grid.nl; compute_bed_slope!(state, cfg, l); end
    step_bc_window!(state, cfg, 1)
    jm = state.jmax[1]
    return (
        x       = state.xb[1:jm],
        h       = state.h[1:jm],
        hrms    = state.hrms[1:jm],
        vmean   = state.vmean[1:jm],
        gby     = state.gby[1:jm],
        detady  = state.detady_now,
        vbc_now = state.vbc_now,
    )
end

base = run_case(icurrent = 0, vbc_value = 0.0)
@printf("=== Baseline (ICURRENT=0, no imposed current) ===\n")
@printf("Peak |V| = %.3f m/s at x = %.1f m   (Longuet-Higgins-style)\n",
        maximum(abs, base.vmean), base.x[argmax(abs.(base.vmean))])
@printf("DETADY   = %.3e   (should be 0 — no tide / no imposed V)\n\n",
        base.detady)

vbc_sweep = (-0.5, -0.2, 0.0, 0.2, 0.5)
results = Dict{Float64, Any}()
for vb in vbc_sweep
    r = run_case(icurrent = 1, vbc_value = vb)
    results[vb] = r
    v_offshore = r.vmean[2]
    err = abs(v_offshore - vb)
    @printf("=== ICURRENT=1, vbc = %+.2f m/s ===\n", vb)
    @printf("  vmean[2]  = %+.4f m/s   (target %+.2f)   err = %.2e\n",
            v_offshore, vb, err)
    @printf("  DETADY    = %+.3e\n", r.detady)
    @printf("  Peak |V|  = %.3f m/s  at x = %.1f m\n",
            maximum(abs, r.vmean), r.x[argmax(abs.(r.vmean))])
    @printf("  V at shore (last 5 cells): %s\n",
            join([@sprintf("%+.3f", v) for v in r.vmean[end-4:end]], ", "))
    println()
end

println("=== Validation summary ===")
let all_pass = true, TOL = 1e-3
    global validation_passed = true
    for vb in vbc_sweep
        r = results[vb]
        err = abs(r.vmean[2] - vb)
        pass = err < TOL
        @printf("  vbc=%+.2f m/s :  err = %.2e   %s\n",
                vb, err, pass ? "PASS" : "FAIL")
        all_pass &= pass
    end
    global validation_passed = all_pass
    println(all_pass ? "ALL PASS — V→DETADY inversion is exact." : "FAIL — see errors above.")
end

fig = CM.Figure(size=(1100, 800), backgroundcolor=:white)

ax1 = CM.Axis(fig[1,1]; ylabel = "Mean longshore current V (m/s)",
              title = "Imposed alongshore current (ICURRENT=1) — V profile across surf zone")
CM.lines!(ax1, base.x, base.vmean;
          color = :gray, linewidth = 2.0, linestyle = :dash,
          label = "Baseline (ICURRENT=0, vbc=0)")
colors = CM.cgrad(:RdBu, length(vbc_sweep); categorical = true, rev = true)
for (i, vb) in enumerate(vbc_sweep)
    r = results[vb]
    CM.lines!(ax1, r.x, r.vmean;
              color = colors[i], linewidth = 2.0,
              label = @sprintf("vbc = %+.2f m/s  (DETADY=%+.2e)", vb, r.detady))
    CM.scatter!(ax1, [r.x[2]], [r.vmean[2]];
                color = colors[i], markersize = 12, marker = :star5)
end
CM.hlines!(ax1, [0.0]; color = :black, linewidth = 0.5, linestyle = :dot)
CM.axislegend(ax1; position = :lt, labelsize = 9)
CM.hidexdecorations!(ax1; grid = false)

ax2 = CM.Axis(fig[2,1]; xlabel = "Cross-shore distance (m)",
              ylabel = "Hrms (m) / SWL (m)",
              title = "Wave height for context (same for all cases)")
CM.lines!(ax2, base.x, base.hrms; color = :blue, linewidth = 1.5, label = "Hrms")
CM.lines!(ax2, base.x, -base.h .+ swl; color = :brown, linewidth = 1.5, label = "Bed elev")
CM.lines!(ax2, base.x, fill(swl, length(base.x));
          color = :cyan, linewidth = 1, linestyle = :dash, label = "SWL")
CM.axislegend(ax2; position = :rt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_06_imposed_longshore.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
