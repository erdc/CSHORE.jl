import Pkg; Pkg.activate(joinpath(@__DIR__, "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
import CairoMakie
const CM = CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

A = 0.125
DX = 1.0
x_offshore = collect(5.0:DX:500.0)
h_dean = A .* x_offshore.^(2/3)
x = collect(0.0:DX:(length(x_offshore)-1)*DX)
z0 = -reverse(h_dean)

Hrms0 = 0.8
Tp = 8.0
swl = 0.0

DAYS = 2.0
ntimes = DAYS * 24 + 1 |> round |> Int
timebc = collect(range(0.0, DAYS*86400.0; length = ntimes))

cfg = configure(
    initial = InitialConditions(x = x, z = copy(z0), dx = DX, dx_fine = 0.0, allow_unbounded = true,
                                composition = BedComposition(grain_sizes = [0.3e-3], fractions = [1.0],
                                                             nlayers = 3, layer_thickness = 0.3, porosity = 0.4)),
    forcing = Forcing(time = timebc, hrms = fill(Hrms0, ntimes), tp = fill(Tp, ntimes), swl = fill(swl, ntimes)),
    bed     = Bed(friction = 0.003, sediment = SedimentConfig(d50 = 0.3e-3)),
    numerics = Numerics(max_dzb_per_step = 0.05), mode = :extended)

state = initialize_state(cfg)
for l in 1:cfg.grid.nl; compute_bed_slope!(state, cfg, l); end

for itime in 1:(ntimes-1)
    step_bc_window!(state, cfg, itime)
end
jmax = state.jmax[1]

zb_init = z0[1:jmax]
zb_final = state.zb[1:jmax, 1]
dzb = zb_final .- zb_init

deep_enough = state.h[1:jmax] .> 0.2
rmse = sqrt(sum(dzb[deep_enough].^2) / count(deep_enough))
max_drift = maximum(abs, dzb[deep_enough])
mean_drift = sum(abs, dzb[deep_enough]) / count(deep_enough)

@printf("\n=== Benchmark 04: Dean Equilibrium Profile ===\n")
@printf("Dean parameter A:     %.3f (medium sand)\n", A)
@printf("Duration:             %.1f days\n", DAYS)
@printf("Offshore Hrms/Tp:     %.2f m / %.1f s\n", Hrms0, Tp)
@printf("RMSE bed drift:       %.4f m\n", rmse)
@printf("Max drift:            %.4f m  @  x = %.1f m\n",
        max_drift, state.xb[argmax(abs.(dzb))])
@printf("Mean |drift|:         %.4f m\n", mean_drift)
threshold = 0.2
@printf("Stability threshold (RMSE < %.2f m): %s\n", threshold,
        rmse < threshold ? "PASS ✓" : "FAIL ✗")

fig = CM.Figure(size = (1100, 900), backgroundcolor = :white)

ax1 = CM.Axis(fig[1, 1]; ylabel = "Elevation (m)",
              title = "Dean Equilibrium Profile: $(DAYS)-day morphodynamic drift")
CM.lines!(ax1, state.xb[1:jmax], zb_init;
          color = :black, linewidth = 2, linestyle = :dash,
          label = "Initial Dean h = $(A)·x^(2/3)")
CM.lines!(ax1, state.xb[1:jmax], zb_final;
          color = :red, linewidth = 2, label = "After $(DAYS) days")
CM.hlines!(ax1, [swl]; color = :cyan, linestyle = :dot, label = "SWL")
CM.axislegend(ax1; position = :lt)
CM.hidexdecorations!(ax1; grid = false)

ax2 = CM.Axis(fig[2, 1]; ylabel = "Bed drift Δzb (m)")
CM.lines!(ax2, state.xb[1:jmax], dzb; color = :red, linewidth = 2)
CM.hlines!(ax2, [0.0]; color = :gray, linestyle = :dash)
CM.hidexdecorations!(ax2; grid = false)

ax3 = CM.Axis(fig[3, 1]; ylabel = "Hrms (m)")
CM.lines!(ax3, state.xb[1:jmax], state.hrms[1:jmax];
          color = :blue, linewidth = 2)
CM.hidexdecorations!(ax3; grid = false)

ax4 = CM.Axis(fig[4, 1]; xlabel = "Cross-shore distance (m)",
              ylabel = "q_total (m²/s)")
CM.lines!(ax4, state.xb[1:jmax], state.q_total[1:jmax];
          color = :darkgreen, linewidth = 2, label = "Net transport")
CM.hlines!(ax4, [0.0]; color = :gray, linestyle = :dash)
CM.axislegend(ax4; position = :lt)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_04_dean_equilibrium.png")
CM.save(outpath, fig; px_per_unit = 2)
println("Saved figure: $outpath")
