import Pkg; Pkg.activate(joinpath(@__DIR__, "..", ".."), io=devnull)
using CSHORE, Printf, DelimitedFiles
using CSHORE: initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
import CairoMakie
const CM = CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

const DATADIR = joinpath(@__DIR__, "data", "DeltaflumeLIP11D_1C")

bathy_raw = vec(readdlm(joinpath(DATADIR, "h_1C.dep")))

DX = 1.0
x = collect(0.0:DX:(length(bathy_raw) - 1) * DX)
z0 = collect(bathy_raw)

println("=== Loaded LIP 11D Test 1C bathymetry ===")
@printf("Grid:       %d nodes × %.1f m = %.1f m flume\n",
        length(x), DX, last(x))
@printf("Elevation:  %.2f (offshore) → %.2f (onshore) m\n", z0[1], z0[end])

Hm0 = 0.58
Hrms = Hm0 / sqrt(2.0)
fp = 0.125
Tp = 1.0 / fp

SWL = -0.008

DURATION_S = 29800.0 - 1000.0
DURATION_H = DURATION_S / 3600.0

ntimes = round(Int, DURATION_H) + 1
timebc = collect(range(0.0, DURATION_S; length=ntimes))

@printf("\n=== Wave conditions (from jonswap.inp) ===\n")
@printf("Hm0:        %.2f m  →  Hrms=%.3f m\n", Hm0, Hrms)
@printf("Tp:         %.2f s\n", Tp)
@printf("SWL:        %+.3f m\n", SWL)
@printf("Duration:   %.1f hr\n", DURATION_H)

d50 = 0.22e-3
poro = 0.4

composition = BedComposition(grain_sizes = [d50], fractions = [1.0], nlayers = 3, layer_thickness = 0.3, porosity = poro)

function run_case(label; iasym=0, iroll=0, facSK=1.0)
    cfg = configure(
        initial = InitialConditions(x = x, z = copy(z0), dx = DX, dx_fine = 0.0, allow_unbounded = true, composition = composition),
        forcing = Forcing(time = timebc, hrms = fill(Hrms, ntimes), tp = fill(Tp, ntimes), swl = fill(SWL, ntimes)),
        bed     = Bed(friction = 0.003, sediment = SedimentConfig(d50 = d50, sporo1 = 1 - poro)),
        hydro   = Hydrodynamics(roller = iroll == 1,
                                nonlinearity = WaveNonlinearityConfig(enabled = iasym >= 1,
                                    skewness = facSK)),
        numerics = Numerics(max_dzb_per_step = 0.05), mode = :extended)
    state = initialize_state(cfg)
    for l in 1:cfg.grid.nl; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes-1); step_bc_window!(state, cfg, itime); end
    return state, state.jmax[1]
end

println("\n=== Running LIP 11D Test 1C ($(DURATION_H) hr) ===")
print("  Linear baseline... "); t0 = time()
s_lin, jm = run_case("Linear"; iasym=0, iroll=0)
@printf("%.1fs\n", time() - t0)

print("  + Ruessink skewness... "); t0 = time()
s_sk, _   = run_case("Skewness"; iasym=1, iroll=0, facSK=1.0)
@printf("%.1fs\n", time() - t0)

print("  + Roller + Skewness... "); t0 = time()
s_all, _  = run_case("Roller+Skew"; iasym=1, iroll=1, facSK=1.0)
@printf("%.1fs\n", time() - t0)

xp = s_lin.xb[1:jm]

function bar_crest(xb, zb; xrange=(110.0, 165.0))
    js = findall(xi -> xrange[1] <= xi <= xrange[2], xb)
    isempty(js) && return NaN, NaN, -1
    imax = js[argmax(zb[js])]
    return xb[imax], zb[imax], imax
end

function bar_centroid(xb, dzb; xrange=(115.0, 165.0))
    js = findall(xi -> xrange[1] <= xi <= xrange[2], xb)
    isempty(js) && return NaN
    mass = max.(dzb[js], 0.0)
    total = sum(mass)
    total < 1e-6 && return NaN
    return sum(xb[js] .* mass) / total
end

bar_window = (115.0, 155.0)
xbar0, zbar0, _ = bar_crest(xp, z0[1:jm]; xrange=bar_window)
xbar_lin, _, _  = bar_crest(xp, s_lin.zb[1:jm, 1]; xrange=bar_window)
xbar_sk, _, _   = bar_crest(xp, s_sk.zb[1:jm, 1]; xrange=bar_window)
xbar_all, _, _  = bar_crest(xp, s_all.zb[1:jm, 1]; xrange=bar_window)

@printf("\n=== Bar Crest Tracking ===\n")
@printf("  Initial bar crest:    x = %.1f m,  z = %+.3f m\n", xbar0, zbar0)
@printf("  Linear (iasym=0):     crest x = %.1f m  (ΔX = %+.1f m)\n",
        xbar_lin, xbar_lin - xbar0)
@printf("  + Skewness:           crest x = %.1f m  (ΔX = %+.1f m)\n",
        xbar_sk, xbar_sk - xbar0)
@printf("  + Roller + Skew:      crest x = %.1f m  (ΔX = %+.1f m)\n",
        xbar_all, xbar_all - xbar0)

dzb_lin_arr = s_lin.zb[1:jm,1] .- z0[1:jm]
dzb_sk_arr  = s_sk.zb[1:jm,1]  .- z0[1:jm]
dzb_all_arr = s_all.zb[1:jm,1] .- z0[1:jm]
xcen_lin = bar_centroid(xp, dzb_lin_arr)
xcen_sk  = bar_centroid(xp, dzb_sk_arr)
xcen_all = bar_centroid(xp, dzb_all_arr)

@printf("\n=== Accretion Centroid (bar-migration metric) ===\n")
@printf("  Initial bar crest location:  %.1f m\n", xbar0)
@printf("  Linear accretion centroid:   %.1f m  (ΔX = %+.1f m onshore)\n",
        xcen_lin, xcen_lin - xbar0)
@printf("  Skewness accretion centroid: %.1f m  (ΔX = %+.1f m onshore)\n",
        xcen_sk, xcen_sk - xbar0)
@printf("  Full physics centroid:       %.1f m  (ΔX = %+.1f m onshore)\n",
        xcen_all, xcen_all - xbar0)
@printf("  (Published: ~5-10 m onshore migration over the run)\n")

dx_ = DX
vol_lin = sum(s_lin.zb[1:jm, 1] .- z0[1:jm]) * dx_
vol_sk  = sum(s_sk.zb[1:jm, 1]  .- z0[1:jm]) * dx_
vol_all = sum(s_all.zb[1:jm, 1] .- z0[1:jm]) * dx_
@printf("\n=== Volume Conservation (should be ~0) ===\n")
@printf("  Linear:      %+.5f m²\n", vol_lin)
@printf("  Skewness:    %+.5f m²\n", vol_sk)
@printf("  Roller+Skew: %+.5f m²\n", vol_all)

@printf("\n=== Max |Δzb| ===\n")
@printf("  Linear:      %.3f m\n", maximum(abs, s_lin.zb[1:jm,1].-z0[1:jm]))
@printf("  Skewness:    %.3f m\n", maximum(abs, s_sk.zb[1:jm,1] .-z0[1:jm]))
@printf("  Roller+Skew: %.3f m\n", maximum(abs, s_all.zb[1:jm,1].-z0[1:jm]))

fig = CM.Figure(size=(1200, 1100), backgroundcolor=:white)

ax1 = CM.Axis(fig[1,1];
    ylabel = "Elevation (m)",
    title  = "LIP 11D Test 1C — $(DURATION_H)hr, Hm0=$(Hm0)m, Tp=$(Tp)s (XBeach skillbed data)")
CM.lines!(ax1, xp, z0[1:jm];
          color=:gray, linewidth=1.5, linestyle=:dash, label="Initial (XBeach h_1C.dep)")
CM.lines!(ax1, xp, s_lin.zb[1:jm,1]; color=:black,     linewidth=2, label="Linear")
CM.lines!(ax1, xp, s_sk.zb[1:jm,1];  color=:blue,      linewidth=2, label="+Skewness")
CM.lines!(ax1, xp, s_all.zb[1:jm,1]; color=:red,       linewidth=2, label="+Roller+Skew")
CM.vlines!(ax1, [xbar0];    color=:gray,  linestyle=:dot, linewidth=1)
CM.vlines!(ax1, [xbar_all]; color=:red,   linestyle=:dot, linewidth=1)
CM.hlines!(ax1, [SWL]; color=:cyan, linewidth=1, linestyle=:dot, label="SWL")
CM.xlims!(ax1, 100, 200)
CM.axislegend(ax1; position=:lt, labelsize=10)
CM.hidexdecorations!(ax1; grid=false)

dzb_lin = s_lin.zb[1:jm,1] .- z0[1:jm]
dzb_sk  = s_sk.zb[1:jm,1]  .- z0[1:jm]
dzb_all = s_all.zb[1:jm,1] .- z0[1:jm]
ax2 = CM.Axis(fig[2,1]; ylabel="Bed change Δzb (m)")
CM.lines!(ax2, xp, dzb_lin; color=:black, linewidth=2, label="Linear")
CM.lines!(ax2, xp, dzb_sk;  color=:blue,  linewidth=2, label="+Skewness")
CM.lines!(ax2, xp, dzb_all; color=:red,   linewidth=2, label="+Roller+Skew")
CM.hlines!(ax2, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.xlims!(ax2, 100, 200)
CM.axislegend(ax2; position=:lt, labelsize=10)
CM.hidexdecorations!(ax2; grid=false)

ax3 = CM.Axis(fig[3,1]; ylabel="Hrms (m)")
CM.lines!(ax3, xp, s_lin.hrms[1:jm]; color=:black, linewidth=2, label="Linear")
CM.lines!(ax3, xp, s_sk.hrms[1:jm];  color=:blue,  linewidth=2, label="+Skewness")
CM.lines!(ax3, xp, s_all.hrms[1:jm]; color=:red,   linewidth=2, label="+Roller+Skew")
CM.xlims!(ax3, 100, 200)
CM.axislegend(ax3; position=:lb, labelsize=10)
CM.hidexdecorations!(ax3; grid=false)

ax4 = CM.Axis(fig[4,1]; ylabel="umean (m/s)")
CM.lines!(ax4, xp, s_lin.umean[1:jm]; color=:black, linewidth=2, label="Linear")
CM.lines!(ax4, xp, s_sk.umean[1:jm];  color=:blue,  linewidth=2, label="+Skewness")
CM.lines!(ax4, xp, s_all.umean[1:jm]; color=:red,   linewidth=2, label="+Roller+Skew")
CM.hlines!(ax4, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.xlims!(ax4, 100, 200)
CM.axislegend(ax4; position=:lb, labelsize=10)
CM.hidexdecorations!(ax4; grid=false)

ax5 = CM.Axis(fig[5,1]; xlabel="Cross-shore distance (m)",
              ylabel="Elevation (m)",
              title="Full flume profile (200 m)")
CM.lines!(ax5, xp, z0[1:jm];        color=:gray, linewidth=1.5, linestyle=:dash)
CM.lines!(ax5, xp, s_all.zb[1:jm,1]; color=:red, linewidth=2)
CM.hlines!(ax5, [SWL]; color=:cyan, linewidth=1, linestyle=:dot)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_xbeach_lip_11d_1c.png")
CM.save(outpath, fig; px_per_unit=2)
println("\nSaved figure: $outpath")
