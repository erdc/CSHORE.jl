#==============================================================================
frf_gamma_plots.jl — Visualize gamma parameterization sweep results
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Dates, Statistics
using DataFrames
import CSV
const CM = CSHORE.CairoMakie

const OUTBASE = joinpath(@__DIR__, "..", "output")

# Registry
const GAMMA_EXPS = [
    (dir="frf_duck_dunex2020_skewspatial_fricspatial_gamma0p65", label="γ=0.65", color=:steelblue),
    (dir="frf_duck_dunex2020_skewspatial_fricspatial_gamma0p78", label="γ=0.78 (baseline)", color=:orange),
    (dir="frf_duck_dunex2020_skewspatial_fricspatial_gamma0p90", label="γ=0.90", color=:firebrick),
    (dir="frf_duck_dunex2020_skewspatial_fricspatial_gammaRuessink", label="Ruessink 2003", color=:seagreen),
]

# Load data
loaded = []
for exp in GAMMA_EXPS
    fpath = joinpath(OUTBASE, exp.dir, "skill_summary.csv")
    if isfile(fpath)
        df = CSV.read(fpath, DataFrame; types=Dict(:date_start=>DateTime, :date_end=>DateTime))
        push!(loaded, (exp.label, exp.color, df))
    end
end

length(loaded) == 4 || error("Expected 4 gamma cases; found $(length(loaded))")

# Common segments
common_ids = reduce(intersect, [x[3].seg_id for x in loaded])
dfs = [filter(r -> r.seg_id in common_ids, x[3]) for x in loaded]
labels = [x[1] for x in loaded]
colors = [x[2] for x in loaded]

# Figure 1: Per-segment RMSE comparison
fig = CM.Figure(size=(1200, 600), backgroundcolor=:white)
ax1 = CM.Axis(fig[1,1], xlabel="Segment", ylabel="RMSE (m)",
              title="Per-segment RMSE — Gamma parameterization sweep",
              xticks=(1:length(common_ids), string.(common_ids)))

x_pos = 1:length(common_ids)
width = 0.2
offsets = [-1.5*width, -0.5*width, 0.5*width, 1.5*width]

for (i, (df, lbl, col)) in enumerate(zip(dfs, labels, colors))
    xs = x_pos .+ offsets[i]
    CM.barplot!(ax1, xs, df.rmse_m; width=width, color=col, label=lbl)
end

CM.axislegend(ax1; position=:lt)
CM.ylims!(ax1, 0, 0.45)

outfile1 = joinpath(OUTBASE, "frf_duck_dunex2020", "gamma_sweep_rmse_per_segment.png")
CM.save(outfile1, fig; px_per_unit=2)
println("wrote $outfile1")

# Figure 2: Mean RMSE and BSS comparison
fig2 = CM.Figure(size=(1000, 500), backgroundcolor=:white)

ax_rmse = CM.Axis(fig2[1,1], ylabel="Mean RMSE (m)", title="Mean RMSE by gamma method",
                  xticks=(1:4, labels), xticklabelrotation=π/4)
ax_bss = CM.Axis(fig2[1,2], ylabel="Mean BSS", title="Mean BSS by gamma method",
                 xticks=(1:4, labels), xticklabelrotation=π/4)

rmse_means = [mean(df.rmse_m) for df in dfs]
bss_means = [mean(df.bss) for df in dfs]

CM.barplot!(ax_rmse, 1:4, rmse_means; color=colors)
CM.barplot!(ax_bss, 1:4, bss_means; color=colors)

# Add value labels
for (i, (rmse, bss)) in enumerate(zip(rmse_means, bss_means))
    CM.text!(ax_rmse, i, rmse + 0.003, text=@sprintf("%.3f", rmse), align=(:center, :bottom), fontsize=11)
    CM.text!(ax_bss, i, bss + 0.01, text=@sprintf("%.3f", bss), align=(:center, :bottom), fontsize=11)
end

CM.ylims!(ax_rmse, 0.17, 0.25)
CM.ylims!(ax_bss, -0.45, 0.0)

outfile2 = joinpath(OUTBASE, "frf_duck_dunex2020", "gamma_sweep_mean_metrics.png")
CM.save(outfile2, fig2; px_per_unit=2)
println("wrote $outfile2")

# Figure 3: RMSE vs baseline (delta)
fig3 = CM.Figure(size=(900, 500), backgroundcolor=:white)
ax3 = CM.Axis(fig3[1,1], xlabel="Segment", ylabel="ΔRMSE vs γ=0.78 (m)",
              title="RMSE improvement relative to baseline (γ=0.78)",
              xticks=(1:length(common_ids), string.(common_ids)))
CM.hlines!(ax3, [0.0]; color=:black, linewidth=1.2)

baseline_rmse = dfs[2].rmse_m  # gamma=0.78
for (i, (df, lbl, col)) in enumerate(zip(dfs, labels, colors))
    if i != 2  # skip baseline
        delta = df.rmse_m .- baseline_rmse
        xs = x_pos .+ (i < 2 ? -0.15 : 0.15)
        CM.scatter!(ax3, xs, delta; color=col, label=lbl, markersize=8)
        CM.lines!(ax3, xs, delta; color=col, linewidth=1.5, alpha=0.7)
    end
end

CM.axislegend(ax3; position=:lt)

outfile3 = joinpath(OUTBASE, "frf_duck_dunex2020", "gamma_sweep_delta_rmse.png")
CM.save(outfile3, fig3; px_per_unit=2)
println("wrote $outfile3")

println("\nDone. Plots in: $(joinpath(OUTBASE, "frf_duck_dunex2020"))/")
