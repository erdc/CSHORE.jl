#==============================================================================
frf_skill_compare.jl — Compare skill CSVs across multiple dunex2020 runs.

Reads whichever skill_summary.csv files exist in the output directory and
prints a tabular comparison. Designed to work with 2–4 experiment directories.

Run:
    julia --project=examples examples/benchmarks/field/frf_skill_compare.jl

Expected output dirs (any subset may be absent — script skips missing ones):
  frf_duck_dunex2020/                              baseline (iasym=1, facSK=1.0)
  frf_duck_dunex2020_currents/                     + measured V (ICURRENT=1)
  frf_duck_dunex2020_skewspatial_fricspatial/      + spatial physics (facSK=1.0)
  frf_duck_dunex2020_skewspatial_fricspatial_facSK2p08/  spatial + GA facSK
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Dates, Statistics
using DataFrames
import CSV
const CM = CSHORE.CairoMakie

const OUTBASE = joinpath(@__DIR__, "..", "output")

# ── experiment registry ───────────────────────────────────────────────────────
# Each entry: (dir_suffix, short_label, color)
const EXPERIMENTS = [
    ("frf_duck_dunex2020",                                "Baseline (facSK=1)",        :steelblue),
    ("frf_duck_dunex2020_currents",                       "+ Currents (awac-6m, 6.8m depth)", :darkorange),
    ("frf_duck_dunex2020_skewspatial_fricspatial",        "+ Spatial physics\n(facSK=1)", :seagreen),
    ("frf_duck_dunex2020_skewspatial_fricspatial_facSK2p08",
                                                          "+ Spatial physics\n(facSK=2.08)", :firebrick),
    ("frf_duck_dunex2020_currents_awac6m_skewspatial_fricspatial",
                                                          "+ Currents + Spatial\n(facSK=1)", :purple),
]

# ── load whichever exist ──────────────────────────────────────────────────────
loaded = Tuple{String, String, Symbol, DataFrame}[]
for (suffix, label, col) in EXPERIMENTS
    fpath = joinpath(OUTBASE, suffix, "skill_summary.csv")
    if isfile(fpath)
        df = CSV.read(fpath, DataFrame;
                      types=Dict(:date_start=>DateTime, :date_end=>DateTime))
        push!(loaded, (suffix, label, col, df))
        println("Loaded: $suffix  ($(nrow(df)) segments)")
    else
        println("Skipped (missing): $suffix")
    end
end

length(loaded) < 2 && error("Need at least 2 runs to compare. Run more hindcasts first.")

# ── align on common seg_ids ───────────────────────────────────────────────────
common_ids = reduce(intersect, [x[4].seg_id for x in loaded])
dfs = [filter(r -> r.seg_id in common_ids, x[4]) for x in loaded]
labels = [x[2] for x in loaded]
colors = [x[3] for x in loaded]
nseg = length(common_ids)

# ── per-segment table ─────────────────────────────────────────────────────────
@printf("\nSegment-by-segment skill  (n=%d common segments)\n", nseg)
let hdr = @sprintf("%-6s  %-11s  %-11s", "seg", "date_start", "date_end")
    for lbl in labels
        short = split(lbl, "\n")[1]
        hdr *= @sprintf("  %9s  %9s", "RMSE:"*short[1:min(5,length(short))], "BSS:"*short[1:min(5,length(short))])
    end
    println(hdr)
    println("-"^length(hdr))
end

row_width = 6+2+11+2+11 + length(dfs)*(2+9+2+9)
for k in 1:nseg
    row = @sprintf("%-6d  %-11s  %-11s",
                   dfs[1].seg_id[k],
                   Dates.format(dfs[1].date_start[k], "yyyy-mm-dd"),
                   Dates.format(dfs[1].date_end[k],   "yyyy-mm-dd"))
    for df in dfs
        row *= @sprintf("  %9.3f  %9.3f", df.rmse_m[k], df.bss[k])
    end
    println(row)
end
println("-"^row_width)
let foot = @sprintf("%-6s  %-11s  %-11s", "MEAN", "", "")
    for df in dfs
        foot *= @sprintf("  %9.3f  %9.3f", mean(df.rmse_m), mean(df.bss))
    end
    println(foot)
end

# ── RMSE delta table vs baseline ─────────────────────────────────────────────
if length(loaded) > 1
    println("\nΔRMSE vs baseline (negative = improvement):")
    for i in 2:length(dfs)
        delta = mean(dfs[i].rmse_m) - mean(dfs[1].rmse_m)
        dbss  = mean(dfs[i].bss)    - mean(dfs[1].bss)
        short = replace(labels[i], "\n" => " ")
        @printf("  %-40s  ΔRMSE=%+.4f m   ΔBSS=%+.4f\n", short, delta, dbss)
    end
end

# ── figure: RMSE and BSS time-series ─────────────────────────────────────────
t_mid = dfs[1].date_start .+ (dfs[1].date_end .- dfs[1].date_start) ./ 2
t_yr  = [Dates.datetime2unix(t)/86400/365.25 + 1970.0 for t in t_mid]

fig = CM.Figure(size=(1100, 750), backgroundcolor=:white)

ax1 = CM.Axis(fig[1,1], xlabel="Date", ylabel="RMSE (m)",
              title="Per-segment RMSE — dunex2020")
ax2 = CM.Axis(fig[2,1], xlabel="Date", ylabel="BSS (vs persistence)",
              title="Per-segment BSS — dunex2020")

for (i, (df, lbl, col)) in enumerate(zip(dfs, labels, colors))
    lbl_short = replace(lbl, "\n" => " ")
    CM.lines!(ax1, t_yr, df.rmse_m; color=col, linewidth=2, label=lbl_short)
    CM.scatter!(ax1, t_yr, df.rmse_m; color=col, markersize=7)
    CM.hlines!(ax1, [mean(df.rmse_m)]; color=col, linestyle=:dash, linewidth=1)

    CM.lines!(ax2, t_yr, df.bss; color=col, linewidth=2, label=lbl_short)
    CM.scatter!(ax2, t_yr, df.bss; color=col, markersize=7)
    CM.hlines!(ax2, [mean(df.bss)]; color=col, linestyle=:dash, linewidth=1)
end

CM.hlines!(ax2, [0.0]; color=:black, linestyle=:dash, linewidth=1.2)
CM.axislegend(ax1; position=:rt)
CM.axislegend(ax2; position=:rb)
CM.ylims!(ax1, 0, nothing)

for ax in (ax1, ax2)
    yr_range = range(floor(minimum(t_yr)), ceil(maximum(t_yr)); step=0.25)
    tick_vals = collect(yr_range)
    tick_labs = [Dates.format(DateTime(round(Int, y), 1, 1) +
                              Dates.Month(round(Int, (y - floor(y))*12)),
                              "yyyy-mm")
                 for y in tick_vals]
    ax.xticks = (tick_vals, tick_labs)
    ax.xticklabelrotation = π/4
end

CM.Label(fig[0, 1], "FRF Duck dunex2020 — physics experiment comparison",
         fontsize=16, halign=:center)

outfile = joinpath(OUTBASE, "frf_duck_dunex2020", "skill_comparison_all_experiments.png")
CM.save(outfile, fig; px_per_unit=2)
println("\nwrote $outfile")

# ── RMSE delta bar chart (vs baseline) ───────────────────────────────────────
if length(loaded) > 1
    nexps = length(loaded) - 1
    fig2 = CM.Figure(size=(900, 400 + 80*nexps), backgroundcolor=:white)
    ax3 = CM.Axis(fig2[1,1], xlabel="Segment midpoint",
                  ylabel="ΔRMSE vs baseline (m)",
                  title="RMSE improvement vs baseline (negative = better)")
    offsets = range(-0.4*(nexps-1)/2, 0.4*(nexps-1)/2; length=nexps)
    for (i, (df, lbl, col)) in enumerate(zip(dfs[2:end], labels[2:end], colors[2:end]))
        delta = df.rmse_m .- dfs[1].rmse_m
        bar_x = t_yr .+ offsets[i] * (maximum(t_yr)-minimum(t_yr)) / (nseg*5)
        fcols = [(d < 0 ? (col, 0.8) : (:tomato, 0.6)) for d in delta]
        short = replace(lbl, "\n" => " ")
        CM.barplot!(ax3, bar_x, delta; color=fcols, gap=0.1,
                    label=@sprintf("%s  mean Δ=%+.4f m", short, mean(delta)))
    end
    CM.hlines!(ax3, [0.0]; color=:black, linewidth=1.2)
    CM.axislegend(ax3; position=:rt)
    ax3.xticklabelrotation = π/4

    outfile2 = joinpath(OUTBASE, "frf_duck_dunex2020", "rmse_delta_all_experiments.png")
    CM.save(outfile2, fig2; px_per_unit=2)
    println("wrote $outfile2")
end

println("\nDone.")
