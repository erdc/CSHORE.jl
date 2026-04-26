#==============================================================================
frf_skill_compare_gamma.jl — Compare gamma (wave breaking) parameterizations
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Dates, Statistics
using DataFrames
import CSV

const OUTBASE = joinpath(@__DIR__, "..", "output")

# Registry: (dir_suffix, short_label, color)
const GAMMA_EXPERIMENTS = [
    ("frf_duck_dunex2020_skewspatial_fricspatial_gamma0p65",
     "γ=0.65 (breaking early)", :steelblue),
    ("frf_duck_dunex2020_skewspatial_fricspatial_gamma0p78",
     "γ=0.78 (baseline/default)", :orange),
    ("frf_duck_dunex2020_skewspatial_fricspatial_gamma0p90",
     "γ=0.90 (breaking late)", :firebrick),
    ("frf_duck_dunex2020_skewspatial_fricspatial_gammaRuessink",
     "Ruessink 2003 (kh-dependent)", :seagreen),
]

# Load whichever exist
loaded = Tuple{String, String, Symbol, DataFrame}[]
for (suffix, label, col) in GAMMA_EXPERIMENTS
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

length(loaded) < 2 && error("Need at least 2 gamma cases to compare.")

# Align on common seg_ids
common_ids = reduce(intersect, [x[4].seg_id for x in loaded])
dfs = [filter(r -> r.seg_id in common_ids, x[4]) for x in loaded]
labels = [x[2] for x in loaded]
colors = [x[3] for x in loaded]
nseg = length(common_ids)

# Per-segment table
@printf("\n╔ Gamma parameterization comparison  (n=%d common segments) ╗\n", nseg)
let hdr = @sprintf("%-6s  %-11s  %-11s", "seg", "date_start", "date_end")
    for lbl in labels
        short = split(lbl, " ")[1]
        hdr *= @sprintf("  %9s", "RMSE:"*short[1:min(6,length(short))])
    end
    println(hdr)
    println("─" ^ length(hdr))
end

for k in 1:nseg
    row = @sprintf("%-6d  %-11s  %-11s",
                   dfs[1].seg_id[k],
                   Dates.format(dfs[1].date_start[k], "yyyy-mm-dd"),
                   Dates.format(dfs[1].date_end[k],   "yyyy-mm-dd"))
    for df in dfs
        row *= @sprintf("  %9.3f", df.rmse_m[k])
    end
    println(row)
end

let foot = @sprintf("%-6s  %-11s  %-11s", "MEAN", "", "")
    for df in dfs
        foot *= @sprintf("  %9.3f", mean(df.rmse_m))
    end
    println("─" ^ length(foot))
    println(foot)
end

# RMSE delta vs baseline (gamma=0.78)
println("\n╔ Performance vs baseline (γ=0.78) — negative = improvement ╗")
baseline_rmse = mean(dfs[2].rmse_m)  # gamma=0.78 is second
baseline_bss = mean(dfs[2].bss)
for i in 1:length(dfs)
    if i != 2  # skip baseline itself
        delta = mean(dfs[i].rmse_m) - baseline_rmse
        dbss = mean(dfs[i].bss) - baseline_bss
        short = replace(labels[i], " (kh-dependent)" => "")
        dir = delta < 0 ? "✓ improves" : "✗ worsens"
        @printf("  %-35s  %s  ΔRMSE=%+.4f m   ΔBSS=%+.3f\n",
                short, dir, delta, dbss)
    end
end

# Summary
println("\n╔ Summary ╗")
best_idx = argmin([mean(df.rmse_m) for df in dfs])
println("  Best performer: $(labels[best_idx])")
println("  Mean RMSE: $(round(mean(dfs[best_idx].rmse_m), digits=3)) m")
println("  Mean BSS:  $(round(mean(dfs[best_idx].bss), digits=3))")

println("\nDone.")
