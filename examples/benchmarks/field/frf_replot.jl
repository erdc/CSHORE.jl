#==============================================================================
frf_replot.jl — Re-plot deliverables from a finished FRF Duck hindcast,
                without re-running CSHORE. Reads `intermediate_profiles.nc`
                + `skill_summary.csv` from the chosen window's output dir.

Run:
    WINDOW=sandyduck julia --project=examples examples/benchmarks/field/frf_replot.jl
    WINDOW=test      julia --project=examples examples/benchmarks/field/frf_replot.jl
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Dates, Statistics
using DataFrames
import CSV
import NCDatasets
const CM = CSHORE.CairoMakie

const WINDOW = lowercase(get(ENV, "WINDOW", "sandyduck"))
const OUTDIR = joinpath(@__DIR__, "..", "output", "frf_duck_$(WINDOW)")
isdir(OUTDIR) || error("Output directory does not exist: $OUTDIR")

# ------------------------------------------------------------------
# Load
# ------------------------------------------------------------------
ncpath = joinpath(OUTDIR, "intermediate_profiles.nc")
isfile(ncpath) || error("Missing $ncpath — run frf_duck_hindcast.jl first")

skill = CSV.read(joinpath(OUTDIR, "skill_summary.csv"), DataFrame;
                 types=Dict(:date_start=>DateTime, :date_end=>DateTime))
nseg = nrow(skill)
println("Loaded $nseg segments from $OUTDIR")

# Read all per-segment profile arrays (variable length, padded with NaN)
ds = NCDatasets.NCDataset(ncpath, "r")
x_raw      = ds["x_frf"][:, :]
z_init_raw = ds["z_obs_initial"][:, :]
z_obs_raw  = ds["z_obs_final"][:, :]
z_mod_raw  = ds["z_mod_final"][:, :]
NCDatasets.close(ds)

# ------------------------------------------------------------------
# Resample all segments onto a common xFRF grid
# ------------------------------------------------------------------
function linear_interp(xp::AbstractVector, yp::AbstractVector, xi::Real)
    xi <= xp[1]   && return yp[1]
    xi >= xp[end] && return yp[end]
    i = searchsortedlast(xp, xi)
    i = clamp(i, 1, length(xp)-1)
    w = (xi - xp[i]) / (xp[i+1] - xp[i])
    return (1-w)*yp[i] + w*yp[i+1]
end

# Common grid: cover the typical FRF survey range, dx = 2 m
const X_COMMON = collect(70.0 : 2.0 : 400.0)
const NX = length(X_COMMON)

z_obs_grid = fill(NaN, NX, nseg + 1)   # +1 to include initial of seg 1
z_mod_grid = fill(NaN, NX, nseg + 1)
times_grid = Vector{DateTime}(undef, nseg + 1)

# Initial observation (start of segment 1) — observed only, no model yet
for k in 1:nseg
    n = count(!ismissing, x_raw[:, k])
    if n < 2; continue; end
    xs = collect(skipmissing(x_raw[1:n, k]))
    if k == 1
        zinit = collect(skipmissing(z_init_raw[1:n, k]))
        # xs is sorted shore→offshore in our writer; sort defensively
        order = sortperm(xs)
        xs_s = xs[order]; z_s = zinit[order]
        for i in 1:NX
            xi = X_COMMON[i]
            xi >= xs_s[1] && xi <= xs_s[end] || continue
            z_obs_grid[i, 1] = linear_interp(xs_s, z_s, xi)
            z_mod_grid[i, 1] = z_obs_grid[i, 1]   # model = obs at t0
        end
        times_grid[1] = skill.date_start[1]
    end
    # Final of segment k
    zobs = collect(skipmissing(z_obs_raw[1:n, k]))
    zmod = collect(skipmissing(z_mod_raw[1:n, k]))
    order = sortperm(xs)
    xs_s   = xs[order]
    zobs_s = zobs[order]
    zmod_s = zmod[order]
    for i in 1:NX
        xi = X_COMMON[i]
        xi >= xs_s[1] && xi <= xs_s[end] || continue
        z_obs_grid[i, k+1] = linear_interp(xs_s, zobs_s, xi)
        z_mod_grid[i, k+1] = linear_interp(xs_s, zmod_s, xi)
    end
    times_grid[k+1] = skill.date_end[k]
end

z_diff_grid = z_mod_grid .- z_obs_grid

@printf("Common grid: %d x-nodes [%.0f, %.0f] m   x  %d time snapshots\n",
        NX, X_COMMON[1], X_COMMON[end], length(times_grid))

# ------------------------------------------------------------------
# Hovmöller — time on y-axis, xFRF on x-axis, elevation as color
# ------------------------------------------------------------------
function _years(ts::Vector{DateTime})
    [datetime2unix(t) / 86400 / 365.25 + 1970.0 for t in ts]
end

t_yr = _years(times_grid)
zlim = extrema(filter(!isnan, vcat(vec(z_obs_grid), vec(z_mod_grid))))
zclip = (max(zlim[1], -6.0), min(zlim[2], 6.0))
diff_lim = let v = filter(!isnan, vec(z_diff_grid))
    isempty(v) ? (-1.0, 1.0) : (-1.0, 1.0)  # symmetric clip at ±1 m
end

fig = CM.Figure(size=(1500, 1100), backgroundcolor=:white)

ax1 = CM.Axis(fig[1,1], xlabel="xFRF (m)", ylabel="Year",
              title="Observed bed elevation z(x, t)")
hm1 = CM.heatmap!(ax1, X_COMMON, t_yr, z_obs_grid;
                  colormap=:roma, colorrange=zclip, nan_color=:transparent)
CM.Colorbar(fig[1,2], hm1; label="z (m NAVD88)")

ax2 = CM.Axis(fig[1,3], xlabel="xFRF (m)", ylabel="Year",
              title="Modelled bed elevation z(x, t)")
hm2 = CM.heatmap!(ax2, X_COMMON, t_yr, z_mod_grid;
                  colormap=:roma, colorrange=zclip, nan_color=:transparent)
CM.Colorbar(fig[1,4], hm2; label="z (m NAVD88)")

ax3 = CM.Axis(fig[2,1:3], xlabel="xFRF (m)", ylabel="Year",
              title="Model − Observation Δz(x, t)")
hm3 = CM.heatmap!(ax3, X_COMMON, t_yr, z_diff_grid;
                  colormap=:vik, colorrange=diff_lim, nan_color=:transparent)
CM.Colorbar(fig[2,4], hm3; label="Δz (m)")

# Mark survey dates as faint horizontal lines
for t in t_yr
    for ax in (ax1, ax2, ax3)
        CM.hlines!(ax, [t]; color=(:black, 0.06), linewidth=0.4)
    end
end

CM.Label(fig[0, 1:4], "FRF Duck — y≈960 m — $WINDOW window — observed vs modelled bed evolution",
         fontsize=18, halign=:center)

outfile = joinpath(OUTDIR, "profile_evolution_obs_vs_mod.png")
CM.save(outfile, fig; px_per_unit=2)
println("wrote $outfile")

# ------------------------------------------------------------------
# Profile-overlay companion plot — both observed and modelled traces
# coloured by date, side-by-side. Useful when you want to see the
# actual profile shape rather than the heatmap colour at each cell.
# ------------------------------------------------------------------
fig2 = CM.Figure(size=(1600, 700), backgroundcolor=:white)
cmap = CM.cgrad(:viridis, length(times_grid); categorical=true)

ax_obs = CM.Axis(fig2[1,1], xlabel="xFRF (m)", ylabel="Elevation (m NAVD88)",
                 title="Observed profiles")
ax_mod = CM.Axis(fig2[1,2], xlabel="xFRF (m)", ylabel="Elevation (m NAVD88)",
                 title="Modelled profiles (anchored to obs at each segment start)")

for k in 1:length(times_grid)
    valid_o = .!isnan.(z_obs_grid[:, k])
    valid_m = .!isnan.(z_mod_grid[:, k])
    if any(valid_o)
        CM.lines!(ax_obs, X_COMMON[valid_o], z_obs_grid[valid_o, k];
                  color=cmap[k], linewidth=0.9)
    end
    if any(valid_m)
        CM.lines!(ax_mod, X_COMMON[valid_m], z_mod_grid[valid_m, k];
                  color=cmap[k], linewidth=0.9)
    end
end
# Add date label legend at the corners
years = unique(year.(times_grid))
CM.text!(ax_obs, X_COMMON[1] + 5, 6.5;
         text=Dates.format(times_grid[1], "yyyy-mm") * "  →  " *
              Dates.format(times_grid[end], "yyyy-mm"),
         fontsize=11)
CM.linkaxes!(ax_obs, ax_mod)
CM.Label(fig2[0, 1:2],
         "FRF Duck — y≈960 m — $WINDOW — profile traces (color = chronology)",
         fontsize=18, halign=:center)
outfile2 = joinpath(OUTDIR, "profile_overlay_obs_vs_mod.png")
CM.save(outfile2, fig2; px_per_unit=2)
println("wrote $outfile2")

# ------------------------------------------------------------------
# Cross-section traces for a few selected x-locations (bar zone, foreshore)
# ------------------------------------------------------------------
trace_xs = [120.0, 180.0, 240.0, 300.0]   # m FRF — typical bar / trough zone
fig3 = CM.Figure(size=(1400, 800), backgroundcolor=:white)
for (k, xt) in enumerate(trace_xs)
    j = argmin(abs.(X_COMMON .- xt))
    ax = CM.Axis(fig3[((k-1)÷2)+1, ((k-1)%2)+1],
                 xlabel="Year", ylabel="z (m NAVD88)",
                 title=@sprintf("xFRF = %.0f m (col %d)", xt, j))
    CM.lines!(ax, t_yr, z_obs_grid[j, :]; color=:steelblue, linewidth=1.4, label="Observed")
    CM.lines!(ax, t_yr, z_mod_grid[j, :]; color=:firebrick, linewidth=1.4, label="Modelled")
    CM.axislegend(ax; position=:lb, labelsize=9)
end
CM.Label(fig3[0, 1:2],
         "FRF Duck — y≈960 m — $WINDOW — z(t) at fixed cross-shore stations",
         fontsize=18, halign=:center)
outfile3 = joinpath(OUTDIR, "profile_traces_at_x.png")
CM.save(outfile3, fig3; px_per_unit=2)
println("wrote $outfile3")

println("\nDone.  3 new plots saved in $OUTDIR")
