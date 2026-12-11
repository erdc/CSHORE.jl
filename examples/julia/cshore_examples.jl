using CSHORE, CairoMakie, NCDatasets, Printf

const HOUR = 3600.0
const DAY = 86400.0

"Piecewise-linear interpolation of the points (xp, yp) at x (a number); held constant outside."
function interp1(xp, yp, x::Real)
    x <= xp[1] && return float(yp[1])
    x >= xp[end] && return float(yp[end])
    i = searchsortedlast(xp, x)
    return yp[i] + (yp[i+1] - yp[i]) * (x - xp[i]) / (xp[i+1] - xp[i])
end
interp1(xp, yp, x::AbstractVector) = [interp1(xp, yp, xi) for xi in x]

"A profile through a few surveyed points: returns x (every `spacing` m) and z."
function profile_from_points(xp, zp; spacing = 1.0)
    x = collect(xp[1]:spacing:xp[end])
    return x, interp1(xp, zp, x)
end

"""
A sandy beach: concave shoreface, planar foreshore, berm, dune.
Returns x (m, increasing landward, 0 = offshore boundary) and z (m, positive up).
"""
function sandy_profile(; depth_offshore = 9.0, dune_crest = 6.0, berm = 1.6, length = 420.0, spacing = 2.0,
                         foreshore_slope = 1 / 12, dune_slope = 1 / 2.5, berm_width = 18.0, crest_width = 14.0)
    x_crest = length - crest_width
    x_toe = x_crest - (dune_crest - berm) / dune_slope
    x_berm = x_toe - berm_width
    x_shore = x_berm - berm / foreshore_slope
    x_low = x_shore - 1.0 / foreshore_slope
    a = (depth_offshore - 1.0) / x_low^(2 / 3)
    x = collect(0.0:spacing:length)
    z = map(x) do xi
        xi < x_low  ? -1.0 - a * abs(x_low - xi)^(2 / 3) :
        xi < x_berm ? (xi - x_shore) * foreshore_slope :
        xi < x_toe  ? berm + 0.2 * (xi - x_berm) / berm_width :
        xi < x_crest ? berm + 0.2 + (xi - x_toe) * (dune_crest - berm - 0.2) / (x_crest - x_toe) : dune_crest
    end
    n = Base.length(x)
    zs = [sum(z[clamp(j, 1, n)] for j in i-2:i+2) / 5 for i in 1:n]
    zs[1] = z[1]
    return x, zs
end

"A storm that builds and decays as sin²: returns time (s), hrms (m), tp (s), swl (m)."
function storm(; hours = 18.0, step_h = 1.0, hrms_calm = 0.7, hrms_peak = 2.1, tp_calm = 7.0, tp_peak = 10.0,
                 swl_calm = 0.3, surge_peak = 1.5)
    t = collect(0.0:step_h:hours) .* HOUR
    s = @. sin(pi * t / t[end])^2
    return t, hrms_calm .+ (hrms_peak - hrms_calm) .* s, tp_calm .+ (tp_peak - tp_calm) .* s, swl_calm .+ surge_peak .* s
end

"""
    run_case(cfg, folder; interval_s = 0, composition = false, T_profile = false, transport = false)

Run a configuration and write `folder/output.nc`. `interval_s`: time between saved profiles (0 = every
forcing window). The three switches add the large optional fields. Returns
`(cfg, state, res, mode, wall_s, residual, file)`; `residual` is the sediment-budget residual (m³/m; NaN
on a fixed bed).
"""
function run_case(cfg, folder; interval_s = 0.0, composition = false, T_profile = false, transport = false,
                  outfile = "output.nc")
    mkpath(folder)
    file = joinpath(folder, outfile)
    isfile(file) && rm(file)
    out = Output(outdir = folder, outfile = outfile, interval_s = interval_s,
                 composition = composition, T_profile = T_profile, transport = transport)
    wall_s = @elapsed state = run_simulation!(cfg, out)
    morph = cfg.user.bed.sediment !== nothing && cfg.user.bed.morphodynamic !== false
    residual = morph ? mass_budget_terms(state, cfg, 1).residual : NaN
    return (; cfg, state, res = read_results(file), mode = cfg.user.mode, wall_s, residual, file)
end

"""
    read_results(file) -> NamedTuple

Read a CSHORE NetCDF file. Fields over space and time are `(nx, ntime)`.

    x, time            position (m), model time (s)
    zb, dz             bed elevation and bed change since the start (m; negative = erosion)
    depth, hrms, setup mean depth, rms wave height, wave setup (m); NaN where dry
    eta                mean water surface zb + depth (m); NaN where dry
    umean, vmean       mean cross-shore and alongshore current (m/s)
    swl                still-water level the model used (ntime)
    runup_z, R2, twl_R2  swash limit, 2 % run-up above still water, swl + R2 (ntime)
    grain_sizes, fractions (nx, nclass, ntime), d50_surface   with saved composition, else nothing
    thaw_depth, frozen_table                                  with the thermal model, else nothing
    water_table                                               with the groundwater model, else nothing
"""
function read_results(file)
    NCDataset(file) do ds
        get2(name) = haskey(ds, name) ? Float64.(ds[name].var[:, :]) : nothing
        get1(name) = haskey(ds, name) ? Float64.(ds[name].var[:]) : nothing
        x, time, zb, h = get1("x"), get1("time"), get2("zb"), get2("h")
        wet = h .> 1e-6
        dry_nan(a) = a === nothing ? nothing : ifelse.(wet, a, NaN)
        setup = get2("wsetup")
        swl = zb[1, :] .+ h[1, :] .- setup[1, :]
        wet[1, 1] || (swl[1] = NaN)
        R2, twl = get1("runup_R2p"), get1("twl_R2p")
        R2 === nothing || (R2[1] = NaN; twl[1] = NaN)
        grain_sizes = fractions = nothing
        if haskey(ds, "bed_mass")
            top = max.(Float64.(ds["bed_mass"].var[:, 1, :, :]), 0.0)
            tot = sum(top; dims = 2)
            fractions = ifelse.(tot .> 0, top ./ ifelse.(tot .> 0, tot, 1.0), NaN)
            grain_sizes = get1("fraction")
        end
        gw = get2("gw_eta")
        (gw === nothing || all(iszero, gw)) && (gw = nothing)
        return (; file, x, time, zb, dz = zb .- zb[:, 1], depth = dry_nan(h), hrms = dry_nan(get2("hrms")),
                  setup = dry_nan(setup), eta = dry_nan(zb .+ h), umean = dry_nan(get2("umean")),
                  vmean = dry_nan(get2("vmean")), swl, runup_z = get1("runup_z"), R2, twl_R2 = twl,
                  grain_sizes, fractions, d50_surface = get2("d50_surface"),
                  thaw_depth = get2("ALT"), frozen_table = get2("zb_hard"), water_table = gw)
    end
end

"Width of the cell around each node (m): the weights of a volume integral on a non-uniform grid."
cell_width(x) = [(x[min(i + 1, end)] - x[max(i - 1, 1)]) / ((i == 1 || i == length(x)) ? 1 : 2) for i in eachindex(x)]

"Position of the most seaward up-crossing of `level` on the profile (NaN if none)."
function contour_x(x, z, level)
    i = findfirst(i -> z[i] < level <= z[i+1], 1:length(x)-1)
    return i === nothing ? NaN : x[i] + (level - z[i]) * (x[i+1] - x[i]) / (z[i+1] - z[i])
end

"Key numbers of a run: largest erosion and deposition (m) and where, eroded volume (m³/m), nodes."
function summarize(res)
    dz = res.dz[:, end]
    ie, ia = argmin(dz), argmax(dz)
    return (nodes = length(res.x), max_erosion = 0.0 - dz[ie], x_max_erosion = res.x[ie],
            max_accretion = dz[ia], x_max_accretion = res.x[ia],
            eroded_volume = -sum(min.(dz, 0.0) .* cell_width(res.x)))
end

"Write `folder/final_profile.csv` (x, z_initial, z_final, dz, hrms_max) for a spreadsheet or MATLAB."
function export_csv(res, folder)
    path = joinpath(folder, "final_profile.csv")
    hmax = [maximum(v -> isnan(v) ? 0.0 : v, row) for row in eachrow(res.hrms)]
    open(path, "w") do io
        println(io, "x,z_initial,z_final,dz,hrms_max")
        for i in eachindex(res.x)
            @printf(io, "%g,%.6g,%.6g,%.6g,%.6g\n", res.x[i], res.zb[i, 1], res.zb[i, end], res.dz[i, end], hmax[i])
        end
    end
    return path
end

const COLORS = Makie.wong_colors()
const BED0 = :gray40

"Save a figure as PNG; returns the path."
function save_fig(fig, path)
    mkpath(dirname(path))
    save(path, fig; px_per_unit = 1.5)
    println("  figure: ", path)
    return path
end

panel(pos; kw...) = Axis(pos; xgridcolor = (:black, 0.08), ygridcolor = (:black, 0.08), titlealign = :left,
                         titlefont = :regular, titlesize = 13, kw...)
legend!(ax; position = :lt) = axislegend(ax; position, framevisible = false, labelsize = 11, rowgap = 0)
finite_max(a) = maximum(v -> isnan(v) ? -Inf : v, a)

"The highest mean water surface reached at each node over the run (NaN where never wet)."
function high_water(res)
    m = [finite_max(row) for row in eachrow(res.eta)]
    return ifelse.(isfinite.(m), m, NaN)
end

function draw_profile!(ax, res; frozen = true)
    hw = high_water(res)
    top = ifelse.(isnan.(hw), res.zb[:, end], hw)
    band!(ax, res.x, min.(res.zb[:, end], top), top; color = (COLORS[1], 0.15), label = "highest water level")
    if frozen && res.frozen_table !== nothing
        lines!(ax, res.x, res.frozen_table[:, end]; color = COLORS[6], linestyle = :dash, label = "frozen ground, final")
    end
    lines!(ax, res.x, res.zb[:, 1]; color = BED0, linewidth = 1.5, label = "initial bed")
    lines!(ax, res.x, res.zb[:, end]; color = COLORS[6], linewidth = 2, label = "final bed")
end

"Initial and final bed with the highest water level reached (and the frozen ground, if thermal)."
function plot_profile(res; title = "", xlim = nothing, ylim = nothing)
    fig = Figure(size = (900, 420))
    ax = panel(fig[1, 1]; title, xlabel = "cross-shore distance x (m)", ylabel = "elevation (m)")
    draw_profile!(ax, res)
    xlim === nothing || xlims!(ax, xlim...)
    ylim === nothing || ylims!(ax, ylim...)
    legend!(ax)
    return fig
end

"Bed change in space and time (blue = deposition, red = erosion)."
function plot_bed_change(res; title = "")
    fig = Figure(size = (900, 420))
    ax = panel(fig[1, 1]; title, xlabel = "cross-shore distance x (m)", ylabel = "time (hours)")
    m = max(maximum(abs, res.dz), 1e-3)
    hm = heatmap!(ax, res.x, res.time ./ HOUR, res.dz; colormap = :RdBu, colorrange = (-m, m))
    Colorbar(fig[1, 2], hm; label = "bed change (m)")
    return fig
end

"One page: profile, final bed change, and the forcing and run-up through time."
function plot_overview(res; title = "")
    fig = Figure(size = (900, 900))
    a1 = panel(fig[1, 1]; title, ylabel = "elevation (m)")
    draw_profile!(a1, res); legend!(a1)
    a2 = panel(fig[2, 1]; ylabel = "bed change (m)", xlabel = "cross-shore distance x (m)")
    hlines!(a2, 0; color = :gray70)
    lines!(a2, res.x, res.dz[:, end]; color = COLORS[6])
    linkxaxes!(a1, a2)
    a3 = panel(fig[3, 1]; ylabel = "level or height (m)", xlabel = "time (hours)")
    th = res.time ./ HOUR
    lines!(a3, th, res.hrms[1, :]; color = COLORS[1], label = "Hrms at the offshore boundary")
    lines!(a3, th, res.swl; color = COLORS[2], label = "still-water level")
    lines!(a3, th, res.twl_R2; color = COLORS[3], label = "2 % run-up level")
    lines!(a3, th, res.runup_z; color = COLORS[4], linestyle = :dash, label = "swash limit")
    legend!(a3)
    return fig
end

"Several runs of one case: final beds on top, bed change below."
function plot_compare(results, labels; title = "", xlim = nothing, ylim = nothing)
    fig = Figure(size = (900, 700))
    a1 = panel(fig[1, 1]; title, ylabel = "elevation (m)")
    lines!(a1, results[1].x, results[1].zb[:, 1]; color = BED0, linewidth = 1.5, label = "initial bed")
    a2 = panel(fig[2, 1]; ylabel = "bed change (m)", xlabel = "cross-shore distance x (m)")
    hlines!(a2, 0; color = :gray70)
    for (i, (r, lab)) in enumerate(zip(results, labels))
        lines!(a1, r.x, r.zb[:, end]; color = COLORS[i], label = "final, " * lab)
        lines!(a2, r.x, r.dz[:, end]; color = COLORS[i], label = lab)
    end
    linkxaxes!(a1, a2)
    xlim === nothing || xlims!(a2, xlim...)
    ylim === nothing || ylims!(a1, ylim...)
    legend!(a1)
    return fig
end

"Several grain sizes: mean surface grain size (start, end) and the final surface fractions."
function plot_composition(res; title = "")
    res.fractions === nothing && error("plot_composition: the run saved no composition (Output(composition = true))")
    fig = Figure(size = (900, 800))
    a1 = panel(fig[1, 1]; title, ylabel = "elevation (m)")
    draw_profile!(a1, res; frozen = false); legend!(a1)
    a2 = panel(fig[2, 1]; ylabel = "surface mean grain size (mm)")
    lines!(a2, res.x, res.d50_surface[:, 1] .* 1e3; color = BED0, label = "start")
    lines!(a2, res.x, res.d50_surface[:, end] .* 1e3; color = COLORS[6], label = "end")
    legend!(a2)
    a3 = panel(fig[3, 1]; ylabel = "surface fraction, end", xlabel = "cross-shore distance x (m)")
    for k in eachindex(res.grain_sizes)
        lines!(a3, res.x, res.fractions[:, k, end]; color = COLORS[k], label = @sprintf("%.2g mm", res.grain_sizes[k] * 1e3))
    end
    ylims!(a3, 0, 1); legend!(a3)
    linkxaxes!(a1, a2, a3)
    return fig
end

"Thermal runs: the final profile with the frozen ground, and the thaw depth through time at `at_x`."
function plot_thaw(res; at_x, title = "", xlim = nothing, ylim = nothing)
    res.thaw_depth === nothing && error("plot_thaw: not a thermal run")
    fig = Figure(size = (900, 700))
    a1 = panel(fig[1, 1]; title, xlabel = "cross-shore distance x (m)", ylabel = "elevation (m)")
    draw_profile!(a1, res)
    xlim === nothing || xlims!(a1, xlim...)
    ylim === nothing || ylims!(a1, ylim...)
    legend!(a1)
    a2 = panel(fig[2, 1]; xlabel = "time (days)", ylabel = "thaw depth (m)")
    for (i, xa) in enumerate(at_x)
        j = argmin(abs.(res.x .- xa))
        lines!(a2, res.time ./ DAY, res.thaw_depth[j, :]; color = COLORS[i], label = @sprintf("x = %.0f m (bed %.1f m)", res.x[j], res.zb[j, 1]))
    end
    legend!(a2)
    return fig
end

"Groundwater runs: the range of the water table over the last `window_s` seconds, and its history at `at_x`."
function plot_water_table(results, labels; at_x, window_s, title = "", xlim = nothing, ylim = nothing)
    fig = Figure(size = (900, 700))
    a1 = panel(fig[1, 1]; title, xlabel = "cross-shore distance x (m)", ylabel = "elevation (m)")
    a2 = panel(fig[2, 1]; xlabel = "time (hours)", ylabel = "elevation (m)")
    r1 = results[1]
    lines!(a2, r1.time ./ HOUR, r1.swl; color = :gray60, label = "tide (still-water level)")
    for (i, (r, lab)) in enumerate(zip(results, labels))
        last = r.time .> r.time[end] - window_s
        wt = min.(r.water_table[:, last], r.zb[:, last])
        band!(a1, r.x, vec(minimum(wt; dims = 2)), vec(maximum(wt; dims = 2)); color = (COLORS[i], 0.4),
              label = "water table over the last tide, " * lab)
        j = argmin(abs.(r.x .- at_x))
        lines!(a2, r.time ./ HOUR, r.water_table[j, :]; color = COLORS[i], label = @sprintf("water table at x = %.0f m, %s", r.x[j], lab))
    end
    lines!(a1, r1.x, r1.zb[:, 1]; color = :black, linewidth = 1.5, label = "bed")
    xlim === nothing || xlims!(a1, xlim...)
    ylim === nothing || ylims!(a1, ylim...)
    legend!(a1)
    Legend(fig[3, 1], a2; orientation = :horizontal, framevisible = false, labelsize = 11)
    return fig
end
