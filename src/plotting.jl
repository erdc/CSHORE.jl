#==============================================================================
plotting.jl -- Visualization utilities for CSHORE.jl using CairoMakie.

All plotting functions return a CairoMakie `Figure` object. Use `save_figure`
to write to disk (PNG, PDF, SVG, etc.).

This file is `include()`d inside `module CSHORE`, so types like `CshoreState`
are available without qualification. CairoMakie is imported with a prefix to
avoid namespace pollution.
==============================================================================#

import CairoMakie
import NCDatasets
import Dates

# ---------------------------------------------------------------------------
# Style helpers
# ---------------------------------------------------------------------------

const _PLOT_THEME = CairoMakie.Theme(
    backgroundcolor = :white,
    Axis = (
        xgridvisible  = true,
        ygridvisible  = true,
        xgridstyle    = :dash,
        ygridstyle    = :dash,
        xgridalpha    = 0.3,
        ygridalpha    = 0.3,
    ),
)

function _with_theme(f)
    CairoMakie.with_theme(f, _PLOT_THEME)
end

"""
    _time_unit(total_seconds) -> (divisor, label, fmt)

Choose an appropriate time unit based on the total duration:
- < 200 hours  → hours
- < 2 years    → days
- ≥ 2 years    → years
"""
function _time_unit(total_seconds::Real)
    total_hours = total_seconds / 3600.0
    if total_hours < 200
        return 3600.0, "Time (hours)", "%.1f h"
    elseif total_hours < 2 * 365.25 * 24
        return 86400.0, "Time (days)", "%.1f d"
    else
        return 365.25 * 86400.0, "Time (years)", "%.2f yr"
    end
end

"""
    _seconds_to_display(seconds_vec) -> (display_vec, axis_label)

Convert a vector of times in seconds to the best display unit.
"""
function _seconds_to_display(seconds_vec::AbstractVector{<:Real})
    total = length(seconds_vec) > 0 ? maximum(seconds_vec) - minimum(seconds_vec) : 0.0
    divisor, label, _ = _time_unit(total)
    return Float64.(seconds_vec) ./ divisor, label
end

"""
    _format_time(seconds, total_seconds) -> String

Format a single time value with the appropriate unit.
"""
function _format_time(seconds::Real, total_seconds::Real)
    divisor, _, _ = _time_unit(total_seconds)
    val = seconds / divisor
    if divisor == 3600.0
        return @sprintf("t = %.1f h", val)
    elseif divisor == 86400.0
        return @sprintf("t = %.1f d", val)
    else
        return @sprintf("t = %.2f yr", val)
    end
end

# ---------------------------------------------------------------------------
# 1. plot_profile
# ---------------------------------------------------------------------------

"""
    plot_profile(x, z; hardbottom_z=nothing, title="", swl=0.0)

Plot a single cross-shore profile.

Arguments:
- `x` : cross-shore coordinate vector (m, increasing offshore)
- `z` : bed elevation vector (m, NAVD88 or local datum)
- `hardbottom_z` : optional vector of hardbottom elevation; if provided, the
  region between `z` and `hardbottom_z` is shaded to indicate erodible sediment.
- `title` : figure title string
- `swl` : still water level to draw as a horizontal line

Returns a `CairoMakie.Figure`.
"""
function plot_profile(x::AbstractVector, z::AbstractVector;
                      hardbottom_z::Union{Nothing,AbstractVector}=nothing,
                      title::AbstractString="",
                      swl::Real=0.0)
    length(x) == 0 && return _empty_figure("plot_profile: empty input")
    _with_theme() do
        fig = CairoMakie.Figure(size=(900, 400))
        ax  = CairoMakie.Axis(fig[1,1];
            xlabel = "Cross-shore distance (m)",
            ylabel = "Elevation (m)",
            title  = isempty(title) ? "Cross-shore profile" : title,
        )

        # Hardbottom shading (sediment layer between hardbottom and bed)
        if hardbottom_z !== nothing && length(hardbottom_z) == length(x)
            CairoMakie.band!(ax, x, hardbottom_z, z;
                color = (:sandybrown, 0.4), label = "Erodible sediment")
            CairoMakie.lines!(ax, x, hardbottom_z;
                color = :sienna, linewidth = 1.5, linestyle = :dash,
                label = "Hardbottom")
        end

        # Bed profile
        CairoMakie.lines!(ax, x, z; color = :black, linewidth = 2.0, label = "Bed")

        # Still water level
        CairoMakie.hlines!(ax, [swl]; color = :dodgerblue, linewidth = 1.0,
            linestyle = :dashdot, label = "SWL = $(round(swl; digits=2)) m")

        # Water fill below SWL
        z_clip = [min(zi, swl) for zi in z]
        CairoMakie.band!(ax, x, z_clip, fill(swl, length(x));
            color = (:dodgerblue, 0.15))

        CairoMakie.axislegend(ax; position = :rt, framevisible = false)
        fig
    end
end

# ---------------------------------------------------------------------------
# 2. plot_profile_evolution
# ---------------------------------------------------------------------------

"""
    plot_profile_evolution(nc_file; snapshots=5, title="")

Read a CSHORE.jl NetCDF output file and overlay `snapshots` bed-profile
snapshots at evenly-spaced time indices. Returns a `CairoMakie.Figure`.
"""
function plot_profile_evolution(nc_file::AbstractString;
                                snapshots::Int=5,
                                title::AbstractString="")
    isfile(nc_file) || error("NetCDF file not found: $nc_file")
    _with_theme() do
        NCDatasets.NCDataset(nc_file, "r") do ds
            x    = Array(ds["x"])
            zb_raw = Array(ds["zb"])        # (nx, nt) in NetCDF
            zb   = permutedims(zb_raw)      # → (nt, nx) for indexing
            time_raw = Array(ds["time"])
            # Convert DateTime → seconds from start, or keep Float64 as-is
            time = if eltype(time_raw) <: Dates.AbstractDateTime
                t0 = time_raw[1]
                Float64[Dates.value(t - t0) / 1000.0 for t in time_raw]
            else
                Float64.(time_raw)
            end
            nt   = size(zb, 1)
            nt < 1 && return _empty_figure("plot_profile_evolution: no time steps")

            idxs = _snapshot_indices(nt, snapshots)
            cmap = CairoMakie.cgrad(:viridis, length(idxs); categorical = true)

            fig = CairoMakie.Figure(size = (900, 450))
            ax  = CairoMakie.Axis(fig[1,1];
                xlabel = "Cross-shore distance (m)",
                ylabel = "Elevation (m)",
                title  = isempty(title) ? "Profile evolution" : title,
            )

            total_s = time[end] - time[1]
            for (ci, ti) in enumerate(idxs)
                lbl = _format_time(time[ti], total_s)
                CairoMakie.lines!(ax, x, view(zb, ti, :);
                    color = cmap[ci], linewidth = 1.5, label = lbl)
            end
            CairoMakie.axislegend(ax; position = :rt, framevisible = false)
            fig
        end
    end
end

# ---------------------------------------------------------------------------
# 3. plot_wave_field
# ---------------------------------------------------------------------------

"""
    plot_wave_field(state; l=1)

Three-panel figure of the current wave field:
  - Panel 1: root-mean-square wave height (Hrms)
  - Panel 2: mean water-level setup
  - Panel 3: total water depth

`l` selects the cross-shore line (default 1). Returns a `CairoMakie.Figure`.
"""
function plot_wave_field(state::CshoreState; l::Int=1)
    jm = _safe_jmax(state, l)
    jm < 2 && return _empty_figure("plot_wave_field: jmax < 2")
    _with_theme() do
        x = view(state.xb, 1:jm)
        fig = CairoMakie.Figure(size = (900, 700))

        ax1 = CairoMakie.Axis(fig[1,1]; ylabel = "Hrms (m)", title = "Wave field (line $l)")
        CairoMakie.lines!(ax1, x, view(state.hrms, 1:jm); color = :teal, linewidth = 1.5)

        ax2 = CairoMakie.Axis(fig[2,1]; ylabel = "Setup (m)")
        CairoMakie.lines!(ax2, x, view(state.wsetup, 1:jm); color = :coral, linewidth = 1.5)

        ax3 = CairoMakie.Axis(fig[3,1]; xlabel = "Cross-shore distance (m)",
                                         ylabel = "Depth (m)")
        CairoMakie.lines!(ax3, x, view(state.h, 1:jm); color = :steelblue, linewidth = 1.5)

        CairoMakie.linkxaxes!(ax1, ax2, ax3)
        CairoMakie.hidexdecorations!(ax1; grid = false)
        CairoMakie.hidexdecorations!(ax2; grid = false)
        fig
    end
end

# ---------------------------------------------------------------------------
# 4. plot_transport
# ---------------------------------------------------------------------------

"""
    plot_transport(state; l=1, fraction=1)

Two-panel transport-rate figure:
  - Panel 1: cross-shore bedload (QBX) and suspended (QSX)
  - Panel 2: longshore bedload (QBY) and suspended (QSY)

`fraction` selects the grain-size class index. Returns a `CairoMakie.Figure`.
"""
function plot_transport(state::CshoreState; l::Int=1, fraction::Int=1)
    jm = _safe_jmax(state, l)
    jm < 2 && return _empty_figure("plot_transport: jmax < 2")
    _with_theme() do
        x   = view(state.xb, 1:jm)
        fig = CairoMakie.Figure(size = (900, 550))

        ax1 = CairoMakie.Axis(fig[1,1]; ylabel = "Transport rate (m\u00b3/m/s)",
                                         title  = "Sediment transport (fraction $fraction, line $l)")
        CairoMakie.lines!(ax1, x, view(state.qbx, 1:jm, fraction);
            color = :darkorange, linewidth = 1.5, label = "QBX (bedload)")
        CairoMakie.lines!(ax1, x, view(state.qsx, 1:jm, fraction);
            color = :purple, linewidth = 1.5, label = "QSX (suspended)")
        CairoMakie.axislegend(ax1; position = :rt, framevisible = false)

        ax2 = CairoMakie.Axis(fig[2,1]; xlabel = "Cross-shore distance (m)",
                                         ylabel = "Transport rate (m\u00b3/m/s)")
        CairoMakie.lines!(ax2, x, view(state.qby, 1:jm, fraction);
            color = :darkorange, linewidth = 1.5, linestyle = :dash, label = "QBY (bedload)")
        CairoMakie.lines!(ax2, x, view(state.qsy, 1:jm, fraction);
            color = :purple, linewidth = 1.5, linestyle = :dash, label = "QSY (suspended)")
        CairoMakie.axislegend(ax2; position = :rt, framevisible = false)

        CairoMakie.linkxaxes!(ax1, ax2)
        CairoMakie.hidexdecorations!(ax1; grid = false)
        fig
    end
end

# ---------------------------------------------------------------------------
# 5. plot_hovmoller
# ---------------------------------------------------------------------------

"""
    plot_hovmoller(nc_file; var=:zb, title="")

Space-time (Hovmoller) heatmap from a CSHORE.jl NetCDF output file. The
variable must be 2D with dimensions `(time, x)`.

Supported variables: `:zb`, `:hrms`, `:h`, `:wsetup`, `:q_total`,
`:d50_surface`, or any string name present in the file.

Returns a `CairoMakie.Figure`.
"""
function plot_hovmoller(nc_file::AbstractString;
                        var::Union{Symbol,String}=:zb,
                        title::AbstractString="")
    isfile(nc_file) || error("NetCDF file not found: $nc_file")
    varname = string(var)
    _with_theme() do
        NCDatasets.NCDataset(nc_file, "r") do ds
            haskey(ds, varname) || error("Variable '$varname' not found in $nc_file")
            x    = Array(ds["x"])
            time_raw = Array(ds["time"])
            # Convert to seconds from start
            time_s = if eltype(time_raw) <: Dates.AbstractDateTime
                t0 = time_raw[1]
                Float64[Dates.value(t - t0) / 1000.0 for t in time_raw]
            else
                Float64.(time_raw)
            end
            time_display, time_label = _seconds_to_display(time_s)
            data_raw = Array(ds[varname])       # (nx, nt) in NetCDF
            data = permutedims(data_raw)        # → (nt, nx)

            # Display d50 in mm if applicable
            is_d50 = occursin("d50", varname)
            display_data = is_d50 ? data .* 1e3 : data
            cb_label = is_d50 ? "$varname (mm)" : varname

            size(data, 1) < 1 && return _empty_figure("plot_hovmoller: no time steps")

            fig = CairoMakie.Figure(size = (900, 500))
            ax  = CairoMakie.Axis(fig[1,1];
                xlabel = "Cross-shore distance (m)",
                ylabel = time_label,
                title  = isempty(title) ? varname : title,
            )
            hm = CairoMakie.heatmap!(ax, x, time_display, permutedims(display_data);
                colormap = is_d50 ? CairoMakie.Reverse(:RdYlBu) : :balance)
            CairoMakie.Colorbar(fig[1,2], hm; label = cb_label)
            fig
        end
    end
end

# ---------------------------------------------------------------------------
# 6. plot_mass_balance
# ---------------------------------------------------------------------------

"""
    plot_mass_balance(nc_file)

Plot per-fraction total sediment mass over time from the `bed_mass` variable in
a CSHORE.jl NetCDF file. `bed_mass` has dimensions `(time, fraction, layer, x)`.

Returns a `CairoMakie.Figure`.
"""
function plot_mass_balance(nc_file::AbstractString)
    isfile(nc_file) || error("NetCDF file not found: $nc_file")
    _with_theme() do
        NCDatasets.NCDataset(nc_file, "r") do ds
            haskey(ds, "bed_mass") || error("'bed_mass' not found in $nc_file")
            bm   = Array(ds["bed_mass"])       # (nx, nlayers, nf, nt) from NC
            time_raw = Array(ds["time"])
            time_s = if eltype(time_raw) <: Dates.AbstractDateTime
                t0 = time_raw[1]
                Float64[Dates.value(t - t0) / 1000.0 for t in time_raw]
            else
                Float64.(time_raw)
            end
            time_display, time_label = _seconds_to_display(time_s)

            # Grain size labels from fraction variable
            grain_labels = if haskey(ds, "fraction")
                gs = Array(ds["fraction"])
                [string(round(g * 1e3, digits=3), " mm") for g in gs]
            else
                nothing
            end

            # bm dims from NC: (nx, nlayers, nf, nt)
            nx_bm, nlay, nf, nt = size(bm)
            nt < 1 && return _empty_figure("plot_mass_balance: no time steps")

            # Total mass per fraction = sum over layers and x nodes
            total = zeros(nt, nf)
            for ti in 1:nt, k in 1:nf
                for lay in 1:nlay, j in 1:nx_bm
                    total[ti, k] += max(0.0, bm[j, lay, k, ti])
                end
            end

            fig = CairoMakie.Figure(size = (900, 400))
            ax  = CairoMakie.Axis(fig[1,1];
                xlabel = time_label,
                ylabel = "Total bed mass (kg/m)",
                title  = "Per-fraction mass balance",
            )
            for k in 1:nf
                lbl = grain_labels !== nothing ? grain_labels[k] : "Fraction $k"
                CairoMakie.lines!(ax, time_display, view(total, :, k);
                    linewidth = 1.5, label = lbl)
            end
            CairoMakie.axislegend(ax; position = :rt, framevisible = false)
            fig
        end
    end
end

# ---------------------------------------------------------------------------
# 7. plot_swash
# ---------------------------------------------------------------------------

"""
    plot_swash(state; l=1)

Two-panel swash-zone diagnostic:
  - Panel 1: wet probability (PWET) profile
  - Panel 2: swash depth (HWD) profile

The x-axis is cropped to the swash zone `[jwd, jr]`. Returns a
`CairoMakie.Figure`.
"""
function plot_swash(state::CshoreState; l::Int=1)
    jm = _safe_jmax(state, l)
    # Swash zone bounds
    j1 = max(1, state.jwd)
    j2 = min(jm, state.jr)
    j2 <= j1 && return _empty_figure("plot_swash: no swash zone (jwd=$j1, jr=$j2)")
    _with_theme() do
        rng = j1:j2
        x   = view(state.xb, rng)
        fig = CairoMakie.Figure(size = (900, 500))

        ax1 = CairoMakie.Axis(fig[1,1]; ylabel = "Wet probability",
                                         title  = "Swash zone diagnostics (line $l)")
        CairoMakie.lines!(ax1, x, view(state.pwet, rng);
            color = :teal, linewidth = 1.5)
        CairoMakie.ylims!(ax1, -0.05, 1.05)

        ax2 = CairoMakie.Axis(fig[2,1]; xlabel = "Cross-shore distance (m)",
                                         ylabel = "Swash depth (m)")
        CairoMakie.lines!(ax2, x, view(state.hwd, rng);
            color = :steelblue, linewidth = 1.5)

        CairoMakie.linkxaxes!(ax1, ax2)
        CairoMakie.hidexdecorations!(ax1; grid = false)
        fig
    end
end

# ---------------------------------------------------------------------------
# 8. save_figure
# ---------------------------------------------------------------------------

"""
    save_figure(fig, path; kwargs...)

Convenience wrapper around `CairoMakie.save`. Supported formats depend on the
file extension: `.png`, `.pdf`, `.svg`, `.eps`.

    save_figure(fig, "profile.png"; px_per_unit=2)
"""
# ---------------------------------------------------------------------------
# 8. plot_thermal — thermal/permafrost diagnostics from NetCDF
# ---------------------------------------------------------------------------

"""
    plot_thermal(nc_file; title="") -> CairoMakie.Figure

4-panel thermal diagnostics from a CSHORE.jl NetCDF file that includes
thermal variables (ALT, zb_hard, T_surface):

1. **ALT pcolor** — active layer thickness (x vs time)
2. **T_surface pcolor** — surface temperature (x vs time)
3. **zb vs zb_hard at final time** — profile with permafrost table
4. **Max ALT time series** — seasonal thaw cycle

Requires the NetCDF to have been produced with `config.thermal !== nothing`.
"""
function plot_thermal(nc_file::AbstractString; title::AbstractString="")
    isfile(nc_file) || error("NetCDF file not found: $nc_file")
    _with_theme() do
        NCDatasets.NCDataset(nc_file, "r") do ds
            has_alt = haskey(ds, "ALT")
            has_alt || return _empty_figure("plot_thermal: no ALT variable — run with THERMAL=true")

            x    = Array(ds["x"])
            time_raw = Array(ds["time"])
            time_s = if eltype(time_raw) <: Dates.AbstractDateTime
                t0 = time_raw[1]
                Float64[Dates.value(t - t0) / 1000.0 for t in time_raw]
            else
                Float64.(time_raw)
            end
            time_disp, time_label = _seconds_to_display(time_s)

            alt_nc  = permutedims(Array(ds["ALT"]))          # → (nt, nx)
            zbh_nc  = permutedims(Array(ds["zb_hard"]))      # → (nt, nx)
            zb_nc   = permutedims(Array(ds["zb"]))           # → (nt, nx)

            has_tsurf = haskey(ds, "T_surface")
            tsurf_nc = has_tsurf ? permutedims(Array(ds["T_surface"])) : nothing

            nt, nx = size(alt_nc)
            ttl = isempty(title) ? "Thermal / Permafrost Diagnostics" : title

            fig = CairoMakie.Figure(size=(1100, 900))

            # Panel 1: ALT pcolor
            ax1 = CairoMakie.Axis(fig[1,1]; xlabel="Cross-shore distance (m)",
                ylabel=time_label, title="Active Layer Thickness (m)")
            hm1 = CairoMakie.heatmap!(ax1, x, time_disp, permutedims(alt_nc);
                colormap=:YlOrRd)
            CairoMakie.Colorbar(fig[1,2], hm1; label="ALT (m)")

            # Panel 2: Surface temperature pcolor
            if has_tsurf
                ax2 = CairoMakie.Axis(fig[2,1]; xlabel="Cross-shore distance (m)",
                    ylabel=time_label, title="Surface Temperature (°C)")
                hm2 = CairoMakie.heatmap!(ax2, x, time_disp, permutedims(tsurf_nc);
                    colormap=:RdBu)
                CairoMakie.Colorbar(fig[2,2], hm2; label="T (°C)")
            end

            # Panel 3: Final profile + permafrost table
            ax3 = CairoMakie.Axis(fig[3,1]; xlabel="Cross-shore distance (m)",
                ylabel="Elevation (m)", title="Final Profile + Permafrost Table")
            CairoMakie.band!(ax3, x, fill(minimum(zbh_nc[end,:]) - 1, nx), zbh_nc[end, :],
                color=(:lightblue, 0.4), label="Frozen ground")
            CairoMakie.band!(ax3, x, zbh_nc[end, :], zb_nc[end, :],
                color=(:tan, 0.5), label="Active layer")
            CairoMakie.lines!(ax3, x, zb_nc[end, :], color=:black, linewidth=1.5, label="Bed surface")
            CairoMakie.lines!(ax3, x, zbh_nc[end, :], color=:steelblue, linewidth=1.2,
                linestyle=:dash, label="Permafrost table")
            CairoMakie.axislegend(ax3, position=:lt)

            # Panel 4: Max ALT time series
            ax4 = CairoMakie.Axis(fig[4,1]; xlabel=time_label,
                ylabel="Max ALT (m)", title="Maximum Active Layer Thickness")
            alt_max = [maximum(alt_nc[ti, :]) for ti in 1:nt]
            CairoMakie.lines!(ax4, time_disp, alt_max, color=:firebrick, linewidth=1.5)
            CairoMakie.band!(ax4, time_disp, fill(0.0, nt), alt_max,
                color=(:orange, 0.2))

            CairoMakie.Label(fig[0, :], ttl, fontsize=15, font=:bold)
            fig
        end
    end
end

function save_figure(fig::CairoMakie.Figure, path::AbstractString; kwargs...)
    CairoMakie.save(path, fig; kwargs...)
    @info "Figure saved to $path"
    path
end

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

"""Return an empty placeholder figure with a centered message."""
function _empty_figure(msg::AbstractString)
    @warn msg
    fig = CairoMakie.Figure(size = (400, 200))
    CairoMakie.Axis(fig[1,1]; title = msg)
    fig
end

"""Safe extraction of jmax for line `l`."""
function _safe_jmax(state::CshoreState, l::Int)
    l < 1 && return 0
    l > length(state.jmax) && return 0
    return state.jmax[l]
end

"""Pick `n` evenly-spaced indices from 1:total (always includes first and last)."""
function _snapshot_indices(total::Int, n::Int)
    n = clamp(n, 1, total)
    n == 1 && return [total]
    n >= total && return collect(1:total)
    return unique(round.(Int, range(1, total; length = n)))
end
