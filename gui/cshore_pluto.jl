### A Pluto.jl notebook ###
# v0.20.4

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running outside of
# Pluto, the following 'mock version' of @bind gives bound variables a default
# value (instead of an error).
macro bind(def, element)
    #! format: off
    return quote
        local iv = try Base.loaded_modules[Base.PkgId(Base.UUID("6e696c72-6542-2067-7265-42206c756150"), "AbstractPlutoDingetjes")].Bonds.initial_value catch; b -> missing; end
        local el = $(esc(element))
        global $(esc(def)) = Core.applicable(Base.get, el) ? Base.get(el) : iv(el)
        el
    end
    #! format: on
end

# ╔═╡ 0a000000-0000-0000-0000-000000000001
md"""
# CSHORE.jl — Quick Run

Reactive parameter-tuning notebook for the in-Julia path of CSHORE.jl. Move
the sliders below; the simulation re-runs and the plot updates every time
a value changes. Calls `run_simulation!` directly — no executable, no
intermediate CSVs.

> Open this file with `julia --project=.. -e 'using Pluto; Pluto.run()'`
> and load `gui/cshore_pluto.jl`.
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000002
begin
    using Pkg
    # Activate the main CSHORE.jl project so we get the same deps the binary uses.
    Pkg.activate(joinpath(@__DIR__, ".."))

    using CSHORE
    using PlutoUI
    using CairoMakie     # triggers the CSHOREMakieExt extension
    TableOfContents()
end

# ╔═╡ 0a000000-0000-0000-0000-000000000010
md"""
## Wave forcing
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000011
md"""
| Parameter | Slider |
|-----------|--------|
| Hrms (m)              | $(@bind hrms_m Slider(0.25:0.05:3.0; default=1.0, show_value=true)) |
| Period Tp (s)         | $(@bind tp_s Slider(4.0:0.25:14.0; default=8.0, show_value=true)) |
| Still water level (m) | $(@bind swl_m Slider(-1.0:0.05:1.5; default=0.5, show_value=true)) |
| Duration (hours)      | $(@bind duration_h Slider(1:1:48; default=12, show_value=true)) |
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000020
md"""
## Bathymetry
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000021
md"""
| Parameter | Slider |
|-----------|--------|
| Profile         | $(@bind profile_choice Select([:planar_beach => "Planar beach", :beach_dune => "Beach + dune"]; default=:beach_dune)) |
| Profile length (m)  | $(@bind length_m Slider(50:10:1000; default=300, show_value=true)) |
| Beach slope (rise/run) | $(@bind slope_rr Slider(0.005:0.005:0.20; default=0.05, show_value=true)) |
| Offshore depth (m)     | $(@bind depth_m Slider(2.0:0.5:20.0; default=8.0, show_value=true)) |
| Dune height (m)        | $(@bind dune_m Slider(0.0:0.25:8.0; default=4.0, show_value=true)) |
| Grid spacing dx (m)    | $(@bind dx_m Slider(0.25:0.25:5.0; default=1.0, show_value=true)) |
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000030
md"""
## Sediment
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000031
md"""
| Parameter | Slider |
|-----------|--------|
| Median grain size d50 (mm)  | $(@bind d50_mm Slider(0.05:0.01:5.0; default=0.30, show_value=true)) |
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000040
md"""
## Run

The cell below builds a `CshoreConfig` from the slider values and calls
`run_simulation!`. It re-executes whenever any slider changes — for the
default 12 h × dx=1 m × planar beach this is sub-second; for longer
durations or finer grids it can take 5–30 s.
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000041
config = let
    # Bathymetry from preset
    x, z = if profile_choice == :planar_beach
        # Custom planar beach (matches the Python GUI's writer)
        n = floor(Int, length_m / dx_m) + 1
        xs = collect(0.0:dx_m:(n - 1) * dx_m)
        zs = -depth_m .+ slope_rr .* xs
        xs, zs
    else
        # Beach + Gaussian dune
        n = floor(Int, length_m / dx_m) + 1
        xs = collect(0.0:dx_m:(n - 1) * dx_m)
        beach_end = depth_m / slope_rr
        center = beach_end + 30.0
        sigma = 15.0
        zs = [-depth_m + slope_rr * xi +
               dune_m * exp(-((xi - center)^2) / (2 * sigma^2)) for xi in xs]
        xs, zs
    end

    mf = sediment_custom(grain_sizes=[d50_mm * 1e-3], fractions=[1.0])
    wf = constant_waves(; duration_days=duration_h / 24,
                          hrms=hrms_m, tp=tp_s, swl=swl_m)
    build_config(; bathymetry_x=x, bathymetry_z=z,
                   multifraction=mf, dx=dx_m, wf...)
end

# ╔═╡ 0a000000-0000-0000-0000-000000000042
result = let
    outdir = mktempdir()
    run_simulation!(config; outdir=outdir, outfile="pluto_run.nc",
                    output_interval_s=max(60.0, duration_h * 3600 / 24))
    joinpath(outdir, "pluto_run.nc")
end

# ╔═╡ 0a000000-0000-0000-0000-000000000050
md"""
## Result — profile evolution
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000051
plot_profile_evolution(result; snapshots=6,
                       title="$(profile_choice) — Hrms=$(hrms_m) m, Tp=$(tp_s) s")

# ╔═╡ 0a000000-0000-0000-0000-000000000060
md"""
## Result — wave field at end of run
"""

# ╔═╡ 0a000000-0000-0000-0000-000000000061
plot_hovmoller(result; var=:hrms, title="Hrms (m) — Hovmöller")

# ╔═╡ 0a000000-0000-0000-0000-000000000070
md"""
---

### How this differs from the Python / PowerShell GUIs

The Python and PowerShell GUIs in this folder talk to the standalone
`cshore-julia` binary via CSV / TOML files on disk. They're for users
who don't have Julia installed.

This Pluto notebook is the dev path: it `using`s the `CSHORE` package and
calls `build_config` + `run_simulation!` directly, which means

* **No I/O round-trip.** The `CshoreConfig` lives in memory; you can
  inspect every field with `@show config.options.iover`, etc.
* **Same code path as the test suite.** No extra translation between the
  GUI's values and the simulator.
* **Live plotting.** `plot_profile_evolution` and `plot_hovmoller` come
  from the `CSHOREMakieExt` extension that loads automatically when
  CairoMakie is imported above.
* **Reactive.** Every slider change re-runs `run_simulation!` and
  re-plots. Comment-out cells you don't want to recompute on every nudge.

If you want to extend it, the natural next steps are:

1. Add an `@bind` for transport formula
   (`:original | :size_adaptive | :soulsby_vanrijn`) and watch how the
   final profile changes.
2. Multi-fraction: replace `sediment_custom([d50_mm * 1e-3], [1.0])` with
   a vector of grain sizes and fractions; the same plotting routines
   work unchanged.
3. Save the run to disk: change `mktempdir()` to a fixed path and name
   the output by parameters, so you can binary-diff between runs.
"""

# ╔═╡ Cell order:
# ╟─0a000000-0000-0000-0000-000000000001
# ╠═0a000000-0000-0000-0000-000000000002
# ╟─0a000000-0000-0000-0000-000000000010
# ╟─0a000000-0000-0000-0000-000000000011
# ╟─0a000000-0000-0000-0000-000000000020
# ╟─0a000000-0000-0000-0000-000000000021
# ╟─0a000000-0000-0000-0000-000000000030
# ╟─0a000000-0000-0000-0000-000000000031
# ╟─0a000000-0000-0000-0000-000000000040
# ╠═0a000000-0000-0000-0000-000000000041
# ╠═0a000000-0000-0000-0000-000000000042
# ╟─0a000000-0000-0000-0000-000000000050
# ╠═0a000000-0000-0000-0000-000000000051
# ╟─0a000000-0000-0000-0000-000000000060
# ╠═0a000000-0000-0000-0000-000000000061
# ╟─0a000000-0000-0000-0000-000000000070
