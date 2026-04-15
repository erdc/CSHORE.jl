### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# This Pluto notebook uses @bind for interactivity. When running this notebook outside of Pluto, the following 'mock version' of @bind gives bound variables a default value (instead of an error).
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

# ╔═╡ 00000001-0000-0000-0000-000000000001
begin
	import Pkg
	Pkg.activate(joinpath(@__DIR__, ".."))
	using CSHORE
	using CairoMakie
	import Pkg; Pkg.add("PlutoUI")
	using PlutoUI
end

# ╔═╡ 00000002-0000-0000-0000-000000000001
md"""
# CSHORE.jl Interactive Notebook

**Cross-Shore Morphodynamic Model** — Arctic permafrost bluffs, dunes, nature-based solutions

Use the controls below to configure and run a coastal simulation interactively.
"""

# ╔═╡ 00000003-0000-0000-0000-000000000001
md"## 1. Profile Setup"

# ╔═╡ 00000004-0000-0000-0000-000000000001
md"""
**Profile type:** $(@bind profile_type Select([
	"Arctic bluff" => :arctic_bluff,
	"Beach + dune" => :beach_dune,
	"Planar beach" => :planar_beach,
	"Rocky shore" => :rocky_shore,
]))

| Parameter | Value |
|:--|:--|
| Offshore depth (m) | $(@bind offshore_depth Slider(3.0:1.0:15.0, default=8.0, show_value=true)) |
| Beach slope | $(@bind beach_slope Slider(0.01:0.005:0.10, default=0.04, show_value=true)) |
| Beach width (m) | $(@bind beach_width Slider(10.0:5.0:80.0, default=25.0, show_value=true)) |
| Dune/bluff height (m) | $(@bind bluff_height Slider(1.0:0.5:10.0, default=4.0, show_value=true)) |
| Dune/bluff slope | $(@bind bluff_slope Slider(0.05:0.05:0.50, default=0.25, show_value=true)) |
"""

# ╔═╡ 00000005-0000-0000-0000-000000000001
begin
	x_profile, z_profile = if profile_type == :arctic_bluff
		arctic_bluff_profile(;
			offshore_depth=offshore_depth,
			beach_slope=beach_slope,
			beach_width=beach_width,
			bluff_height=bluff_height,
			bluff_slope=bluff_slope,
		)
	elseif profile_type == :beach_dune
		beach_dune_profile(;
			offshore_depth=offshore_depth,
			beach_slope=beach_slope,
			beach_width=beach_width,
			dune_height=bluff_height,
			dune_width=bluff_height / bluff_slope,
		)
	elseif profile_type == :planar_beach
		planar_beach(; offshore_depth=offshore_depth, slope=beach_slope)
	else
		rocky_shore_profile(; offshore_depth=offshore_depth, cliff_height=bluff_height)
	end

	# Preview plot
	fig_prof = plot_profile(x_profile, z_profile; title="Input Profile Preview")
	fig_prof
end

# ╔═╡ 00000006-0000-0000-0000-000000000001
md"## 2. Sediment & Grain Size"

# ╔═╡ 00000007-0000-0000-0000-000000000001
md"""
**Sediment type:** $(@bind sed_type Select([
	"Fine sand (0.2 mm)" => :fine_sand,
	"Medium sand (0.3 mm)" => :medium_sand,
	"Coarse gravel (5 mm)" => :coarse_gravel,
	"Arctic mix (3 classes)" => :arctic_mix,
]))
"""

# ╔═╡ 00000008-0000-0000-0000-000000000001
begin
	mf_config = if sed_type == :fine_sand; sediment_fine_sand()
	elseif sed_type == :medium_sand; sediment_medium_sand()
	elseif sed_type == :coarse_gravel; sediment_coarse_gravel()
	else sediment_arctic_mix()
	end

	md"""
	**Grain sizes:** $(join(["$(d*1e3) mm" for d in mf_config.grain_sizes], ", "))

	**Fractions:** $(join(["$(round(f*100))%" for f in mf_config.initial_fractions], ", "))

	**Layers:** $(mf_config.nlayers) × $(mf_config.layer_thickness) m
	"""
end

# ╔═╡ 00000009-0000-0000-0000-000000000001
md"## 3. Wave Forcing"

# ╔═╡ 00000010-0000-0000-0000-000000000001
md"""
**Wave type:** $(@bind wave_type Select([
	"Constant" => :constant,
	"Storm sequence" => :storm,
	"Seasonal" => :seasonal,
]))

| Parameter | Value |
|:--|:--|
| Hrms (m) | $(@bind hrms_val Slider(0.2:0.1:3.0, default=1.0, show_value=true)) |
| Peak period Tp (s) | $(@bind tp_val Slider(4.0:0.5:14.0, default=8.0, show_value=true)) |
| Storm surge / SWL (m) | $(@bind swl_val Slider(0.0:0.1:3.0, default=0.0, show_value=true)) |
| Wave angle (deg) | $(@bind angle_val Slider(0.0:5.0:45.0, default=0.0, show_value=true)) |
| Duration (days) | $(@bind duration_days Slider(1:1:7, default=3, show_value=true)) |
"""

# ╔═╡ 00000011-0000-0000-0000-000000000001
begin
	wf = if wave_type == :constant
		constant_waves(; hrms=hrms_val, tp=tp_val, swl=swl_val,
			angle=angle_val, duration_days=duration_days)
	elseif wave_type == :storm
		storm_sequence(; hrms_peak=hrms_val, tp_peak=tp_val,
			surge_peak=swl_val, angle=angle_val,
			duration_hours=duration_days * 24.0)
	else
		seasonal_waves(; hrms_summer=hrms_val*0.5, hrms_winter=hrms_val,
			tp=tp_val, duration_years=duration_days/365.25)
	end

	# Wave forcing preview
	fig_waves = CairoMakie.Figure(size=(700, 300))
	ax1 = CairoMakie.Axis(fig_waves[1,1], xlabel="Time (hours)", ylabel="Hrms (m)",
		title="Wave Forcing Preview")
	CairoMakie.lines!(ax1, wf.timebc ./ 3600, wf.hrmsbc, color=:steelblue)
	if maximum(wf.swlbc) > 0
		ax2 = CairoMakie.Axis(fig_waves[1,2], xlabel="Time (hours)", ylabel="SWL (m)",
			title="Storm Surge")
		CairoMakie.lines!(ax2, wf.timebc ./ 3600, wf.swlbc, color=:coral)
	end
	fig_waves
end

# ╔═╡ 00000012-0000-0000-0000-000000000001
md"## 4. Nature-Based Solutions"

# ╔═╡ 00000013-0000-0000-0000-000000000001
md"""
$(@bind use_eelgrass CheckBox()) **Eelgrass meadow** (subtidal, 0.2–2 m depth)

$(@bind use_kelp CheckBox()) **Kelp canopy** (subtidal, 2–6 m depth)

$(@bind use_grass CheckBox()) **Beach grass** (intertidal)

$(@bind use_breakwater CheckBox()) **Breakwater** (emergent structure)

$(@bind use_nourishment CheckBox()) **Beach nourishment** (sediment fill)
"""

# ╔═╡ 00000014-0000-0000-0000-000000000001
md"## 5. Overtopping & Oblique"

# ╔═╡ 00000015-0000-0000-0000-000000000001
md"""
$(@bind enable_overtopping CheckBox()) **Enable wave overtopping** (IOVER=1)

Crest elevation for overtopping (m): $(@bind rcrest_val Slider(1.0:0.5:8.0, default=3.0, show_value=true))
"""

# ╔═╡ 00000016-0000-0000-0000-000000000001
md"""
## 6. Run Simulation

Click the button below to execute the simulation with your settings.

$(@bind run_button Button("Run CSHORE Simulation"))
"""

# ╔═╡ 00000017-0000-0000-0000-000000000001
begin
	run_button  # reactive dependency on the button

	# Build NbS list
	x_run = copy(x_profile)
	z_run = copy(z_profile)
	veg_input = nothing
	hb_z = nothing
	iveg_val = 0
	idiss_val = 0

	if use_eelgrass
		veg_input = nbs_eelgrass(x_run, z_run)
		iveg_val = 3; idiss_val = 1
	elseif use_kelp
		veg_input = nbs_kelp(x_run, z_run)
		iveg_val = 3; idiss_val = 1
	elseif use_grass
		shore_idx = findfirst(zi -> zi >= 0.0, z_run)
		bluff_idx = findfirst(zi -> zi >= 2.0, z_run)
		if shore_idx !== nothing && bluff_idx !== nothing
			veg_input = nbs_beach_grass(x_run, z_run;
				x_start=x_run[shore_idx], x_end=x_run[bluff_idx])
			iveg_val = 1
		end
	end

	if use_breakwater
		x_run, z_run, hb_z = nbs_breakwater(x_run, z_run)
	end
	if use_nourishment
		x_run, z_run = nbs_nourishment(x_run, z_run)
	end

	iover_val = enable_overtopping ? 1 : 0
	iangle_val = angle_val > 0 ? 1 : 0

	opts = OptionFlags(iprofl=1, iveg=iveg_val, idiss=idiss_val,
		iover=iover_val, iangle=iangle_val,
		isedav=(hb_z !== nothing ? 1 : 0))

	cfg = build_config(
		dx=1.0, bathymetry_x=x_run, bathymetry_z=z_run, friction=0.002,
		timebc=wf.timebc, tpbc=wf.tpbc, hrmsbc=wf.hrmsbc,
		swlbc=wf.swlbc, wangbc=wf.wangbc,
		options=opts, sediment=make_sediment(),
		multifraction=mf_config,
		vegetation=veg_input,
		hardbottom_z=hb_z,
		rcrest=(enable_overtopping ? rcrest_val : NaN),
	)

	sim_state = run_simulation!(cfg)

	md"""
	**Simulation complete!**
	- Nodes: $(sim_state.jmax[1])
	- Runup node: $(sim_state.jr) (x = $(round(sim_state.xr, digits=1)) m, z = $(round(sim_state.zr, digits=2)) m)
	- Overtopping rate QO: $(round(sim_state.qo[1], digits=4)) m²/s
	"""
end

# ╔═╡ 00000018-0000-0000-0000-000000000001
md"## 7. Results"

# ╔═╡ 00000019-0000-0000-0000-000000000001
plot_wave_field(sim_state)

# ╔═╡ 00000020-0000-0000-0000-000000000001
begin
	# Profile comparison: initial vs final
	jmax = sim_state.jmax[1]
	fig_compare = CairoMakie.Figure(size=(800, 400))
	ax = CairoMakie.Axis(fig_compare[1,1],
		xlabel="Cross-shore distance (m)", ylabel="Elevation (m)",
		title="Profile Evolution: Initial vs Final")
	CairoMakie.lines!(ax, x_run[1:jmax], z_run[1:jmax],
		color=:black, linestyle=:dash, linewidth=1.5, label="Initial")
	CairoMakie.lines!(ax, sim_state.xb[1:jmax], sim_state.zb[1:jmax, 1],
		color=:steelblue, linewidth=2.0, label="Final")
	CairoMakie.hlines!(ax, [swl_val], color=(:dodgerblue, 0.3), linestyle=:dot, label="SWL")
	CairoMakie.axislegend(ax, position=:lt)
	fig_compare
end

# ╔═╡ 00000021-0000-0000-0000-000000000001
plot_transport(sim_state)

# ╔═╡ 00000022-0000-0000-0000-000000000001
begin
	if enable_overtopping
		plot_swash(sim_state)
	else
		md"_Enable overtopping above to see swash zone diagnostics._"
	end
end

# ╔═╡ 00000023-0000-0000-0000-000000000001
md"""
## 8. Export

Save results to NetCDF for further analysis:
"""

# ╔═╡ 00000024-0000-0000-0000-000000000001
md"""
Output file path: $(@bind outpath TextField(default="/tmp/cshore_interactive.nc"))

$(@bind save_button Button("Save to NetCDF"))
"""

# ╔═╡ 00000025-0000-0000-0000-000000000001
begin
	save_button
	# Re-run with output if path is set
	if !isempty(outpath)
		run_simulation!(cfg; outfile=outpath)
		md"**Saved to:** `$(outpath)`"
	end
end

# ╔═╡ Cell order:
# ╟─00000001-0000-0000-0000-000000000001
# ╟─00000002-0000-0000-0000-000000000001
# ╟─00000003-0000-0000-0000-000000000001
# ╟─00000004-0000-0000-0000-000000000001
# ╠═00000005-0000-0000-0000-000000000001
# ╟─00000006-0000-0000-0000-000000000001
# ╟─00000007-0000-0000-0000-000000000001
# ╟─00000008-0000-0000-0000-000000000001
# ╟─00000009-0000-0000-0000-000000000001
# ╟─00000010-0000-0000-0000-000000000001
# ╠═00000011-0000-0000-0000-000000000001
# ╟─00000012-0000-0000-0000-000000000001
# ╟─00000013-0000-0000-0000-000000000001
# ╟─00000014-0000-0000-0000-000000000001
# ╟─00000015-0000-0000-0000-000000000001
# ╟─00000016-0000-0000-0000-000000000001
# ╠═00000017-0000-0000-0000-000000000001
# ╟─00000018-0000-0000-0000-000000000001
# ╠═00000019-0000-0000-0000-000000000001
# ╠═00000020-0000-0000-0000-000000000001
# ╠═00000021-0000-0000-0000-000000000001
# ╠═00000022-0000-0000-0000-000000000001
# ╟─00000023-0000-0000-0000-000000000001
# ╟─00000024-0000-0000-0000-000000000001
# ╠═00000025-0000-0000-0000-000000000001
