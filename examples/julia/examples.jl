# %% 00 Setup
using CSHORE, CairoMakie, Printf
include(joinpath(@__DIR__, "cshore_examples.jl"))

HERE = @__DIR__
CASES = mkpath(joinpath(HERE, "cases"))
FIGS = mkpath(joinpath(HERE, "figures"))
INPUTS = joinpath(HERE, "..", "inputs")
REPO = pkgdir(CSHORE)
RESULTS = Dict{String,Any}()

"Print the key numbers of one example and keep them for the summary table."
function record(number, title, run, figure; extra = (;))
    s = summarize(run.res)
    RESULTS[number] = (; title, mode = run.mode, run, summary = s, figure, extra)
    @printf("  [%s] %s: mode %s, %d nodes, %.1f s, max erosion %.2f m at x = %.0f m, max deposition %.2f m at x = %.0f m\n",
            number, title, run.mode, s.nodes, run.wall_s, s.max_erosion, s.x_max_erosion, s.max_accretion, s.x_max_accretion)
    return s
end


# %% 01 Sand beach and dune in a storm
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours = 18.0)

cfg01 = configure(
    initial = InitialConditions(x = x, z = z,
                                dx = 1.0,
                                hardbottom_z = -15.0),
    forcing = Forcing(time = t, hrms = hrms, tp = tp, swl = swl),
    bed     = Bed(friction = 0.015,
                  sediment = SedimentConfig(d50 = 0.3e-3)))

folder = mkpath(joinpath(CASES, "01_default_storm"))
output = Output(outdir = folder, outfile = "output.nc", interval_s = HOUR,
                composition = false, T_profile = false, transport = false)
wall = @elapsed state01 = run_simulation!(cfg01, output)
final_bed = state01.zb[1:state01.jmax[1], 1]
budget = mass_budget_terms(state01, cfg01, 1)
res01 = read_results(joinpath(folder, "output.nc"))
export_csv(res01, folder)
run01 = (; cfg = cfg01, state = state01, res = res01, mode = cfg01.user.mode, wall_s = wall,
           residual = budget.residual, file = res01.file)

fig = plot_overview(res01; title = "01 Default mode (cshore.f): sand beach and dune, 18 h storm")
record("01", "sand beach + dune, storm", run01, save_fig(fig, joinpath(FIGS, "01_default_storm.png")))
fig


# %% 02 Roller, oblique waves, tide, vegetation
x, z = sandy_profile()
t = collect(0.0:24.0) .* HOUR
tide = @. 0.2 + 0.8 * sin(2pi * t / (12.42HOUR))
n = length(t)
inside = @. 170.0 <= x <= 300.0
column(v) = reshape(v .* inside, :, 1)
meadow = VegetationInput(vegcd = 1.0,
                         vegn = column(interp1([170.0, 200.0, 270.0, 300.0], [0.0, 150.0, 150.0, 0.0], x)),
                         vegb = column(fill(0.008, length(x))),
                         vegd = column(fill(0.4, length(x))),
                         vegh = column(fill(0.4, length(x))),
                         uproot = false)
common02 = (initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = -15.0),
            forcing = Forcing(time = t, hrms = fill(1.3, n), tp = fill(8.0, n), swl = tide,
                              wang = fill(20.0, n)),
            bed     = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3)),
            hydro   = Hydrodynamics(roller = true, angle = true))
bare = run_case(configure(; common02...), joinpath(CASES, "02_options_bare"))
veg  = run_case(configure(; common02..., vegetation = Vegetation(drag = meadow)), joinpath(CASES, "02_options_vegetation"))

it = argmax(replace(bare.res.swl, NaN => -Inf))
fig = Figure(size = (900, 1000))
axes02 = [panel(fig[i, 1]; ylabel) for (i, ylabel) in enumerate(("Hrms (m)", "wave setup (m)",
                                                                 "alongshore current (m/s)", "bed change after 24 h (m)"))]
vspan!(axes02[1], 170, 300; color = (COLORS[3], 0.12), label = "vegetation stand")
for (r, lab, c) in ((bare.res, "bare bed", COLORS[1]), (veg.res, "with vegetation", COLORS[3]))
    lines!(axes02[1], r.x, r.hrms[:, it]; color = c, label = lab)
    lines!(axes02[2], r.x, r.setup[:, it]; color = c, label = lab)
    lines!(axes02[3], r.x, r.vmean[:, it]; color = c, label = lab)
    lines!(axes02[4], r.x, r.dz[:, end]; color = c, label = lab)
end
axes02[1].title = @sprintf("02 Default mode with cshore.f options: roller, 20 deg waves, tide; transects at t = %.0f h (high tide)",
                           bare.res.time[it] / HOUR)
axes02[4].xlabel = "cross-shore distance x (m)"
linkxaxes!(axes02...)
legend!(axes02[1]; position = :lb)
record("02", "roller, oblique, tide, vegetation", veg, save_fig(fig, joinpath(FIGS, "02_default_options.png"));
       extra = (hrms_reduction_at_shoreface = finite_max(bare.res.hrms[:, it] .- veg.res.hrms[:, it]),
                max_alongshore_current = finite_max(abs.(bare.res.vmean[:, it]))))
fig


# %% 03 Original cshore.f infile
folder = mkpath(joinpath(CASES, "03_original_infile"))
cp(joinpath(INPUTS, "original_lstf.infile"), joinpath(folder, "infile"); force = true)
source = joinpath(REPO, "examples", "benchmarks", "erdc_usace")
cp(joinpath(source, "cases", "lstf_ref_OBPROF.txt"), joinpath(folder, "fortran_final_profile.txt"); force = true)

run03 = run_case(read_config(joinpath(folder, "infile")), folder)

Converter = Module(:Converter)
Base.include(Converter, joinpath(source, "infile_to_cshore.jl"))
converted = Converter.infile_to_cshore("lstf"; dir = folder)
println("  the equivalent .cshore file: ", converted)
run03c = run_case(read_config(converted), folder; outfile = "converted_output.nc")

r, rc = run03.res, run03c.res
difference = maximum(abs, interp1(rc.x, rc.zb[:, end], r.x) .- r.zb[:, end])
fortran = [parse.(Float64, split(line)) for line in readlines(joinpath(folder, "fortran_final_profile.txt"))[2:end]]
xf, zf = first.(fortran), getindex.(fortran, 2)
vs_fortran = maximum(abs, interp1(r.x, r.zb[:, end], xf) .- zf)
@printf("  largest difference of the final bed, infile vs converted .cshore: %.2e m\n", difference)
@printf("  largest difference of the final bed, this run vs the FORTRAN program: %.2e m (the bed moved by up to %.3f m)\n",
        vs_fortran, maximum(abs, r.dz[:, end]))

fig = Figure(size = (900, 850))
a1 = panel(fig[1, 1]; ylabel = "Hrms (m)", title = "03 An original cshore.f infile (LSTF laboratory case), run unchanged")
lines!(a1, r.x, r.hrms[:, end]; color = COLORS[1])
a2 = panel(fig[2, 1]; ylabel = "alongshore current (m/s)")
lines!(a2, r.x, r.vmean[:, end]; color = COLORS[2])
a3 = panel(fig[3, 1]; ylabel = "elevation (m)", xlabel = "cross-shore distance x (m)")
lines!(a3, r.x, r.eta[:, end]; color = COLORS[1], linewidth = 1, label = "mean water level")
lines!(a3, r.x, r.zb[:, 1]; color = BED0, label = "initial bed")
lines!(a3, r.x, r.zb[:, end]; color = COLORS[6], label = "final bed (infile)")
lines!(a3, rc.x, rc.zb[:, end]; color = :black, linestyle = :dot, label = "final bed (converted .cshore)")
scatter!(a3, xf, zf; color = :transparent, strokecolor = COLORS[3], strokewidth = 1, markersize = 7, label = "final bed (FORTRAN cshore.f)")
linkxaxes!(a1, a2, a3)
legend!(a3)
record("03", "original cshore.f infile (LSTF)", run03, save_fig(fig, joinpath(FIGS, "03_original_infile.png"));
       extra = (infile_vs_converted_max_dz = difference, vs_fortran_max_dz = vs_fortran))
fig


# %% 04 Extended mode beside the default
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours = 18.0)
case04 = (initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = -15.0),
          forcing = Forcing(time = t, hrms = hrms, tp = tp, swl = swl),
          bed     = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3)))
run04f = run_case(configure(; case04...), joinpath(CASES, "04_compare_default"))
run04e = run_case(configure(; case04..., mode = :extended), joinpath(CASES, "04_compare_extended"))
@printf("  default : %d nodes, sediment budget residual %.1e m3/m\n", length(run04f.res.x), run04f.residual)
@printf("  extended: %d nodes, sediment budget residual %.1e m3/m\n", length(run04e.res.x), run04e.residual)

fig = plot_compare([run04f.res, run04e.res], ["default mode (cshore.f), 1 m grid", "extended mode (0.1 m face band, slope failure)"];
                   title = "04 The same storm in the two modes")
record("04", "same beach, extended defaults", run04e, save_fig(fig, joinpath(FIGS, "04_default_vs_extended.png"));
       extra = (default_nodes = length(run04f.res.x), default_residual = run04f.residual))
fig


# %% 05 Several grain sizes
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours = 18.0)
cfg05 = configure(
    initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = -15.0,
                                dx_fine = 0.0,
                                composition = BedComposition(
                                    grain_sizes = [0.15e-3, 0.30e-3, 0.60e-3],
                                    fractions = [0.3, 0.4, 0.3],
                                    nlayers = 3, layer_thickness = 0.10)),
    forcing = Forcing(time = t, hrms = hrms, tp = tp, swl = swl),
    bed     = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3),
                  transport = TransportOptions(formula = :size_adaptive)),
    numerics = Numerics(n_face_flux_smooth = 3),
    mode = :extended)
run05 = run_case(cfg05, joinpath(CASES, "05_multigrain"); composition = true)
fig = plot_composition(run05.res; title = "05 Extended: three sand sizes -- the surface sorts during the storm")
figure05 = save_fig(fig, joinpath(FIGS, "05_multigrain.png"))
save_fig(plot_bed_change(run05.res; title = "05 bed change in space and time (several grain sizes)"),
         joinpath(FIGS, "05_multigrain_bed_change.png"))
active = abs.(run05.res.dz[:, end]) .> 0.05
record("05", "three sand sizes (sorting)", run05, figure05;
       extra = (d50_surface_min_mm = minimum(run05.res.d50_surface[active, end]) * 1e3,
                d50_surface_max_mm = maximum(run05.res.d50_surface[active, end]) * 1e3))
fig


# %% 06 Permafrost bluff
x, z = profile_from_points([0, 120, 240, 292, 304, 309, 360], [-8.0, -4.0, -1.0, 0.6, 1.0, 5.0, 5.3]; spacing = 2.0)
days = collect(0.0:0.25:40.0)
t = days .* DAY
pulse(day0, len) = @. ifelse(day0 < days < day0 + len, sin(pi * (days - day0) / len)^2, 0.0)
storms = pulse(16.0, 2.5) .+ pulse(31.0, 3.0)
T_air = @. 2.0 + 9.0 * sin(pi * days / 40.0) + 2.5 * sin(2pi * days)
T_water = @. 1.0 + 5.0 * sin(pi * days / 40.0)

cfg06 = configure(
    initial = InitialConditions(x = x, z = z, dx = 1.0,
                                T_init = -6.0, T_lower = -6.0),
    forcing = Forcing(time = t, hrms = 0.25 .+ 1.05 .* storms, tp = 5.0 .+ 3.0 .* storms,
                      swl = 0.1 .+ 1.1 .* storms,
                      thermal = ThermalForcing(time = t, T_air = T_air, T_water = T_water)),
    bed     = Bed(friction = 0.03, sediment = SedimentConfig(d50 = 0.2e-3),
                  slopes = SlopeRelaxationConfig(tanphi_dry = 1.2)),
    thermal = Thermal(moisture = 0.40,
                      k_frozen = 2.0, k_thawed = 1.2),
    numerics = Numerics(thermal_nz = 30, thermal_dz = 0.1),
    mode = :extended)
run06 = run_case(cfg06, joinpath(CASES, "06_permafrost_bluff"); interval_s = 0.5DAY)
fig = plot_thaw(run06.res; at_x = [330.0, 300.0], xlim = (200, 360), ylim = (-3, 6),
                title = "06 Extended: permafrost bluff -- thaw depth through a 40-day open-water season (storms on days 16-18 and 31-34)")
save_fig(fig, joinpath(FIGS, "06_permafrost_thaw.png"))
fig = plot_profile(run06.res; xlim = (270, 330), ylim = (-1.0, 6.0),
                   title = "06 Permafrost bluff after two storms: erosion is limited to the thawed layer")
j = argmin(abs.(run06.res.x .- 330.0))
record("06", "permafrost bluff, thermal model", run06, save_fig(fig, joinpath(FIGS, "06_permafrost_bluff.png"));
       extra = (thaw_depth_tundra_start = run06.res.thaw_depth[j, 1], thaw_depth_tundra_max = maximum(run06.res.thaw_depth[j, :])))
fig


# %% 07 Gravel beach
x, z = profile_from_points([0, 150, 190, 222, 230, 260], [-10.0, -3.0, 0.0, 4.0, 4.5, 4.6])
t, hrms, tp, swl = storm(hours = 24.0, hrms_calm = 0.6, hrms_peak = 1.6, tp_calm = 7.0, tp_peak = 9.0,
                         swl_calm = 0.2, surge_peak = 0.9)
gravel = (
    initial = InitialConditions(x = x, z = z, dx = 1.0, dx_fine = 0.0, hardbottom_z = -12.0,
                                composition = BedComposition(grain_sizes = [0.006, 0.02], fractions = [0.6, 0.4])),
    forcing = Forcing(time = t, hrms = hrms, tp = tp, swl = swl),
    bed     = Bed(friction = 0.10, sediment = SedimentConfig(d50 = 0.012, blp = 1e-3, effb = 0.003, efff = 0.006),
                  transport = TransportOptions(formula = :size_adaptive),
                  slopes = SlopeRelaxationConfig(tanphi_dry = 0.7)),
    numerics = Numerics(n_face_flux_smooth = 3),
    mode = :extended)
skewed = Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = true, skewness = 1.0, asymmetry = 0.0))
run07a = run_case(configure(; gravel...), joinpath(CASES, "07_gravel_no_skewness"); composition = true)
run07b = run_case(configure(; gravel..., hydro = skewed), joinpath(CASES, "07_gravel_skewness"); composition = true)
fig = plot_compare([run07a.res, run07b.res], ["no wave skewness", "wave skewness = 1.0"]; xlim = (140, 240), ylim = (-4, 5),
                   title = "07 Extended: gravel beach (6 and 20 mm) in a 24 h storm: gravel moves onshore into a berm")
figure07 = save_fig(fig, joinpath(FIGS, "07_gravel_beach.png"))
save_fig(plot_composition(run07b.res; title = "07 gravel beach: surface composition with skewness"),
         joinpath(FIGS, "07_gravel_composition.png"))
record("07", "gravel beach, skewness", run07b, figure07;
       extra = (berm_no_skewness = summarize(run07a.res).max_accretion, berm_skewness = summarize(run07b.res).max_accretion))
fig


# %% 08 Fine grid band and dry-slope failure
x, z = profile_from_points([0, 200, 240, 258, 259.5, 300], [-7.0, -1.5, 0.8, 1.6, 5.5, 5.8])
t, hrms, tp, swl = storm(hours = 12.0, hrms_calm = 0.6, hrms_peak = 1.3, swl_calm = 0.3, surge_peak = 0.9)
scarp(tanphi_dry) = configure(
    initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = -12.0,
                                dx_fine = 0.1, refine = :elevation, refine_z0 = 0.0, refine_z1 = 5.0,
                                refine_margin_landward = 12.0, transition_length = 5.0),
    forcing = Forcing(time = t, hrms = hrms, tp = tp, swl = swl),
    bed     = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3),
                  slopes = SlopeRelaxationConfig(tanphi_dry = tanphi_dry)),
    mode = :extended)
run08a = run_case(scarp(0.6), joinpath(CASES, "08_scarp_tanphi_dry_0.6"))
run08b = run_case(scarp(2.0), joinpath(CASES, "08_scarp_tanphi_dry_2.0"))
spacing = diff(run08a.res.x)
@printf("  grid: %d nodes, spacing %.2f m offshore to %.2f m on the face\n", length(run08a.res.x), maximum(spacing), minimum(spacing))

fig = plot_compare([run08a.res, run08b.res], ["tanphi_dry = 0.6 (loose dry sand)", "tanphi_dry = 2.0 (a face that stands)"];
                   xlim = (235, 285), ylim = (0, 6.5),
                   title = "08 Extended: a scarped dune on a 0.1 m face band; the dry failure angle sets how the scarp retreats")
retreat(r) = contour_x(r.x, r.zb[:, end], 4.5) - contour_x(r.x, r.zb[:, 1], 4.5)
record("08", "fine band + dry slope failure", run08a, save_fig(fig, joinpath(FIGS, "08_scarp_fine_band.png"));
       extra = (min_spacing = minimum(spacing), max_spacing = maximum(spacing),
                crest_retreat_06 = retreat(run08a.res), crest_retreat_20 = retreat(run08b.res)))
fig


# %% 09 What a refusal looks like
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours = 6.0)
forcing09 = Forcing(time = t, hrms = hrms, tp = tp, swl = swl)
message(f) = try f(); "(no error)" catch err; sprint(showerror, err) end

println("(a) configure in the default mode, asked for dry slope failure and two grain sizes:")
refusal_a = message() do
    configure(initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = -15.0,
                                          composition = BedComposition(grain_sizes = [0.2e-3, 0.5e-3], fractions = [0.5, 0.5])),
              forcing = forcing09,
              bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3),
                        slopes = SlopeRelaxationConfig(tanphi_dry = 0.8)))
end
println("    ", refusal_a)

println("(b) read_config on an extended input file whose `mode` line was deleted:")
folder = mkpath(joinpath(CASES, "09_refusal"))
text = read(joinpath(INPUTS, "extended_multigrain.cshore"), String)
write(joinpath(folder, "case.cshore"), replace(text, "mode = \"extended\"" => "# mode = \"extended\"   <- commented out for this example"))
refusal_b = message(() -> read_config(joinpath(folder, "case.cshore")))
println("    ", refusal_b)

println("(c) a misspelt setting is an error too (Julia's own: the struct has no such keyword):")
refusal_c = message(() -> SedimentConfig(d50 = 0.3e-3, efb = 0.01))
println("    ", first(split(refusal_c, "\n")), "  ...  ", last(split(strip(refusal_c), "\n"; keepempty = false)[1:end-1]))

println("(d) and a movable bed without an erosion bound:")
refusal_d = message() do
    configure(initial = InitialConditions(x = x, z = z, dx = 1.0), forcing = forcing09,
              bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3)))
end
println("    ", refusal_d)

wrap(s; width = 140) = join([join(join.(Iterators.partition(line, width)), "\n") for line in split(replace(s, HERE => "."), "\n")], "\n")
fig = Figure(size = (900, 420))
ax = panel(fig[1, 1]; title = "09 What a refusal looks like (the script goes on)", limits = (0, 1, 0, 1))
hidedecorations!(ax); hidespines!(ax)
text!(ax, 0, 1; align = (:left, :top), font = "DejaVu Sans Mono", fontsize = 9,
      text = wrap("(a) configure, default mode:\n" * refusal_a * "\n\n(b) read_config, a file without the mode key:\n" * refusal_b *
                  "\n\n(d) no erosion bound:\n" * refusal_d))
RESULTS["09"] = (title = "refusal of an extended-only setting", mode = :cshore_f,
                 refusals = [refusal_a, refusal_b, refusal_c, refusal_d],
                 figure = save_fig(fig, joinpath(FIGS, "09_refusal.png")))
fig


# %% 10 Parameter sweep
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours = 18.0)
effb_values = [0.002, 0.005, 0.010]
runs10 = map(effb_values) do effb
    cfg = configure(initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = -15.0),
                    forcing = Forcing(time = t, hrms = hrms, tp = tp, swl = swl),
                    bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3, effb = effb)))
    run = run_case(cfg, joinpath(CASES, "10_sweep_effb", "effb_$effb"))
    s = summarize(run.res)
    @printf("  effb = %-6g max erosion %.2f m, eroded volume %.1f m3/m, %.1f s\n", effb, s.max_erosion, s.eroded_volume, run.wall_s)
    run
end
fig = plot_compare([r.res for r in runs10], ["effb = $v" for v in effb_values];
                   title = "10 Parameter sweep: breaking efficiency effb (default mode)")
record("10", "sweep of effb, 3 runs", runs10[end], save_fig(fig, joinpath(FIGS, "10_sweep_effb.png"));
       extra = (eroded_volume = [summarize(r.res).eroded_volume for r in runs10],))
fig


# %% 11 Wind-blown sand
x, z = sandy_profile(dune_crest = 5.0, berm = 1.8, berm_width = 40.0, length = 420.0)
t = collect(0.0:48.0) .* HOUR
n = length(t)
w10 = @. 9.0 + 9.0 * sin(pi * t / t[end])^2
calm(wind) = (initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = -15.0),
              forcing = Forcing(time = t, hrms = fill(0.25, n), tp = fill(5.0, n), swl = 0.5 .* sin.(2pi .* t ./ (12.42HOUR)), wind = wind),
              bed     = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.25e-3)),
              mode    = :extended)
wind = WindForcing(time = t, w10 = w10, wangle = zeros(n),
                   windcd = zeros(n))
run11a = run_case(configure(; calm(nothing)...), joinpath(CASES, "11_no_wind"))
run11b = run_case(configure(; calm(wind)...,
                            vegetation = Vegetation(cover = ContourVegetation(z_contour = 2.2)),
                            aeolian = Aeolian(kernel = AeolianConfig(dune_decay_length = 6.0,
                                                                     deposition_shape = :exponential))),
                  joinpath(CASES, "11_aeolian"))
fig = plot_compare([run11a.res, run11b.res], ["waves and tide only", "with 48 h of onshore wind, 9-18 m/s"]; xlim = (300, 420), ylim = (-1.5, 6),
                   title = "11 Extended: wind-blown sand leaves the beach and settles at the vegetation line (z = 2.2 m)")
dune_gain(r) = sum((r.dz[:, end] .* cell_width(r.x))[r.x .> 392.0])
record("11", "aeolian transport", run11b, save_fig(fig, joinpath(FIGS, "11_aeolian.png"));
       extra = (dune_gain_wind = dune_gain(run11b.res), dune_gain_no_wind = dune_gain(run11a.res)))
@printf("  sand gained by the dune: %.2f m3/m with wind, %.2f m3/m without\n", dune_gain(run11b.res), dune_gain(run11a.res))
fig


# %% 12 Hard bottom and porous layer
x, z = sandy_profile()
t, hrms, tp, swl = storm(hours = 18.0)
inside = @. 384.0 <= x <= 410.0
revetment = ifelse.(inside, z .- 0.2, -15.0)
sand(hardbottom) = configure(initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = hardbottom),
                             forcing = Forcing(time = t, hrms = hrms, tp = tp, swl = swl),
                             bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3, effb = 0.01)))
run12a = run_case(sand(-15.0), joinpath(CASES, "12_no_revetment"))
run12b = run_case(sand(revetment), joinpath(CASES, "12_revetment"))
t2, hrms2, tp2, swl2 = storm(hours = 18.0, hrms_peak = 1.5, surge_peak = 1.0)
z_bottom = ifelse.(340.0 .<= x .<= 404.0, z .- 1.0, z)
fixed(structures) = configure(initial = InitialConditions(x = x, z = z, dx = 1.0),
                              forcing = Forcing(time = t2, hrms = hrms2, tp = tp2, swl = swl2),
                              bed = Bed(friction = 0.015),
                              structures = structures)
run12c = run_case(fixed(Structures(porous = PorousInput(x, z_bottom; porosity = 0.4, stone_diameter = 0.2))),
                  joinpath(CASES, "12_porous_layer"))
run12d = run_case(fixed(nothing), joinpath(CASES, "12_fixed_bed"))

fig = Figure(size = (900, 800))
a1 = panel(fig[1, 1]; xlabel = "cross-shore distance x (m)", ylabel = "elevation (m)", limits = (350, 420, 0, 7),
           title = "12 Default mode: a buried revetment (hardbottom_z) holds the dune front; the sand in front of its toe scours")
lines!(a1, x, z; color = BED0, label = "initial")
lines!(a1, run12a.res.x, run12a.res.zb[:, end]; color = COLORS[6], label = "final, sand only")
lines!(a1, run12b.res.x, run12b.res.zb[:, end]; color = COLORS[1], label = "final, with the revetment")
lines!(a1, x[inside], revetment[inside]; color = :black, linestyle = :dash, label = "revetment (hard bottom)")
legend!(a1)
a2 = panel(fig[2, 1]; xlabel = "time (hours)", ylabel = "elevation (m)", title = "a porous stone layer (IPERM) on a fixed bed lowers the run-up")
th = run12c.res.time ./ HOUR
lines!(a2, th, run12d.res.twl_R2; color = COLORS[6], label = "2 % total water level, no stone")
lines!(a2, th, run12c.res.twl_R2; color = COLORS[1], label = "2 % total water level, porous stone layer")
lines!(a2, th, run12c.res.swl; color = :gray50, linestyle = :dot, label = "still-water level")
legend!(a2)
front = @. 390.0 <= run12a.res.x <= 408.0
record("12", "hard bottom + porous layer", run12b, save_fig(fig, joinpath(FIGS, "12_structures.png"));
       extra = (dune_front_erosion_no_revetment = -minimum(run12a.res.dz[front, end]),
                dune_front_erosion_revetment = -minimum(run12b.res.dz[front, end]),
                max_R2_no_stone = finite_max(run12d.res.R2), max_R2_stone = finite_max(run12c.res.R2)))
println("  ", RESULTS["12"].extra)
fig


# %% 13 Beach water table
run13a = run_case(read_config(joinpath(INPUTS, "extended_groundwater.cshore")), joinpath(CASES, "13_gw_closed"))

x, z = sandy_profile(dune_crest = 5.0, berm = 1.8, berm_width = 40.0, length = 420.0)
t = collect(0.0:144.0) .* HOUR
n = length(t)
cfg13b = configure(
    initial = InitialConditions(x = x, z = z, dx = 1.0, dx_fine = 0.0),
    forcing = Forcing(time = t, hrms = fill(0.4, n), tp = fill(7.0, n), swl = sin.(2pi .* t ./ (12.42HOUR))),
    bed     = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.25e-3),
                  morphodynamic = false),
    groundwater = Groundwater(model = GroundwaterConfig(K = 5e-4, ne = 0.3, D = 5.0, gw_eta_landward = 1.5)),
    mode = :extended)
run13b = run_case(cfg13b, joinpath(CASES, "13_gw_inland"))

fig = plot_water_table([run13a.res, run13b.res], ["closed landward edge", "inland level 1.5 m"]; at_x = 385.0, window_s = 12.42HOUR,
                       xlim = (300, 420), ylim = (-2, 6), title = "13 Extended: beach water table under a 1 m tide")
r = run13a.res
last_tide = r.time .> r.time[end] - 12.42HOUR
ix = argmin(abs.(r.x .- 385.0))
mean_of(v) = sum(v) / length(v)
record("13", "beach water table", run13b, save_fig(fig, joinpath(FIGS, "13_groundwater.png"));
       extra = (berm_table_closed = mean_of(r.water_table[ix, last_tide]),
                berm_table_inland = mean_of(run13b.res.water_table[ix, last_tide]),
                berm_table_range = maximum(r.water_table[ix, last_tide]) - minimum(r.water_table[ix, last_tide])))
println("  ", RESULTS["13"].extra)
fig


# %% 99 Summary
println("\nExamples run in this session:")
for key in sort(collect(keys(RESULTS)))
    e = RESULTS[key]
    if haskey(e, :summary)
        @printf("  %s  %-36s %-9s %6.1f s  %5d nodes  erosion %.2f m  deposition %.2f m\n", key, e.title, e.mode,
                e.run.wall_s, e.summary.nodes, e.summary.max_erosion, e.summary.max_accretion)
    else
        println("  ", key, "  ", e.title)
    end
end
