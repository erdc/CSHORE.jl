# CSHORE.jl examples in Julia

Thirteen numbered examples of the Julia API: build a case with `configure(...)` (or read an input file
with `read_config`), run it with `run_simulation!`, read the results, plot them. They are the same cases
as the Python examples in `../python/`.

| file | what it is |
|---|---|
| `examples.jl` | the thirteen examples, as `# %%` cells (VS Code) or a plain script |
| `cshore_examples.jl` | a small helper: profile and storm builders, `run_case`, `read_results`, plotting |
| `test_examples.jl` | runs every example, checks the results, prints a summary table |
| `../inputs/` | ready-to-run, commented input files (shared by Julia, Python and MATLAB) |
| `Project.toml` | the Julia environment of this folder (the model, CairoMakie, NCDatasets) |
| `cases/`, `figures/` | created by the examples: the model outputs and the figures |

The parameter values in the examples are illustrations, not calibrations.

## Setup

You need Julia 1.10 or newer (<https://julialang.org/downloads>). Once, from this folder:

```bash
cd examples/julia
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

This installs the model from this repository (two folders up) and the plotting packages (a few minutes).

## Running the examples

Terminal:

```bash
julia --project=. examples.jl                # all examples, one after the other
julia --project=. test_examples.jl           # all examples and the input files, checked, with a summary table
julia --project=. test_examples.jl 01 06     # only examples 01 and 06
julia --project=. test_examples.jl --inputs  # only the files in ../inputs/
```

VS Code (Julia extension): open this folder, pick it as the Julia environment, open `examples.jl`; run
the first cell (`00 Setup`) once, then any numbered cell with Alt+Enter.

The first run of each kind compiles the model (about 20 s).

## A run in three calls

```julia
using CSHORE
include("cshore_examples.jl")                       # read_results and the plots

x, z = sandy_profile()                              # m; x increases landward, z is positive up
t, hrms, tp, swl = storm(hours = 18.0)              # s, m, s, m; t holds the edges of the forcing windows

cfg = configure(
    initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = -15.0),
    forcing = Forcing(time = t, hrms = hrms, tp = tp, swl = swl),
    bed     = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3)))        # default mode

state = run_simulation!(cfg, Output(outdir = "cases/my_storm", outfile = "output.nc", interval_s = 3600.0,
                                    composition = false, T_profile = false, transport = false))
res = read_results("cases/my_storm/output.nc")
plot_overview(res; title = "my storm")
```

The same case from an input file:

```julia
cfg = read_config("../inputs/minimal_default.cshore")     # or an original cshore.f infile
```

Three things are required and have no default: the friction factor, the sediment (leave it out for a
fixed bed), and an erosion bound for a movable bed (`hardbottom_z`, or the thermal model).

## The two modes

| | `mode = :cshore_f` (the default) | `mode = :extended` |
|---|---|---|
| what runs | the original FORTRAN model **cshore.f**, reproduced | cshore.f plus the Julia extensions, with their own defaults |
| accepts | only cshore.f's own inputs; anything else is **refused** with a message naming the setting | everything |
| grid and bed update | uniform grid `dx`; cshore.f's bed update | 0.1 m band at the beach face; exactly conservative bed update |

In Julia the mode is the `mode` keyword of `configure`. In a `.cshore` file it is the root key
`mode = "extended"` on a line above the first `[section]` (no key = cshore.f). An original cshore.f
infile runs in the default mode; `read_config("infile"; mode = :extended)` puts it on the extended model.

| feature | how to ask for it | mode needed | example |
|---|---|---|---|
| waves, setup, run-up on a fixed bed | `Bed(friction = ...)` with no sediment | default | 12 |
| movable sand bed, one grain size | `Bed(sediment = SedimentConfig(d50 = ...))` + an erosion bound | default | 01 |
| roller, oblique waves | `Hydrodynamics(roller = true, angle = true)`, `Forcing(wang = ...)` | default | 02 |
| tide / surge | part of `Forcing(swl = ...)` | default | 02 |
| vegetation drag | `Vegetation(drag = VegetationInput(...))` | default | 02 |
| hard bottom (rock, revetment) | `InitialConditions(hardbottom_z = level or vector)` | default | 12 |
| porous stone layer | `Structures(porous = PorousInput(x, z_bottom; ...))` | default | 12 |
| an original cshore.f infile | `read_config("infile")` | default | 03 |
| **fine grid band at the beach face** | automatic; or `InitialConditions(dx_fine = 0.1, refine = :elevation, ...)` | extended | 04, 08 |
| **dry slope failure** | `Bed(slopes = SlopeRelaxationConfig(tanphi_dry = ...))` | extended | 08 |
| **several grain sizes** (sorting) | `InitialConditions(composition = BedComposition(grain_sizes = [...], fractions = [...]))` | extended | 05 |
| **gravel** | `Bed(transport = TransportOptions(formula = :size_adaptive))` | extended | 07 |
| **wave skewness** | `Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = true, skewness = 1.0))` | extended | 07 |
| **permafrost thermal model** | `Thermal(...)` + `Forcing(thermal = ThermalForcing(...))` | extended | 06 |
| **wind-blown sand** | `Aeolian(...)` + `Forcing(wind = WindForcing(...))` | extended | 11 |
| **beach water table** | `Groundwater(model = GroundwaterConfig(...))` | extended | 13 |

Every setting, its default and a comment are in `src/config_categories.jl` and `src/config.jl`.

## The examples

| # | example | mode |
|---|---|---|
| 01 | sand beach and dune in a storm; choosing what to write to disk | default |
| 02 | cshore.f's own options: roller, oblique waves, tide, vegetation | default |
| 03 | an original cshore.f `infile`, run unchanged, compared with the FORTRAN result; converted to `.cshore` and read back | default |
| 04 | the storm of 01 in the two modes, side by side | both |
| 05 | three sand sizes: sorting | extended |
| 06 | permafrost bluff with the thermal model: thaw depth, thaw-limited erosion | extended |
| 07 | gravel beach: size-adaptive transport, with and without wave skewness | extended |
| 08 | fine grid band at the face + dry-slope failure of a steep scarp | extended |
| 09 | what a refusal looks like (caught and printed) | default |
| 10 | a parameter sweep (a loop over one setting) | default |
| 11 | wind-blown sand | extended |
| 12 | hard bottom (buried revetment) and a porous stone layer | default |
| 13 | beach water table: one run from an input file, one from `configure` | extended |

## Input files

A `.cshore` file is text (TOML) with CSV files beside it:

| file | what it shows |
|---|---|
| `minimal_default.cshore` | the smallest useful input; default mode |
| `extended_multigrain.cshore` | `mode = "extended"`, three sand sizes |
| `extended_thermal_bluff.cshore` (+ `thermal_bluff_*.csv`) | `mode = "extended"`, permafrost bluff with the thermal model |
| `extended_groundwater.cshore` (+ `groundwater_*.csv`) | `mode = "extended"`, beach water table (example 13 runs it) |
| `dorian_duck_2019.cshore` (+ `dorian_duck_2019_*.csv`) | `mode = "extended"`, Hurricane Dorian at the FRF, Duck (measured profile and forcing) |
| `original_lstf.infile` | an original cshore.f infile (the LSTF laboratory case; example 03 runs it) |

Units are metres, seconds and degrees. `x` increases landward. Grain sizes are in metres. The wave
height is the root-mean-square height (Hs / 1.41). `time` holds the edges of the forcing windows
(N values = N-1 windows).

## Output

`Output(...)` says what `run_simulation!` writes:

| setting | meaning |
|---|---|
| `outdir`, `outfile` | where the NetCDF file goes |
| `interval_s` | time between saved profiles (s); 0 = every forcing window. The final state is always saved |
| `composition` | save the bed layers of every grain size (needed for `plot_composition`; large) |
| `T_profile` | save the ground temperature field of thermal runs (large) |
| `transport` | save the transport rate of every grain size (large) |

The three switches are on by default in the model; `run_case` in the helper turns them off unless asked.

`read_results(file)` returns arrays of shape `(nx, ntime)`: column 1 is the start of the run, the last
column the end. In mode `:extended` the grid is finer at the beach face than the input profile.

| field | meaning |
|---|---|
| `x`, `time` | cross-shore position (m), model time (s) |
| `zb`, `dz` | bed elevation (m) and bed change since the start (m, negative = erosion) |
| `hrms`, `depth`, `setup`, `eta` | wave height, mean depth, wave setup, mean water surface (m); NaN where dry |
| `swl` | still-water level the model used (m) |
| `umean`, `vmean` | mean cross-shore and alongshore current (m/s) |
| `runup_z`, `R2`, `twl_R2` | swash limit (m), 2 % run-up above still water (m), `swl + R2` (m) |
| `grain_sizes`, `fractions`, `d50_surface` | with saved composition: classes (m), surface fractions `(nx, nclass, ntime)`, surface mean size |
| `thaw_depth`, `frozen_table` | with the thermal model: thaw depth (m), elevation of the frozen ground |
| `water_table` | with the groundwater model: water-table elevation (m) |

The final bed is also in the returned state: `state.zb[1:state.jmax[1], 1]`.
`mass_budget_terms(state, cfg, 1).residual` is the sediment-budget residual (m³ per m of shore): zero
to rounding in mode `:extended`, not in the default mode (cshore.f's bed update does not conserve sand
exactly).

Plots (CairoMakie): `plot_overview`, `plot_profile`, `plot_bed_change`, `plot_compare`,
`plot_composition`, `plot_thaw`, `plot_water_table`; `save_fig(fig, path)` writes a PNG.

## Troubleshooting

| symptom | what to do |
|---|---|
| `Package CSHORE not found` or `CairoMakie not found` | Start Julia with `--project=.` from this folder, and run the setup step once. |
| the first run sits silent for a while | Julia is compiling the model and the plotting package. It happens once per session. |
| `ArgumentError: ... the default mode ... reproduces cshore.f, which does not have: ...` | The case asks for an extension. Pass `mode = :extended` (or add `mode = "extended"` as the first line of the `.cshore` file), or remove the named setting. Example 09 shows the messages. |
| `a morphodynamic run needs an erosion bound` | Give `InitialConditions(hardbottom_z = ...)`, or `Thermal(...)`, or `allow_unbounded = true`. |
| `MethodError: ... got unsupported keyword argument "efb"` | A misspelt setting. The last line of the message lists the valid names. |
| `Warning: transport is still active at the seaward end ...` | The profile starts in water too shallow for the waves. Extend it offshore (depth of at least 3 Hrms). |
| `Warning: GroundwaterConfig is set but no AeolianConfig is present` | Harmless in example 13: the water table is computed, and nothing uses the surface moisture. |
| a variable is "not defined" when a cell is run alone | Run the `00 Setup` cell first. |
| the run is slow | Use a larger `dx`. In extended mode the 0.1 m face band sets the step; `InitialConditions(dx_fine = 0.0)` turns it off. |
| the disk fills up | Raise `interval_s`, and leave `composition`, `T_profile` and `transport` off. |
| example 06 gives slightly different numbers than the Python example 06 | Expected. The thawing bluff amplifies last-digit differences in the inputs (about a centimetre in the final bed). The other examples agree with Python to rounding. |
