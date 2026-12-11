# CSHORE from Python

A Python front end for the Julia model: describe a case with numpy arrays, run it, read and plot the results.

| file | what it is |
|---|---|
| `cshore_py.py` | the helper module: write a case, run it, read results, plot, export CSV |
| `run_case.jl` | the small Julia script `cshore_py.run` starts (also usable on its own) |
| `examples.py` | thirteen numbered examples as `# %%` cells (Spyder) or a plain script |
| `test_examples.py` | runs every example without windows, checks the results, prints a table |
| `../inputs/` | ready-to-run, commented input files (shared by Julia, Python and MATLAB) |
| `cases/`, `figures/` | created by the examples: the generated inputs and outputs, and the figures |

## Requirements

- Python 3.9+ with `numpy` and `matplotlib`, and one NetCDF reader: `netCDF4` (in Anaconda), or `xarray`
  with a NetCDF-4 backend, or `h5py` (not `scipy.io.netcdf`).
- Julia 1.10 or newer (<https://julialang.org/downloads>).

## One-time Julia setup

With `<repo>` the folder that holds the model's `Project.toml` (two levels above this file):

```bash
julia --project=<repo> -e 'using Pkg; Pkg.instantiate()'
```

Then check from Python:

```python
import cshore_py as cp
cp.check_setup()          # prints the Julia and CSHORE versions it found
```

For another Julia or repository pass `julia=` / `repo=` to `cp.run` and `cp.check_setup`, or set the
environment variables `CSHORE_JULIA` and `CSHORE_REPO`.

## The two modes

| | `mode = "cshore_f"` (the default) | `mode = "extended"` |
|---|---|---|
| what runs | the original FORTRAN model **cshore.f**, reproduced | cshore.f plus the Julia extensions, with their own defaults |
| accepts | only cshore.f's own inputs; anything else is **refused** with a message naming the setting | everything |
| grid and bed update | uniform grid `dx`; cshore.f's bed update | 0.1 m band at the beach face; exactly conservative bed update |

In Python it is the `mode=` argument of `cp.new_case`; in a `.cshore` file it is the root key
`mode = "extended"` on a line above the first `[section]` (no key = `"cshore_f"`). An original cshore.f
infile runs in the default mode; `cp.run("infile", mode="extended")` puts it on the extended model.

| feature | how to ask for it in `cp.new_case` | mode needed |
|---|---|---|
| waves, setup, run-up, overtopping on a fixed bed | `sediment=None` | default |
| movable sand bed, one grain size | `sediment=dict(d50=...)` + an erosion bound | default |
| roller, wave-current interaction, no swash zone | `options=dict(iroll=1, iwcint=1, iover=0)` | default |
| oblique waves, alongshore current | `wangle=...` | default |
| tide / surge | part of `swl`; alongshore gradient: `tidal=dict(...)` | default |
| breaker ratio | `breaking=dict(gamma=0.8)` | default |
| hard bottom (rock, revetment) | `hardbottom_z=...` or `hardbottom=<array>` | default |
| porous stone layer | `porous=dict(x=..., z_bottom=..., stone_diameter=...)` | default |
| vegetation drag | `vegetation=dict(...)` | default |
| wind stress on the surf zone | `wind=dict(time=..., w10=...)` | default |
| **fine grid band at the beach face** | automatic; or `grid=dict(dx_fine=0.1, refine_z0=..., refine_z1=...)` | extended |
| **dry slope failure, avalanching, creep** | `slopes=dict(tanphi_dry=..., creep=dict(...))` | extended |
| **several grain sizes** (sorting) | `multifraction=dict(grain_sizes=[...], initial_fractions=[...])` | extended |
| **gravel** (size-adaptive transport, Kobayashi gravel) | `multifraction=dict(..., transport_formula="size_adaptive")` | extended |
| **wave skewness / asymmetry** | `wave_nonlinearity=dict(skewness=1.0)` (closure "ruessink" only) | extended |
| **permafrost thermal model** | `thermal=dict(time=..., T_air=..., T_water=..., ...)` | extended |
| **wind-blown sand** (aeolian) | `wind=dict(...)` + `aeolian=dict(...)` | extended |
| **beach water table** (groundwater) | `groundwater=dict(K=..., ne=..., D=..., gw_eta_landward=...)` | extended |
| **wave reflection at a steep face** | `face_reflect=dict(...)` | extended |
| other breaker methods, imposed alongshore current, bed-change limiters, solver/numerics settings | `breaking=dict(method=...)`, `current=`, `limiters=`, `solver=`, `numerics=` | extended |

A movable bed needs an **erosion bound**: `hardbottom_z=` (a level), `hardbottom=` (a surface), a
`thermal` block (frozen ground is the bound), or `allow_unbounded=True` (none, as cshore.f). The friction
factor is required too.

## Quick start

```python
import numpy as np
import cshore_py as cp

x = np.arange(0.0, 301.0, 2.0)                              # m, increasing landward
z = np.interp(x, [0, 215, 251, 266, 276, 300], [-7, -1, 2, 2.2, 5.5, 5.5])
t = np.arange(0, 13) * 3600.0                               # s: 13 times = 12 forcing windows
s = np.sin(np.pi * t / t[-1]) ** 2                          # a storm that builds and decays

case = cp.new_case(x, z, t, hrms=0.8 + 1.2 * s, tp=9.0, swl=0.3 + 1.4 * s,
                   friction=0.015, sediment=dict(d50=0.3e-3), hardbottom_z=-12.0)   # default mode
cp.write_case(case, "cases/my_storm")                       # case.cshore + bathy.csv + waves.csv
run = cp.run("cases/my_storm")                              # starts Julia; writes output.nc there
res = cp.read_results("cases/my_storm")                     # numpy arrays
print(cp.summary(res))
cp.plot_overview(res, "my storm").savefig("my_storm.png")
cp.export_csv(res, "cases/my_storm")                        # final_profile.csv, timeseries.csv

case_x = cp.set_option(case, "mode", "extended")            # the same case on the extended model
runs = cp.sweep(case, "sediment.effb", [0.002, 0.005, 0.01], "cases/sweep")   # 3 parallel runs
```

`cp.run` also takes a `.cshore` file or an original cshore.f infile directly:

```python
cp.run("../inputs/minimal_default.cshore", outfile="cases/minimal/output.nc")
cp.run("../inputs/original_lstf.infile",   outfile="cases/lstf/output.nc")
```

## Running the examples

Terminal:

```bash
cd examples/python
python examples.py                 # all examples, figures shown one by one
python test_examples.py            # all examples without windows, checked, with a summary table
python test_examples.py 01 06      # only examples 01 and 06
```

Spyder: open `examples.py`, run the first cell (`00 Setup`) once, then any numbered cell with
Ctrl+Enter (Cmd+Enter on a Mac); the cells are independent.

| # | example | mode |
|---|---|---|
| 01 | sand beach and dune in a storm | default |
| 02 | cshore.f's own options: roller, oblique waves, tide, vegetation | default |
| 03 | an original cshore.f `infile`, run unchanged, compared with the FORTRAN result; converted to `.cshore` | default |
| 04 | the storm of 01 in the two modes, side by side | both |
| 05 | three sand sizes: sorting | extended |
| 06 | permafrost bluff with the thermal model: thaw depth, thaw-limited erosion | extended |
| 07 | gravel beach: size-adaptive transport, with and without wave skewness | extended |
| 08 | fine grid band at the face + dry-slope failure of a steep scarp | extended |
| 09 | what a refusal looks like (caught and printed) | default |
| 10 | parameter sweep in parallel processes | default |
| 11 | wind-blown sand | extended |
| 12 | hard bottom (buried revetment) and a porous stone layer | default |
| 13 | beach water table (groundwater model), closed edge and an inland level | extended |

Each run includes about 30 s of Julia start-up and compilation.

## The input-file layout

`cp.write_case(case, folder)` writes:

```
cases/my_storm/
    case.cshore     the model input: TOML text, commented; `mode` on top, then [sections]
    bathy.csv       x, z [, friction]            the profile, offshore point first
    waves.csv       time, hrms, tp, swl, wangle  the edges of the forcing windows
    climate.csv     time, T_air, T_water         (thermal runs)
    wind.csv, hardbottom.csv, fractions.csv, porous.csv, veg.csv, tide.csv, current.csv   (when used)
    output.nc       the results (after cp.run)       output_run.json  mode, timing, sediment budget
    run.log         the Julia log
```

`case.cshore` in short (`examples/benchmarks/template.cshore` in the repository lists every section):

```toml
mode = "extended"            # or absent / "cshore_f": reproduce cshore.f

[options]                    # the switchboard: a flag turns a process on, its section says how
iprofl = 1                   # 1 = movable bed
ithermal = 1                 # needs a [thermal] section, and vice versa

[grid]
dx = 1.0
[bathymetry]
file = "bathy.csv"
friction = 0.015
hardbottom_z = -12.0         # the erosion bound
[sediment]
d50 = 0.0003
[boundary]
bc_file = "waves.csv"
```

Units are metres, seconds and degrees; `x` increases landward; grain sizes are in metres; wave height is
the root-mean-square height (Hs / 1.41); `time` holds the edges of the forcing windows (N rows = N-1
windows). Hand-written inputs in `../inputs/`:

| file | what it shows |
|---|---|
| `minimal_default.cshore` | the smallest useful input; default mode |
| `extended_multigrain.cshore` | `mode = "extended"`, three sand sizes |
| `extended_thermal_bluff.cshore` (+ `thermal_bluff_*.csv`) | `mode = "extended"`, permafrost bluff with the thermal model |
| `original_lstf.infile` | an original cshore.f infile (the LSTF laboratory case of the ERDC benchmarks) |
| `extended_groundwater.cshore` (+ `groundwater_*.csv`) | `mode = "extended"`, beach water table under a tide |
| `dorian_duck_2019.cshore` (+ `dorian_duck_2019_*.csv`) | `mode = "extended"`, Hurricane Dorian at the FRF, Duck (measured profile and forcing) |

## Output variables

`cp.read_results(folder)` returns a dict of numpy arrays. Fields over space and time have shape
`(ntime, nx)`. In mode `"extended"` the output grid is finer at the beach face than the input profile.

| key | meaning |
|---|---|
| `x`, `time` | cross-shore position (m), model time (s) |
| `zb`, `dz` | bed elevation (m) and bed change since the start (m, negative = erosion) |
| `hrms`, `depth`, `setup`, `eta` | wave height, mean depth, wave setup above still water, mean water surface (m) |
| `swl` | still-water level the model used (m) |
| `umean`, `vmean` | mean cross-shore (undertow) and alongshore current (m/s) |
| `runup_z`, `runup_x` | elevation and position of the landward swash limit |
| `R2`, `twl_R2` | 2 % run-up height above still water, and the total water level `swl + R2` (m) |
| `overtopping` | overtopping rate at the crest (m2/s) |
| `grain_sizes`, `fractions`, `d50_surface` | with several grain sizes: classes (m), surface-layer fractions `(ntime, nx, nclass)`, surface mean size |
| `thaw_depth`, `frozen_table`, `T_surface` | with the thermal model: thaw depth (m), elevation of the frozen ground, surface temperature |
| `water_table`, `moisture` | with the groundwater model: water-table elevation (m), surface volumetric moisture |
| `info` | mode, wall time, sub-steps, sediment-budget residual of the run |

`output.nc` itself is CF NetCDF-4 (variables `zb`, `hrms`, `h`, `wsetup`, `runup_z`, `runup_R2p`, `ALT`,
`bed_mass`, ...; see the repository README). `cp.run` saves about 60 profiles over the run by default
(`snapshots=`, or `interval_s=` in seconds) and leaves out the large optional fields (`transport=True`,
`temperature_profile=True` add them).

Plots: `plot_profile`, `plot_bed_change` (space-time), `plot_waves` (wave height and water level
transects), `plot_runup`, `plot_composition`, `plot_thaw`, `plot_compare` (several runs), `plot_overview`
(one page). Tables: `summary(res)`, `export_csv(res, folder)`.

## Troubleshooting

| symptom | what to do |
|---|---|
| `Julia was not found` | Install Julia, restart Python/Spyder, or set `CSHORE_JULIA` to the full path (`which julia`; on Windows `where julia`). |
| `The CSHORE repository was not found` | Set `CSHORE_REPO` to the folder with the model's `Project.toml`, or pass `repo=`. |
| `The model's Julia dependencies are not installed yet` | Run the one-time setup above, or `cp.check_setup(instantiate=True)`. |
| the first run after installing or updating sits silent for minutes | Julia is precompiling the package (once). |
| `CshoreRefusal: The default mode ... does not have: ...` | The input asks for an extension. Pass `mode="extended"` (or add `mode = "extended"` as the first line of the `.cshore` file), or remove the named setting. |
| `A movable bed needs an erosion bound` | Give `hardbottom_z=`, `hardbottom=`, a `thermal` block, or `allow_unbounded=True`. |
| `[sediment] has no setting 'efb'. Did you mean 'effb'?` | A misspelt key; the message lists the valid ones. |
| `model warning: ... unknown parameter ...` after a run | A key in a hand-written `.cshore` file that the model ignored; check its spelling. |
| `model warning: transport is still active at the seaward end ...` | The profile starts in water too shallow for the waves; extend it offshore (depth of at least 3 Hrms). |
| a run fails otherwise | `CshoreError` carries the Julia message; `err.log_tail` and `run.log` in the case folder have the rest. |
| the run is slow | Use a larger `dx`; in extended mode the 0.1 m face band sets the step (`grid=dict(dx_fine=0.0)` turns it off); pass `timeout=` to stop a run that takes too long. |

## What is not available from Python

`cshore_py` writes `.cshore` files, so it reaches what the `.cshore` reader reaches. These need Julia
(`configure(...)`) or an original infile:

- **several profile lines** (ILINE > 1), **dike erosion** (IPROFL = 2), the **wire mesh** (ISEDAV = 2) and
  **clay** (ICLAY): infile only -- `cp.run("that.infile")` runs them;
- **snow model parameters** (`SnowConfig`): a file can only give a measured `snow_depth` series
  (`thermal=dict(..., snow_depth=...)`);
- aeolian **density / multi-species vegetation cover**: the file form is the contour cover (`z_contour`);
- sediment **provenance tracking**, ensembles and the BMI interface.
