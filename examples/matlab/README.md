# CSHORE from MATLAB

A MATLAB front end for the Julia model in this repository: describe a case with MATLAB arrays, run it
(MATLAB starts Julia), read the results back as arrays, plot them.

| file | what it is |
|---|---|
| `cshore_new_case.m` | describe a run: profile, forcing, options, feature blocks |
| `cshore_check_case.m` | check a case and say what to change (called for you) |
| `cshore_write_case.m` | write the case folder: `case.cshore` and CSV files |
| `cshore_run.m` | start Julia on a case folder, a `.cshore` file or a cshore.f infile |
| `cshore_read_results.m` | read `output.nc` into a struct of arrays |
| `cshore_summary.m` | key numbers of a run |
| `cshore_plot_profile.m`, `cshore_plot_compare.m`, `cshore_plot_bed_change.m`, `cshore_savefig.m` | figures |
| `cshore_setup.m`, `cshore_find_julia.m` | find Julia and the model, check that they work |
| `cshore_sections.m`, `cshore_num2str.m`, `cshore_parse_options.m`, `cshore_system.m`, `cshore_focus.m` | small parts the others use |
| `run_case.jl` | the Julia script `cshore_run` starts (also usable on its own) |
| `examples.m` | thirteen numbered examples, one `%%` section each |
| `example_sandy_profile.m`, `example_storm.m`, `example_report.m` | the profile, the storm and the printout the examples share |
| `test_examples.m` | runs every example without windows, checks the results, prints a table |
| `../inputs/` | ready-to-run, commented input files (shared by Julia, Python and MATLAB) |
| `cases/`, `figures/` | made by the examples: the inputs and outputs, and the figures |

The numbers in the examples are illustrations, not calibrations.

## Requirements

- MATLAB R2019b or newer, no toolboxes. Tested with R2022b on macOS only; the platform-specific parts are
  the quoting of the Julia command line in `cshore_run.m` (`if ispc`) and the search for Julia in
  `cshore_find_julia.m`.
- Julia 1.10 or newer (<https://julialang.org/downloads>).

## One-time setup

1. Install Julia.
2. In MATLAB, make this folder the current folder (`cd`) or add it to the path (`addpath`).
3. Install the model's Julia dependencies (a few minutes, once):

```matlab
cshore_setup('instantiate', true)
```

After that, `cshore_setup()` checks that Julia starts and the model loads.

### How MATLAB finds Julia

MATLAB started from the Dock or the Start menu does **not** see the `PATH` of your terminal. The search
order:

1. the option `'julia', '/full/path/to/julia'` of `cshore_run` and `cshore_setup`;
2. the environment variable `CSHORE_JULIA`;
3. the usual install places: `~/.juliaup/bin`, `/opt/homebrew/bin`, `/usr/local/bin`, `/usr/bin`,
   `/Applications/Julia-*.app`, and on Windows the juliaup and installer folders;
4. the `PATH` MATLAB has.

If Julia is not found, tell MATLAB where it is (`which julia` in a terminal; on Windows `where julia`).
Put the line in your `startup.m` to keep it:

```matlab
setenv('CSHORE_JULIA', '/full/path/to/julia')
```

The model is the repository this folder is in. For another copy set `CSHORE_REPO` the same way, or pass
`'repo', '/path/to/CSHORE'`.

## The two modes

| | `'mode', 'cshore_f'` (the default) | `'mode', 'extended'` |
|---|---|---|
| what runs | the original FORTRAN model **cshore.f**, reproduced | cshore.f plus the Julia extensions, with their own defaults |
| accepts | only cshore.f's own inputs. Anything else is **refused** with a message that names the setting | everything |
| grid and bed update | uniform grid `dx`; cshore.f's bed update | 0.1 m band at the beach face; exactly conservative bed update |

In MATLAB the mode is the `'mode'` option of `cshore_new_case`. In a `.cshore` file it is the root key
`mode = "extended"` above the first `[section]`; no key means `"cshore_f"`. An original cshore.f infile
runs in the default mode; `cshore_run('infile', 'mode', 'extended')` puts it on the extended model.

| feature | how to ask for it in `cshore_new_case` | mode needed |
|---|---|---|
| waves, setup, run-up, overtopping on a fixed bed | leave `'sediment'` out | default |
| movable sand bed, one grain size | `'sediment', struct('d50', 0.3e-3)` and an erosion bound | default |
| roller, wave-current interaction, no swash zone | `'options', struct('iroll', 1, 'iwcint', 1, 'iover', 0)` | default |
| oblique waves, alongshore current | `'wangle', 20` | default |
| tide and surge | part of `'swl'`; alongshore gradient: `'tidal', struct(...)` | default |
| breaker ratio | `'breaking', struct('gamma', 0.8)` | default |
| hard bottom (rock, revetment) | `'hardbottom_z', -12` or `'hardbottom', array` | default |
| porous stone layer | `'porous', struct('x', x, 'z_bottom', zb, 'stone_diameter', 0.2)` | default |
| vegetation drag | `'vegetation', struct(...)` | default |
| wind stress on the surf zone | `'wind', struct('time', t, 'w10', w)` | default |
| **fine grid band at the beach face** | automatic; or `'grid', struct('dx_fine', 0.1, 'refine_z0', 0, 'refine_z1', 5)` | extended |
| **dry slope failure, avalanching, creep** | `'slopes', struct('tanphi_dry', 0.8)` | extended |
| **several grain sizes** (sorting) | `'multifraction', struct('grain_sizes', [..], 'initial_fractions', [..])` | extended |
| **gravel** (size-adaptive transport) | `'multifraction', struct(..., 'transport_formula', 'size_adaptive')` | extended |
| **wave skewness / asymmetry** | `'wave_nonlinearity', struct('skewness', 1.0)` | extended |
| **permafrost thermal model** | `'thermal', struct('time', t, 'T_air', Ta, 'T_water', Tw, ...)` | extended |
| **wind-blown sand** (aeolian) | `'wind', struct(...)` and `'aeolian', struct('z_contour', 2.2)` | extended |
| **beach water table** (groundwater) | `'groundwater', struct('K', 5e-4, 'ne', 0.3, 'D', 5)` | extended |
| **wave reflection at a steep face** | `'face_reflect', struct(...)` | extended |
| other breaker methods, imposed alongshore current, limiters, solver and numerics settings | `'breaking', struct('method', ...)`, `'current'`, `'limiters'`, `'solver'`, `'numerics'` | extended |

A movable bed needs an **erosion bound**: `'hardbottom_z'` (a level), `'hardbottom'` (a surface), a
`'thermal'` block (frozen ground is the bound), or `'allow_unbounded', true` to run with none, as cshore.f
does. The friction factor is required too.

Text values are char (`'size_adaptive'`). Do not put cell arrays in `struct(...)`: MATLAB turns them into
struct arrays.

## Quick start

```matlab
x = (0:2:300).';                                           % m, increasing landward
z = interp1([0 215 251 266 276 300], [-7 -1 2 2.2 5.5 5.5], x);
t = (0:12).' * 3600;                                       % s: 13 times = 12 forcing windows
s = sin(pi * t / t(end)) .^ 2;                             % a storm that builds and decays

c = cshore_new_case(x, z, t, 0.8 + 1.2 * s, 9.0, 'swl', 0.3 + 1.4 * s, ...
        'friction', 0.015, 'sediment', struct('d50', 0.3e-3), 'hardbottom_z', -12);   % default mode
cshore_write_case(c, 'cases/my_storm');                    % case.cshore + bathy.csv + waves.csv
run = cshore_run('cases/my_storm');                        % starts Julia; writes output.nc there
res = cshore_read_results('cases/my_storm');               % a struct of arrays
disp(cshore_summary(res))
fig = cshore_plot_profile(res, 'title', 'my storm');
cshore_savefig(fig, 'my_storm.png');

c.mode = 'extended';                                       % the same case on the extended model
cshore_check_case(c);                                      % check a case you changed by hand
```

`cshore_run` also takes a `.cshore` file or an original cshore.f infile:

```matlab
cshore_run('../inputs/minimal_default.cshore', 'outfile', 'cases/minimal/output.nc');
cshore_run('../inputs/original_lstf.infile',   'outfile', 'cases/lstf/output.nc');
```

## Running the examples

In the MATLAB editor: open `examples.m`, run the first section (`00 Setup`) once, then any numbered
section with Run Section. From the command window or a terminal:

```matlab
examples                                  % all examples, figures shown
test_examples                             % all examples without windows, checked, with a table
ONLY = {'01', '06'}; test_examples        % only examples 01 and 06
```

```bash
matlab -batch "test_examples"
```

| # | example | mode |
|---|---|---|
| 01 | sand beach and dune in a storm | default |
| 02 | cshore.f's own options: roller, oblique waves, tide, vegetation | default |
| 03 | an original cshore.f `infile`, run unchanged, compared with the FORTRAN result | default |
| 04 | the storm of 01 in the two modes, side by side | both |
| 05 | three sand sizes: sorting | extended |
| 06 | permafrost bluff with the thermal model: thaw depth, thaw-limited erosion | extended |
| 07 | gravel beach: size-adaptive transport, with and without wave skewness | extended |
| 08 | fine grid band at the face and dry-slope failure of a steep scarp | extended |
| 09 | what a refusal looks like (caught and printed) | default |
| 10 | parameter sweep (three runs, one after the other) | default |
| 11 | wind-blown sand | extended |
| 12 | hard bottom (buried revetment) and a porous stone layer | default |
| 13 | beach water table (groundwater model), closed edge and an inland level | extended |

Every run takes 30 to 70 s on a laptop, about 30 s of it Julia starting. The whole set (24 model runs,
one at a time) takes 15 to 20 minutes. The cases are those of `examples/python/examples.py`.

## The input-file layout

`cshore_write_case(c, folder)` writes:

```
cases/my_storm/
    case.cshore     the model input: TOML text, commented; `mode` on top, then [sections]
    bathy.csv       x, z [, friction]            the profile, offshore point first
    waves.csv       time, hrms, tp, swl, wangle  the edges of the forcing windows
    climate.csv     time, T_air, T_water         (thermal runs)
    wind.csv, hardbottom.csv, fractions.csv, porous.csv, veg.csv, tide.csv, current.csv   (when used)
    output.nc       the results (after cshore_run)   output_run.json  mode, timing, sediment budget
    run.log         the Julia log
```

`case.cshore` in short (`examples/benchmarks/template.cshore` in the repository lists every section):

```toml
mode = "extended"            # or absent / "cshore_f": reproduce cshore.f

[options]                    # the switchboard: a flag turns a process on, its section says how
iprofl = 1                   # 1 = movable bed
ithermal = 1                 # needs a [thermal] section, and the section needs the flag

[grid]
dx = 1
[bathymetry]
file = "bathy.csv"
friction = 0.015
hardbottom_z = -12           # the erosion bound
[sediment]
d50 = 0.0003
[boundary]
bc_file = "waves.csv"
```

`cshore_write_case` sets the flags from the blocks you give.

Units are metres, seconds and degrees. `x` increases landward. Grain sizes are in metres. Wave height is
the root-mean-square height (Hs / 1.41). `time` holds the edges of the forcing windows (N rows = N-1
windows). Commented input files in `../inputs/`:

| file | what it shows |
|---|---|
| `minimal_default.cshore` | the smallest useful input; default mode |
| `extended_multigrain.cshore` | `mode = "extended"`, three sand sizes |
| `extended_thermal_bluff.cshore` (with `thermal_bluff_*.csv`) | `mode = "extended"`, permafrost bluff with the thermal model |
| `original_lstf.infile` | an original cshore.f infile (the LSTF laboratory case of the ERDC benchmarks) |
| `extended_groundwater.cshore` (with `groundwater_*.csv`) | `mode = "extended"`, beach water table under a tide |
| `dorian_duck_2019.cshore` (with `dorian_duck_2019_*.csv`) | `mode = "extended"`, Hurricane Dorian at the FRF, Duck (measured profile and forcing) |

Give `'outfile'` when you run them, so that the output does not land in `../inputs/`.

## Results fields

`res = cshore_read_results(folder)` returns a struct. Fields over space and time have size
`(ntime, nx)`: row 1 is the start of the run, row `end` the end. In mode `'extended'` the output grid is
finer at the beach face than the input profile.

| field | meaning |
|---|---|
| `x`, `time` | cross-shore position (m), model time (s) |
| `zb`, `dz` | bed elevation (m) and bed change since the start (m, negative = erosion) |
| `hrms`, `depth`, `setup`, `eta` | wave height, mean depth, wave setup above still water, mean water surface (m); NaN where dry |
| `swl` | still-water level the model used (m) |
| `umean`, `vmean` | mean cross-shore (undertow) and alongshore current (m/s) |
| `runup_z`, `runup_x` | elevation and position of the landward swash limit |
| `R2`, `twl_R2` | 2 % run-up height above still water, and the total water level `swl + R2` (m) |
| `overtopping` | overtopping rate at the crest (m2/s) |
| `grain_sizes`, `fractions`, `d50_surface` | with several grain sizes: classes (m), surface-layer fractions `(ntime, nx, nclass)`, surface mean size |
| `thaw_depth`, `frozen_table`, `T_surface` | with the thermal model: thaw depth (m), elevation of the frozen ground, surface temperature |
| `water_table`, `moisture` | with the groundwater model: water-table elevation (m), surface moisture |
| `info` | mode, wall time, sub-steps, sediment-budget residual of the run |

`output.nc` is CF NetCDF-4 (variables `zb`, `hrms`, `h`, `wsetup`, `runup_z`, `runup_R2p`, `ALT`,
`bed_mass`, ...; see the repository README), stored as `(x, time)`. `cshore_run` saves about 60 profiles
over the run (`'snapshots'`, or `'interval_s'` in seconds).

Plots: `cshore_plot_profile` (profile and bed change), `cshore_plot_compare` (several runs),
`cshore_plot_bed_change` (space-time).

## Troubleshooting

| symptom | what to do |
|---|---|
| `Julia was not found` | Install Julia, then `setenv('CSHORE_JULIA', '/full/path/to/julia')`. See "How MATLAB finds Julia" above. |
| `The CSHORE repository was not found` | `setenv('CSHORE_REPO', '/path/to/CSHORE')`: the folder with the model's `Project.toml`. |
| `The model's Julia dependencies are not installed yet` | `cshore_setup('instantiate', true)`, once. |
| the first run after installing or updating is silent for minutes | Julia is precompiling the model (once). Every run also spends about 30 s starting Julia. |
| `Undefined function 'cshore_new_case'` | Make this folder the current folder, or `addpath` it. |
| error `cshore:refusal`, "The default mode ... does not have: ..." | The input asks for an extension. Pass `'mode', 'extended'` (in a file: `mode = "extended"` as the first line), or remove the named setting. `cshore_new_case` catches most of these before Julia starts. The model's own refusal is passed on word for word. |
| `A movable bed needs an erosion bound` | Give `'hardbottom_z'`, `'hardbottom'`, a `'thermal'` block, or `'allow_unbounded', true`. |
| `[sediment] has no setting 'efb'` | A misspelt key. The message lists the valid ones. |
| a run fails otherwise | The error (`cshore:run`) carries the Julia message. `run.log` in the case folder has the rest. |
| Julia fails with a library error (`libstdc++`, `libcurl`, `GLIBCXX`) on Linux | MATLAB puts its own libraries first. `cshore_system.m` empties `LD_LIBRARY_PATH` for the Julia call; if your site sets other variables, start MATLAB from a clean shell. |
| the run is slow | Use a larger `dx`. In extended mode the 0.1 m face band sets the time step; `'grid', struct('dx_fine', 0)` turns it off. |
| catch an error in a script | `try ... catch err`, then test `err.identifier` (`cshore:refusal`, `cshore:input`, `cshore:setup`, `cshore:run`). Example 09 shows it. |

## What is not available from MATLAB

These need Julia (`configure(...)`) or an original infile:

- **several profile lines** (ILINE > 1), **dike erosion** (IPROFL = 2), the **wire mesh** (ISEDAV = 2) and
  **clay** (ICLAY): infile only. `cshore_run('that.infile')` runs them;
- **snow model parameters**: a file can only give a measured `snow_depth` series
  (`'thermal', struct(..., 'snow_depth', sd)`);
- aeolian **density / multi-species vegetation cover**: the file form is the contour cover (`z_contour`);
- sediment provenance tracking, ensembles and the BMI interface.

There is no parallel runner, no sweep function (example 10 is a `for` loop), no CSV export and no infile
converter.
