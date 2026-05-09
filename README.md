# CSHORE.jl

Cross-shore wave, hydrodynamic, sediment-transport, and morphology model in Julia.

This README is a usage guide. For the underlying physics, see the methods write-ups
under [`docs/`](docs/).

---

## Installation

Requires **Julia 1.10 LTS**. Install via [juliaup](https://github.com/JuliaLang/juliaup):

```bash
curl -fsSL https://install.julialang.org | sh
juliaup add 1.10
juliaup default 1.10
```

Clone the repo and instantiate the project:

```bash
git clone https://github.com/ncohn/CSHORE.jl.git
cd CSHORE.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

First run takes ~5–10 minutes (downloads `NCDatasets`, `FFTW`, etc. and precompiles).

---

## Running the GUI

The QML.jl GUI under [`qml_gui/`](qml_gui/) is the user-facing front-end. It drives
`run_simulation!` directly from a form, supports CSV imports for bathymetry / waves
/ thermal forcing, multi-fraction sediment, optional thermal-permafrost coupling,
and produces a multi-panel result figure.

### Launch

| Platform | Command |
| -------- | ------- |
| macOS    | Double-click [`qml_gui/run_qml.command`](qml_gui/run_qml.command) (right-click → Open the first time, Gatekeeper) |
| Windows  | Double-click [`qml_gui/run_qml.bat`](qml_gui/run_qml.bat)               |
| Linux    | `./qml_gui/run_qml.sh` from a terminal                                  |

You can also invoke directly:

```bash
julia --threads=auto --project=qml_gui qml_gui/cshore_qml.jl
```

First launch installs QML.jl + Qt6 binaries (~300 MB). Subsequent launches start in
seconds.

### Test inputs

Sample bathymetry, wave, and thermal-forcing CSVs live under
[`qml_gui/example_csvs/`](qml_gui/example_csvs/). To regenerate them:

```bash
julia qml_gui/example_csvs/generate_examples.jl
```

A typical thermal demo: load `bathy_beach_dune.csv` + `waves_year.csv` + tick
*Enable thermal model* + load `temps_arctic_year.csv`. Click **Run simulation**.

---

## Running the benchmark suites

There are five tracked benchmark sets under [`examples/benchmarks/`](examples/benchmarks/),
each with its own `README.md` and a runner script.

### ERDC USACE testbed

Eight historical cases (`agate_oct`, `agate_sep`, `frf_morpho_070`, `frf_morpho_071`,
`frf_runup_2`, `frf_runup_3`, `gee`, `lstf`) with reference outputs. Used for
parity testing against FORTRAN CSHORE_USACE.

```bash
julia --project=. examples/benchmarks/erdc_usace/run_benchmarks.jl
julia --project=. examples/benchmarks/erdc_usace/plot_benchmarks.jl
```

Each case lives under `examples/benchmarks/erdc_usace/cases/<name>/` with a
FORTRAN `.infile`. The runner reads each, runs `CSHORE.jl`, and tabulates wave-height /
setup / runup metrics against the reference solution. See
[`examples/benchmarks/erdc_usace/README.md`](examples/benchmarks/erdc_usace/README.md).

### XBeach reference cases

Three cases (`Boers_1C`, `DUROS_7000308`, `GWK98_F1`) cross-validating against
XBeach output:

```bash
julia --project=. examples/benchmarks/xbeach/run_xbeach_benchmarks.jl
julia --project=. examples/benchmarks/xbeach/lip_11d_test_1c.jl
```

See [`examples/benchmarks/xbeach/README.md`](examples/benchmarks/xbeach/README.md).

### Analytical benchmarks

Seven simple cases with closed-form expected solutions (linear shoaling, Snell's
refraction, Dean equilibrium profile, undertow balance, longshore current, etc.):

```bash
for f in examples/benchmarks/analytical/*.jl; do
    julia --project=. "$f"
done
```

### Aeolian

20 cases under [`examples/benchmarks/aeolian/`](examples/benchmarks/aeolian/) covering
dry-beach buildup, vegetation-mediated deposition, multi-fraction armouring, dune
growth, and Arctic-composite scenarios. Run individually:

```bash
julia --project=. examples/benchmarks/aeolian/01_dry_beach_buildup.jl
```

### Fluvial

Stable-channel and degradation tests under
[`examples/benchmarks/fluvial/`](examples/benchmarks/fluvial/).

---

## Running the examples

Stand-alone demonstration scripts live under [`examples/`](examples/). All assume
the main project is active (`julia --project=.`).

| Script | What it does |
| ------ | ------------ |
| `phase3_morphodynamics.jl`  | Single-grain morphodynamic test case (planar beach, 30 days) |
| `phase4_multifraction.jl`   | Three-fraction grain-sorting test |
| `phase4_long_term.jl`       | Multi-year variable wave climate run |
| `phase4_mass_balance.jl`    | Mass-balance comparison across BC depths |
| `phase5_bmi_example.jl`     | BMI v2.0 wrapper demo (lifecycle + grid info + value access) |
| `thermal_seasonal_1yr.jl`   | Annual seasonal active-layer cycle on an arctic bluff |
| `revetment_demo.jl`         | Hardbottom + dynamic revetment configuration |
| `nbs_comparison.jl`         | Nature-based solutions: vegetation, gravel, breakwater comparisons |
| `interactive_notebook.jl`   | Pluto reactive notebook (open via `using Pluto; Pluto.run()`) |
| `q2d_oblique_wave_evolution.jl`     | Quasi-2D transect-grid example |
| `q2d_jetty_longshore_drift.jl`      | Jetty / longshore-drift Q2D demo |
| `q2d_nourishment_variable_angle.jl` | Beach nourishment under variable wave angle |
| `sedex2_hindcast.jl`        | SEDEX2 field hindcast (Oysterville, WA) |
| `tuktoyaktuk_hindcast.jl`   | Tuktoyaktuk Arctic-coast hindcast |
| `tuktoyaktuk_calibration.jl`| Calibration sweep for the Tuktoyaktuk site |

Run one with:

```bash
julia --project=. examples/phase4_multifraction.jl
```

The calibration scripts (`sedex2_calibrate_*.jl`) use `SymbolicRegression` and
`Evolutionary` and live in a separate environment under
[`examples/Project.toml`](examples/Project.toml):

```bash
julia --project=examples examples/sedex2_calibrate_ga.jl
```

---

## Setting up a new case

Three input paths are supported. Pick whichever fits your workflow.

### 1. FORTRAN-compatible `.infile` (legacy USACE workflows)

```julia
using CSHORE
cfg = read_infile("path/to/run.infile")
run_simulation!(cfg; outfile="run.nc", outdir="./out")
```

`read_infile` parses the standard CSHORE_USACE `.infile` format including ERDC
`-->` annotations. Fixtures are in [`test/fixtures/`](test/fixtures/) and the ERDC
cases under `examples/benchmarks/erdc_usace/cases/<name>/` (the file simply named
`infile`).

### 2. CSHORE.jl native `.cshore` TOML

A TOML file plus separate CSVs for bathymetry and wave time series. Easier to edit
than the FORTRAN format:

```toml
# example.cshore
[grid]
dx = 1.0

[bathymetry]
file = "bathy.csv"          # columns: x, z

[boundary]
bc_file = "waves.csv"       # columns: time, hrms, tp, swl  (wangle optional)

[sediment]
d50 = 3e-4
```

```julia
cfg = read_cshorejl("example.cshore")
run_simulation!(cfg; outfile="example.nc")
```

### 3. Programmatic config (most flexibility for tests + Julia-native workflows)

```julia
cfg = build_config(;
    dx = 1.0,
    bathymetry_x = collect(0.0:1.0:300.0),
    bathymetry_z = [-8.0 + 0.05*x for x in 0.0:1.0:300.0],
    timebc       = [0.0, 43200.0],
    hrmsbc       = [1.0, 1.0],
    tpbc         = [8.0, 8.0],
    swlbc        = [0.5, 0.5],
    sediment     = make_sediment(d50 = 3e-4, effb = 0.005),
    multifraction = MultifractionConfig(
        grain_sizes      = [0.15e-3, 0.30e-3, 0.60e-3],
        initial_fractions = [0.3, 0.5, 0.2],
    ),
    options      = OptionFlags(iprofl = 1),
)
run_simulation!(cfg; outfile = "out.nc")
```

For thermal / permafrost coupling, additionally pass `thermal = ThermalConfig()`,
plus `thermal_time`, `T_air`, `T_water` time series. See `thermal_seasonal_1yr.jl`
for a full example.

---

## Output format

`run_simulation!(...; outfile="run.nc")` writes a CF-1.10 compliant NetCDF:

| Dimension      | Meaning                          |
| -------------- | -------------------------------- |
| `x`            | Cross-shore distance (m)         |
| `time`         | Time (unlimited)                 |
| `fraction`     | Grain-size class (m)             |
| `layer`        | Bed layer index (1 = active top) |

**2D fields** `(x, time)`: `zb`, `zb_hard`, `hrms`, `wsetup`, `sigma`, `umean`,
`ustd`, `qbreak`, `q_total`, `pwet`, `hwd`. With thermal: `ALT`, `T_surface`.
**3D per-fraction**: `qbx`, `qsx`, `bed_mass`. **Multifraction-only diagnostics**:
`d50_surface`, `d50_bulk`.

Read back with [`NCDatasets.jl`](https://github.com/JuliaGeo/NCDatasets.jl), QGIS,
ArcGIS, ncview, or [`xarray`](https://xarray.dev/) in Python.

---

## Running the test suite

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

The suite covers the wave / hydro / sediment kernels, the `.infile` parser, the
NetCDF writer, the BMI wrapper, the provenance tracker, and the ERDC USACE
benchmark regressions.

---

## Compiling a standalone binary

For distribution to users without Julia, [`compile/`](compile/) contains a
`PackageCompiler.jl` build driver. From the repo root:

```bash
# macOS / Linux
./compile/build.sh

# Windows (PowerShell)
.\compile\build.ps1
```

Produces `compile/build/cshore-julia-<os>-<arch>/bin/cshore-julia[.exe]`. The
binary accepts a `.infile`, `.cshore` TOML, or directory containing an XBeach
`params.txt`:

```bash
./compile/build/cshore-julia-macos-aarch64/bin/cshore-julia path/to/run.cshore \
    --outdir ./out --interval 3600
```

PackageCompiler does **not** cross-compile — run the build natively on each
target OS. First build takes 20–60 minutes; subsequent builds are faster.

---

## Documentation

Methods write-ups (LaTeX, drop-in for a manuscript or supplement) under
[`docs/`](docs/):

- `thermal_model.tex` / `thermal_model_short.tex` — 1D permafrost / active-layer
  submodel
- `multifraction_short.tex` / `multifraction_simple.tex` — multi-fraction bed
  composition + per-fraction transport
- `hydro_waves_short.tex` — wave and hydrodynamic solvers
- `diffusion_snow_short.tex` — hillslope diffusion + snow cover

Each has a corresponding `.bib` file with citation stubs for inclusion in a
manuscript bibliography.

---

## Repository layout

```
src/                    # simulation core
├── CSHORE.jl           # top-level module
├── cli.jl              # julia_main entry point for the compiled binary
├── config.jl           # CshoreConfig + nested input structs
├── state.jl            # mutable runtime state
├── driver.jl           # run_simulation!, step_bc_window!
├── bmi.jl              # BMI v2.0 wrapper
├── physics/            # waves, hydro, wet/dry, vegetation, overtopping, ...
├── sediment/           # transport, Exner, multifraction composition
├── thermal/            # 1D permafrost / active-layer
├── q2d/                # quasi-2D transect-grid framework
└── io/                 # .infile / .cshore / NetCDF / XBeach readers + writer

ext/
├── CSHOREMakieExt.jl   # CairoMakie plotting (optional, weak-dep)
└── CSHOREDataExt.jl    # NDBC / NOAA fetching (optional, weak-dep)

qml_gui/                # QML.jl desktop GUI
compile/                # PackageCompiler build driver
docs/                   # methods write-ups (LaTeX)
examples/               # demo + benchmark scripts
test/                   # test suite + fixtures
```
