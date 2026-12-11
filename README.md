# CSHORE.jl
Cross-shore wave, hydrodynamic, sediment-transport and morphology model that
serves as a port and extension of USACE's CSHORE ([erdc/cshore](https://github.com/erdc/cshore))
model. New capabilities include multifraction transport processes, thermal dynamics for
Arctic cases, and experimental aeolian transport features. 

As the CSHORE.jl code is in active development, the current iteration
should be used for evaluation and testing purposes.


---

## Installing Julia and CSHORE.jl

First download Julia 1.10 or newer. With
[juliaup](https://github.com/JuliaLang/juliaup):

```bash
curl -fsSL https://install.julialang.org | sh
```

Then, from a clone or an unzipped copy of this directory from GitHub:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

The first time this is run it downloads and precompiles the dependencies.

---

## Programmatically Setting Up and Running the Model

The model requires and  **initial profile**, **forcing**, and the **bed** conditions.
Other variables have default values that are used if not provided.

To set up CSHORE.jl, a script can be written in Julia that utilizes the "configure"
and "run_simulation" commands to execute a model following the following template.

Additional examples of model I/O are provided in the "examples" folder on the 
GitHub repo.

```julia
using CSHORE
x = collect(0.0:1.0:300.0);  z = @. -6.0 + 0.03x            # planar 1:33 beach, x landward from offshore
t = collect(0.0:3600.0:24 * 3600.0);  n = length(t)         # 24 hourly forcing windows
cfg = configure(
    initial = InitialConditions(x = x, z = z, dx = 1.0, hardbottom_z = -9.0),
    forcing = Forcing(time = t, hrms = fill(1.2, n), tp = fill(8.0, n), swl = zeros(n)),
    bed     = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3)))
st = run_simulation!(cfg, Output(outfile = "run.nc", interval_s = 3600.0))
```

`st.zb[1:st.jmax[1], 1]` is the final bed elevation; `run.nc` is a netcdf output file that holds the time series and grid information.


Backwards compatability with the original fortran CSHORE model is ensured by using 
flag `mode = :cshore_f` in the configure setup. This is set as the model default.

Alternatively `mode = :extended` enables new experimental capabilities related
to multifraction transport, Arctic processes, and aeolian dynamic. 


```julia
cfg = configure(initial = …, forcing = …, bed = …)                       # cshore.f numerics and setup chosen
cfg = configure(initial = …, forcing = …, bed = …, mode = :extended)     # extended model
```


### Alternative Model Setup/Run Configurations

Rather than programmatically configuring the model within Julia, a  `.cshore` file
 is an external ASCII file format that can set up all initial conditions and 
 boundary conditions for the model. The Julia code reads the `.cshore` file and the
 related csv's referenced by the file (where appropriate) to configure a model setup
 automatically.
 
This `.cshore` file format looks like the folliwing:

```toml
[grid]
dx = 1.0
[bathymetry]
hardbottom_z = -9.0
file = "bathy.csv"           # columns x, z
friction = 0.015
[boundary]
bc_file = "waves.csv"        # columns time, hrms, tp, swl   (wang, wset optional)
[sediment]
d50 = 0.0003
```

To run the model within Julia, the following would then be called:

```julia
cfg = read_config("case.cshore")      # also accepts a FORTRAN infile or an XBeach directory
run_simulation!(cfg, Output(outfile = "run.nc"))
```

Note that the model can also ingest cshore.f `.infile` using the `read_infile("run.infile")` 
command or `read_xbeach_params(dir)` to read XBeach-formatted directories to also automatically 
configure cases for CSHORE.jl. 

---

## Configure Options
In the `configure(...)` julia command, the following keynames enable certain processes
to be added and modified to change model configuration:


| keyword | sub-variables/keynames | required for simulation? |
|---|---|---|
| `initial` | profile `x`, `z`, grid, erosion floor, bed composition, initial temperatures | yes |
| `forcing` | time, `hrms`, `tp`, `swl` (+ angle, tide, current, wind, thermal series) | yes |
| `bed` | friction, sediment, transport formula, slope failure/creep, boundaries | yes |
| `hydro` | breaking, roller, oblique waves, wave–current interaction, nonlinearity | |
| `thermal` | permafrost / active-layer model | |
| `vegetation` | drag and cover | |
| `aeolian` | wind transport and aeolian deposition | |
| `groundwater` | infiltration, ponding, aquifer | |
| `structures` | dikes, porous layers, walls, crests | |
| `numerics` | bed-change caps, sub-step limits, smoothing passes, thermal grid, mass-budget check | |
| `solver` | solver details
| `output` | output details



---

## Output

`run.nc` is CF-1.10 netcdf file output that is readable via many programs including
NCDatasets.jl, xarray, ncview, matlab, or QGIS. It holds the following information and variables

| dimension | definition |
|---|---|
| `x` | cross-shore distance (m) |
| `time` | model time (s) |
| `fraction` | grain-size class |
| `layer` | bed layer (1 = surface) |

2-D `(x, time)`: `zb`, `zb_hard`, `hrms`, `wsetup`, `sigma`, `umean`, `ustd`,
`qbreak`, `q_total`, runup series; with thermal `ALT`, `T_surface`.
3-D per fraction: `qbx`, `qsx`, `bed_mass`, `d50_surface`, `d50_bulk`.


---

## Repository layout

```
src/
├── api/configure.jl            # configure model setup
├── config_categories.jl        # defined the twelve category structs
├── config.jl                   # validation
├── state.jl, driver.jl         # runtime state; run_simulation!, step_bc_window!
├── hydrodynamics/              # waves, breaking, swash dynamics, overtopping
├── sediment/                   # transport, Exne equationr, bed composition
├── thermal/                    # permafrost heat equation, thaw–erosion coupling
├── aeolian/, vegetation/, groundwater/
├── io/                         # .cshore, .infile, XBeach readers; netcdf writers
├── utils/                      # diagnostics
├── presets/                    # profile / forcing / sediment / NHI helpers, quick_run
├── bmi.jl, ensemble.jl, q2d/   # BMI coupling, ensembles, multi-transect approaches
examples/                       # example scripts and testbed databases
test/                           # testing codes
```
