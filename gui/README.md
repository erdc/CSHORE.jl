# CSHORE.jl Quick-Run GUI

A small cross-platform GUI for running simple CSHORE.jl simulations from a
compiled `cshore-julia` binary. Built for non-technical users who want to
dial in a few wave / sediment parameters and hit "run" without editing
TOML files by hand.

## Requirements

- The `cshore-julia` binary built from this repo's `compile/` step.
- **Python 3.8+** with **tkinter** (bundled with the official Python
  installer on Windows, macOS, and most Linux distros). No `pip install`
  step needed — the GUI uses only the standard library.

## How to launch

Double-click the launcher for your platform:

| Platform | File             | Notes                                       |
| -------- | ---------------- | ------------------------------------------- |
| Windows  | `run_gui.bat`    | Falls back to `py -3` then `python`.        |
| macOS    | `run_gui.command`| Right-click → Open the first time (Gatekeeper). |
| Linux    | `run_gui.sh`     | Run from a terminal or your file manager.   |

You can also invoke the script directly:

```
python3 cshore_gui.py
```

## Where to put the `cshore-julia` binary

The GUI auto-detects the binary in any sibling directory named
`cshore-julia-<os>-<arch>/bin/`. The recommended layout is:

```
<your folder>/
├── gui/                     ← contains cshore_gui.py + the launchers
└── cshore-julia-windows-x86_64/
    ├── bin/
    │   └── cshore-julia.exe
    ├── lib/
    └── share/
```

If your binary is somewhere else, click "Browse…" next to the
`cshore-julia binary` field in the GUI and point at it.

## What the GUI does on each run

For each "Run simulation" press the GUI:

1. Creates a per-case work directory under the chosen output directory,
   tagged with a timestamp.
2. Writes a bathymetry CSV (`bathy.csv`) — either generated from the
   selected preset (planar beach / beach + dune) or copied from your
   custom CSV.
3. Writes a constant-forcing wave CSV (`waves.csv`) from the Hrms / Tp /
   SWL / duration values.
4. Writes a `.cshore` TOML config that points at the two CSVs.
5. Invokes `cshore-julia <config.cshore> --outdir <workdir>
   --outfile <case>.nc --interval <auto>` and streams stdout/stderr into
   the status pane.

Output is a CF-compliant NetCDF file. Open it in any NetCDF-aware tool
(QGIS, ArcGIS, ncview, xarray, etc.).

## Windows-only alternative

There's also a PowerShell + WinForms version (`cshore_gui.ps1`) for
Windows users who prefer not to install Python. Same UI, same workflow.
Launch via `powershell -ExecutionPolicy Bypass -File cshore_gui.ps1`.

## Julia-native alternative — Pluto notebook

For developers who already have Julia and want the tightest possible
loop with the model code (no exe, no CSV staging), `cshore_pluto.jl` is
a reactive Pluto notebook that calls `build_config` + `run_simulation!`
directly and shows results inline with CairoMakie. Slider changes
re-trigger the simulation and re-plot.

```bash
# From the repo root, with the main project active:
julia --project=. -e 'using Pkg; Pkg.add(["Pluto", "PlutoUI", "CairoMakie"]); using Pluto; Pluto.run()'
```

Then open `gui/cshore_pluto.jl` in the Pluto browser tab. This path is
**not** for the lay user — it requires a working Julia install and the
full CSHORE.jl package — but it's the most direct way to drive the
solver from a UI.
