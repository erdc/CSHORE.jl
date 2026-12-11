# CSHORE.jl benchmarks

```
benchmarks/
├── analytical/      # closed-form solutions (no data needed)
├── erdc_usace/      # ERDC testbed cases against FORTRAN CSHORE_USACE
├── lab/             # measured laboratory cases and the lab skill gate
├── xbeach/          # XBeach-format cases
├── template.cshore  # a .cshore file listing every section
└── output/          # figures and NetCDF written by the scripts (not tracked)
```

The scripts use the environment in `examples/` (CairoMakie): `julia --project=examples <script>`.

## Analytical

Each script writes a comparison figure to `output/`.

| script | checks | expected |
|---|---|---|
| 01_linear_shoaling | linear shoaling (LWAVE) | Hrms follows `H·(c0/c)^(1/2)` without breaking |
| 02_snell_refraction | wave angle | `sin(θ)/c` constant through shoaling |
| 03_longshore_current | Longuet-Higgins (1970) | longshore current peaks at the break point |
| 04_dean_equilibrium | morphological stability | an `h = Ax^(2/3)` profile stays put under steady waves |
| 05_undertow_balance | mass conservation | the mean cross-shore flow balances the Stokes drift |
| 06_imposed_longshore | imposed longshore current at the offshore boundary | the boundary current equals the imposed value |
| 07_wci_alongshore | wave–current interaction with the longshore current | compares no interaction, cross-shore Doppler only, and both projections |

## ERDC testbed (`erdc_usace/`)

Eight cases of the ERDC/USACE distribution bundle against the shipped cshore.f results. In `cases/`, each
case `<slug>` has `<slug>.infile` (the cshore.f input) and `<slug>_ref_OSETUP.txt`, `_ref_OBPROF.txt`,
`_ref_OXVELO.txt`: the last time step of cshore.f's OSETUP (x, SWL + setup, h, σ = Hrms/√8), OBPROF (x, zb)
and OXVELO (x, umean, ustd).

| slug | case | ILAB | IPROFL |
|---|---|---|---|
| `agate_sep`, `agate_oct` | Agate Beach, OR, September and October 2013 storms | 0 | 1 |
| `frf_runup_2`, `frf_runup_3` | FRF BathyDuck run-up events | 1 | 0 |
| `frf_morpho_070`, `frf_morpho_071` | FRF general morphology runs | 0 | 1 |
| `gee` | GEE laboratory flume | 1 | 1 |
| `lstf` | LSTF laboratory basin | 1 | 1 |

`agate_*`, `frf_runup_*` and `lstf` also have a `.cshore` version (`<slug>.cshore`, `<slug>_bathy.csv`,
`<slug>_waves.csv`) made by `infile_to_cshore.jl`; regenerate them rather than editing them.

```bash
julia --project=. examples/benchmarks/erdc_usace/run_benchmarks.jl      # RMS table
julia --project=examples examples/benchmarks/erdc_usace/plot_benchmarks.jl   # output/erdc_comparison.png
julia --project=. examples/benchmarks/erdc_usace/infile_to_cshore.jl    # rebuild the .cshore versions
```

The test suite runs the same comparison (Hrms within 0.05 m, bed change within 0.10 m, undertow within
0.15 m/s).

## Lab cases and the skill gate (`lab/`)

Measured cases from the USACE testbed bundle (not in this repository; set `CSHORE_TESTBED`), scored by
Brier skill against the measured final profile and against the shipped cshore.f results. Run the gate
before changing any default; it fails if a score drops below its floor in `gate.toml`.

| case | data | scored |
|---|---|---|
| Supertank P5a, P6a | `sb_dat.mat` | final-profile skill, RMS |
| Dette (dune erosion) | `sb_dat.mat` | final-profile skill, RMS |
| GEE flume | `profile.mat`, 45 surveys over 36 h | final and mean skill |
| LSTF basin | `lstf_data.mat` | Hrms and longshore-current RMS |

```bash
CSHORE_TESTBED=/path/to/usace_distribute_bundle/testbed examples/benchmarks/lab/gate.sh
```

`run_case.jl <infile> <outprefix> <mode>` runs one case (`cshore_f`, `extended`, or the variants listed
in the script); `score_lab.py` scores a folder of runs. `run_xb.jl` runs the XBeach-format cases below as
behaviour checks (waves reach the dune, mass closes, step convergence); they have no measured outcome here.

## XBeach-format cases (`xbeach/`)

`data/` holds XBeach run folders read with `read_xbeach_params`: Boers 1C, GWK98 F1, DUROS 7000308, and
LIP 11D Delta Flume test 1C (Roelvink & Reniers 1995, from the XBeach skillbed), in which moderate waves
move a bar onshore. `run_xbeach_benchmarks.jl` runs the first three; `lip_11d_test_1c.jl` runs LIP 11D
and reports a bar-migration metric. Outputs go to `output/`.

- Roelvink, J.A. & Reniers, A.J.H.M. (1995). *LIP 11D Delta Flume experiments: a dataset for profile model
  validation*. Delft Hydraulics report H2130.
