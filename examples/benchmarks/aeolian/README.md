# Aeolian benchmark suite

This directory contains 17 self-contained benchmarks that exercise the
`IAEOLIAN=1` wind-driven sediment transport module of CSHORE.jl. Each
script runs end-to-end (no fixtures, no harness), prints a diagnostic
table to stdout, and saves a figure to `examples/benchmarks/output/`.

## Quick reference

| #  | Script                              | What it tests                                  | Runtime |
| -- | ----------------------------------- | ---------------------------------------------- | ------- |
| 01 | `01_dry_beach_buildup.jl`           | basic dune-toe accretion + bypass              | ~15 s   |
| 02 | `02_veg_deposition_center.jl`       | DRT VegDepositionCenter offset (1:1 shift)     | ~15 s   |
| 03 | `03_deposition_shape.jl`            | exp / triangular / right_tri / gaussian        | ~20 s   |
| 04 | `04_multifraction_armouring.jl`     | sand+gravel surface coarsening over 24 hr      | ~15 s   |
| 05 | `05_moisture_drying.jl`             | dry_time decay clock after storm wetting       | 17 s    |
| 06 | `06_vegetation_density.jl`          | Heaviside vs continuous Raupach capture        | 17 s    |
| 07 | `07_wind_shear_topography.jl`       | Kroy convolution + lee separation mask         | 19 s    |
| 08 | `08_dune_growth_20yr.jl`            | 20-yr Rayleigh-wind dune buildup, asymptote    | 120 s   |
| 09 | `09_dune_growth_widebeach_lowwind`  | half-wind episodic stair-step growth           | 111 s   |
| 10 | `10_shear_smoothing_aeolis.jl`      | DUNA Kroy vs AEOLIS Kroy + Gaussian smoothing  | 27 s    |
| 11 | `11_hardbottom.jl`                  | revetment / permafrost erosion floor           | 86 s    |
| 12 | `12_threshold_extras.jl`            | sheltering (Raupach) + bedslope (Dyer)         | 20 s    |
| 13 | `13_vegetation_dynamics.jl`         | burial → loss → regrowth feedback              | 64 s    |
| 14 | `14_arctic_composite.jl`            | full feature stack hero benchmark              | 27 s    |
| 15 | `15_thermal_coupled_arctic.jl`      | seasonal thaw cycle gating aeolian erosion     | 33 s    |
| 16 | `16_performance_scan.jl`            | μs/cell-step across feature combos × N         | 43 s    |
| 17 | `17_grid_convergence.jl`            | numerical accuracy at dx ∈ {0.5, 1, 2} m       | 131 s   |

Measured wall times on a 2024 MacBook (single-core Julia 1.12). About **13 minutes** to run the whole suite end-to-end. Each benchmark includes Julia compile-time on first launch (~10 s), so these are dominated by JIT for the short ones. Add `--sysimage` for production runs.

## Reading order

If you want a fast tour:
- Start with **01** (basic concepts) → **02** (offset) → **03** (shapes) — these
  introduce the per-cell saturated-flux Exner march, the deposition-zone deposit, and
  the four kernel shapes.
- **04** introduces multifraction; **05** introduces the moisture clock; **06**
  introduces the density-based vegetation capture.
- **07** is the wind-shear-over-topography solver; **10** compares two
  formulations and shows the smoothing.
- **08** + **09** show what a long-term dune-building run looks like under
  contrasting wind regimes (high vs low).
- **11** + **12** + **13** are the three "Phase 3" feature additions.
- **14** + **15** are the integration showcases.
- **16** + **17** are performance and accuracy diagnostics — read these
  *after* you've decided to use the module in anger.

## Scope and limitations

The aeolian module is **dry-beach-only**: it operates above CSHORE's runup line
(`state.jdry` when `IOVER=1`, else `state.jswl`). Wave-driven processes evolve
the bed independently below the runup line. There is currently **no two-way
wave-aeolian coupling** — i.e. wave overwash exposing wet sand for fresh
aeolian transport is a planned Phase 4 item. As a consequence, **aeolian-only
runs with offshore winds produce unphysical sand piles in the swash zone**
(no wave action to redistribute the deposit); benchmark 14 documents this and
restricts to onshore winds to sidestep the gap.

The module passes the full physical suite of mass-balance, multifraction
armouring, hardbottom, vegetation-density, threshold-modifier, and
thermal-coupling tests. For typical engineering use cases (dx = 1 m, 1–10 yr
duration, single or multifraction sand) the model is well-behaved.

## Numerical accuracy

Benchmark 17 establishes the convergence behavior. Aeolian magnitudes are
moderately dx-sensitive: at dx = 1 m relative to a dx = 0.5 m reference, you
get ~10% under-estimate on dune crest/volume and ~26% under-estimate on
peak erosion. The root cause is the saturated-flux Exner step

    q' = q + (q_cap − q) · (1 − exp(−dx / L_sat))

which is inherently dx-dependent at finite dx with `L_sat` fixed in physical
units (default 5 m).

**Recommendation**: For magnitudes you'll quote in a paper or report, keep
`dx ≤ L_sat / 5` (i.e. dx ≤ 1 m for default settings). For relative engineering
comparisons across scenarios, dx = 2 m is acceptable — the morphology is
qualitatively right, just the numbers are systematically under-estimated.

## Performance

Benchmark 16 establishes per-cell cost. At dx = 1 m, the aeolian kernel adds
on the order of **70 μs per cell-step** to the wave-march LWAVE solver
baseline. So a 1-yr daily-cadence simulation at N = 200 cells is ~5 s total;
a 5-yr at N = 400 is ~80 s; a decadal-scale run at N = 1000 is feasible in
single-digit minutes. The kernel scales O(N²) due to the Hilbert-transform
convolution in the wind-shear sub-module; an FFT-based replacement is
contemplated when high-resolution decadal runs become routine.

## Forcing inputs

Every benchmark uses synthetic forcing:
- **Wind speed**: typically Rayleigh-distributed with seasonal modulation
  (windier in winter, sigma σ ≈ 5–6 m/s for "typical" coastal). Some use
  constant winds for clean diagnostic comparison.
- **Wind direction**: typically biased onshore with optional offshore-wind
  fraction. Some benchmarks restrict to 100% onshore to sidestep the
  wave-aeolian gap.
- **Temperatures**: only benchmark 15 uses thermal forcing — a synthetic
  Arctic seasonal cycle (mean −8 °C, amplitude 20 °C).

No real measured forcing is included in the suite. Adapting any benchmark to
real measured data is straightforward — replace the synthesized `u10_series`,
`wangle_series`, and (optionally) `T_air_series` with the time series of
interest.

## Running

From the repo root:

    julia --project=examples examples/benchmarks/aeolian/<script>.jl

All scripts use `Pkg.activate(joinpath(@__DIR__, "..", "..", ".."))` so they
work standalone from any directory.

## Reproducibility

Random seeds are pinned (`Random.seed!(20251102)` etc.) so re-running gives
identical numbers. Mass-balance closure is reported numerically in every
script — looking for `loss_landward = 0.000` etc. confirms no sand is leaking
across the domain boundaries unexpectedly.
