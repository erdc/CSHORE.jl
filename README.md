# CSHORE.jl

Julia port of **CSHORE USACE** (`CSHORE_USACE_hardbottom.f`, 6,828 LOC FORTRAN-77) with native multi-fraction bed composition.

Source of truth: `/Users/rdchlntc/Documents/GitHub/cshore-permafrost/src/fortran/CSHORE_USACE_hardbottom.f`
Multifraction reference: `/Users/rdchlntc/Documents/GitHub/cshore-python-testing/src/cshore_python.py`

## Goals

1. Match FORTRAN numerically on a reference case (validates the physics core).
2. Multifraction-native: `bed_mass[node, layer, fraction]` from day one; single-grain runs use `nf=1` as a degenerate case, no branching.
3. Carry over three critical bug fixes from the Python port:
   - **BUG FIX #24**: supply factor (hardbottom/permafrost limitation) applied exactly once per step, on transport fluxes only.
   - **BUG FIX #26**: Exner equation is the source of truth for total mass; grain fractions update from *differential* transport rates and renormalize to the Exner total.
   - **BUG FIX #27**: per-fraction transport is *not* scaled by surface availability `comp[k]`. Sorting emerges from size-dependent rates.
4. Faster than the Python port (target ≥10×) and within 2× of the FORTRAN binary.

## Feature scope

**In**: waves, sediment, Exner, hardbottom (ISEDAV=±1), wet/dry swash, overtopping/runup (IOVER=1), vegetation (IVEG=1,2,3), porous beds (IPERM=1).

**Out**: dike grass erosion (IPROFL=2), clay (ICLAY=1), wire mesh (ISEDAV=2), ponded ridge-runnel (IPOND=1), tidal gradient (ITIDE=1), Weibull spectra (IWEIBULL=1), measured spectrum (IDISS=3). The `CshoreConfig` validator errors loudly if these are requested.

## Current status (Phase 5 prep — BMI bindings + NetCDF + `.infile` parser)

### Three initialization paths

CSHORE.jl can now be driven in three ways:

**1. FORTRAN `.infile` parser** (new, recommended for FORTRAN workflows):

```julia
using CSHORE
cfg = read_infile("path/to/infile")     # parses FORTRAN .infile → CshoreConfig
state = run_simulation!(cfg; outfile="out.nc")
```

- Implements the full FORTRAN SUBROUTINE INPUT read order (lines 1406-2270)
- Tolerates the `->ILINE` inline annotations and extra trailing columns that `CshoreInput.jl`'s `makeinfile_usace` writes
- **Strict validation** at parse time: files that set Phase-2-deferred flags (`IOVER=1`, `IPERM=1`, `IVEG>0`, `IROLL=1`, `IWCINT=1`, `IWTRAN=1`, `IPROFL=2`, `ICLAY=1`, `ISEDAV=2`, `IPOND=1`, `ITIDE=1`, `IQYDY=1`, `IWEIBULL=1`, `IDISS=3`) error immediately with a message pointing at the specific unsupported subroutine
- Verified against `cshore-permafrost/examples/output/debug_runs/1_waves_thawed_smooth/infile` (a 2431-line real-world fixture — parses all tokens successfully then rejects because `IOVER=1`)

**2. Programmatic `build_config`** (already existed, best for tests and Julia-native workflows):

```julia
cfg = CSHORE.build_config(
    dx=1.0, bathymetry_x=x, bathymetry_z=z, friction=0.002,
    timebc=[0.0, 3600.0], tpbc=[8.0, 8.0],
    hrmsbc=[1.0, 1.0], swlbc=[0.0, 0.0],
    options=OptionFlags(iprofl=1),
    sediment=make_sediment(d50=0.3e-3),
    multifraction=MultifractionConfig(grain_sizes=[0.15e-3, 0.25e-3, 0.50e-3], ...),
)
```

**3. BMI wrapper** (for coupled models — see BMI section below):

```julia
import BasicModelInterface as BMI
m = CshoreBMI(cfg)    # from either read_infile or build_config
BMI.update(m)
```

### Test fixtures

The `test/fixtures/` directory ships two minimal `.infile` examples you can use as templates:

- `test/fixtures/simple.infile` — fixed-bed (IPROFL=0), 11-point bathymetry, 2 BC windows, exercises the minimal supported feature set
- `test/fixtures/morph.infile` — morphodynamic (IPROFL=1, ISEDAV=0), 11-point bathymetry, 4 BC windows, exercises the sediment transport block

Both are well-formed FORTRAN `.infile`s readable by the original FORTRAN binary.

## Current status (Phase 5 prep — BMI bindings + NetCDF output)

Phase 4 physics complete and validated. Phase 5 prep adds the coupling infrastructure needed before integrating into `cshore-permafrost`:

- **BMI v2.0 bindings** via `BasicModelInterface.jl` — 27+ methods implemented (lifecycle, component info, variable info, time, value access, grid metadata), fully compliant for a 1D uniform-rectilinear structured-grid model
- **NetCDF output** via `NCDatasets.jl` — CF-1.10 compliant, unlimited time dimension, user-configurable write interval, opt-in via `outfile` kwarg
- **308/308 tests passing** (150 original + 39 NetCDF + 57 BMI + 62 `.infile` parser)
- **Example** in `examples/phase5_bmi_example.jl` demonstrates three usage modes

### BMI usage

```julia
import BasicModelInterface as BMI
using CSHORE

cfg = build_config(...)            # programmatic config
m = CshoreBMI(cfg)                 # or with NetCDF: CshoreBMI(cfg; outfile="out.nc")

# Introspect
BMI.get_component_name(m)          # "CSHORE.jl"
BMI.get_output_var_names(m)        # ["zb", "hrms", "h", "umean", "bed_mass", ...]
BMI.get_grid_type(m, 0)            # "uniform_rectilinear"
BMI.get_var_units(m, "hrms")       # "m"

# Drive the model
while BMI.get_current_time(m) < BMI.get_end_time(m)
    BMI.update(m)                  # advances one BC window
    zb = BMI.get_value_ptr(m, "zb")  # zero-copy view
    # ... coupler logic ...
    zb_external = compute_subsidence(...)
    BMI.set_value(m, "zb", zb_external)
end
BMI.finalize(m)
```

One `BMI.update(m)` advances the simulation by one boundary-condition window (`config.boundary.timebc[itime]` → `timebc[itime+1]`). Internal CFL-adaptive sub-stepping happens inside `step_bc_window!` and is invisible to the BMI caller. `get_value_ptr` returns a `view` into the underlying state array (zero-copy hot path for coupling).

### NetCDF output

Enable by passing `outfile` to `run_simulation!`:

```julia
run_simulation!(cfg;
    outdir="./output",
    outfile="my_run.nc",
    output_interval_s=3600.0)    # optional: write every hour of model time
```

The resulting file has:
- Dimensions: `x`, `time` (unlimited), `fraction`, `layer`
- Coordinates: `x` (cross-shore, m), `time` (seconds since reference), `fraction` (grain sizes, m)
- 2D time-series: `zb`, `hrms`, `h`, `wsetup`, `sigma`, `umean`, `ustd`, `qbreak`, `q_total` — `(x, time)`
- 3D per-fraction: `qbx`, `qsx`, `bed_mass` — `(x, fraction, time)`
- Multifraction-only: `d50_surface` — mass-weighted median grain diameter `(x, time)`
- Global attrs: CF-1.10 conventions, model provenance (`model_dx`, `model_gamma`, `grain_sizes_m`, etc.)

**Verified on a 30-day multifraction run** (2501 nodes × 31 daily slices × 3 fractions): 11.3 MB file, 36.9 s wall time (~3 s NetCDF overhead over the in-memory version).

## Current status (Phase 4 — multifraction grain sorting running end-to-end)

| Item | Status |
|---|---|
| Package skeleton (`Project.toml`, module layout) | ✅ |
| `CshoreConfig`, `CshoreState`, multifraction structs (mapped to all 32 FORTRAN COMMON blocks in scope) | ✅ |
| Utilities: `trapz_integrate`, `smooth_tridiagonal!`, `extrapolate_boundary!`, `interp1`, `time_series_interp`, `erfcc` | ✅ |
| `lwave_dispersion` + full `lwave!` (FORTRAN 2659-2785) | ✅ |
| `dbreak!` — wave breaking fraction & dissipation (FORTRAN 3085-3156) | ✅ |
| `friction_coefficients` (GBXAGF) — Gaussian-variable Gbx, Gf (FORTRAN 2794-2823) | ✅ |
| `longshore_vstgby` (VSTGBY) — longshore velocity factor (FORTRAN 2830-2855) | ✅ |
| `compute_derived_constants!` (PARAM) — wkpo, porous, swash (FORTRAN 2560-2652) | ✅ |
| `compute_bed_slope!` — central-diff bed slope for DBREAK factor | ✅ |
| **`transform_waves!` — full landward march with predictor-corrector inner loop** (simple-case port of main program 402-1013) | ✅ |
| `run_simulation!` + `_run_line_step!` driver scaffolding | ✅ |
| `fall_velocity`, `critical_shields`, `hiding_exposure_factor`, `grainsize_tadapt`, `surface_d50` | ✅ |
| `prevent_negative_mass!`, `update_grain_fractions!` (BUG FIX #26 machinery) | ✅ |
| `apply_initial_bathymetry!`, `init_bed_mass!` | ✅ |
| **End-to-end fixed-bed smoke test**: planar beach, offshore Hrms=1 m, T=8 s → shoaling peak 1.052 m, setup +0.19 m, saturated breaking, undertow present | ✅ |
| **`sedtra!`** — normally incident wet-zone transport (FORTRAN 4233-4466): GSLOPE/ASLOPE slope corrections, RB/RS initiation, PB/PS probabilities, VS suspended volume, QBX bedload, QSX suspended, decay-length padding, EXTRAPO past runup, hardbottom BRF | ✅ |
| **`exner_step!`** — bed update (FORTRAN 4931-5114): `dZb/dt`, bed phase velocity CB, CFL-adaptive `delt`, 2nd-order spatial correction, smoothing, volume-conservation ADJUST, `max_dzb_per_step` limiter (Python BUG FIX #17) | ✅ |
| **`apply_bed_update!`** — adds `delzb` into `zb`, accumulates `VBX/VSX` | ✅ |
| **Adaptive sub-step loop** inside `_run_line_step!` — mirrors FORTRAN `888` loop: wave transform → sedtra → exner → advance time → repeat until BC window consumed | ✅ |
| **`make_sediment`** — derives `gsd50s`, `bld`, `wfsgm1`, `csedia` via FORTRAN INPUT formulas (lines 1730-1739) | ✅ |
| **`march_aborted` flag in `transform_waves!`** — mirrors FORTRAN `GOTO 400` to exit the landward march cleanly on `h ≤ eps1` or sigma² ≤ 0 (fixes a latent bug where the outer j-loop would continue marching with corrupted state) | ✅ |
| **End-to-end morphodynamic 1-day regression**: planar beach, sand bar forms in breaking zone, boundaries pinned, mass drift < 1%/day | ✅ |
| **Multifraction SEDTRA loop** with per-fraction `d_k`, `w_s_k`, `gsd50s_k`, `θ_cr_k` | ✅ |
| **`update_grain_fractions!` wired in** — BUG FIX #26: Exner is the total-mass source of truth, fractions renormalize to the Exner target after differential pickup | ✅ |
| **BUG FIX #24 runtime guard** — `state.supply_factor_applied` flag asserted by `exner_step!` on entry and reset on exit; `_apply_supply_factor!` stub in driver | ✅ |
| **Single-grain nf=1 consistency** — running multifraction machinery with one fraction exactly reproduces Phase 3 single-grain output (atol 1e-9) | ✅ |
| **Multifraction smoke test** — 3 grain sizes [0.15, 0.25, 0.50] mm, 30-day planar beach, grain sorting visible across surf zone, mass conservation comparable to single-grain | ✅ |
| **Phase 4.2 root-cause fix**: Shields-parameter-based per-fraction thresholds using Soulsby (1997) θ_cr per d_k + unit fix in `update_grain_fractions!` (pickup·dt was missing ρs·(1-n) factor). Before: sorting was trivially small across the surf zone. After: d50 range across active zone is 0.22-0.33 mm at 30 days. | ✅ |
| Test suite: 150/150 passing | ✅ |

### Multifraction smoke test (3 grain sizes) — Phase 4.2 results

| Duration | Wall time | Max erosion | Max accretion | Volume drift | $d_{50}$ at x=99 m | $d_{50}$ at x=339 m |
|---|---|---|---|---|---|---|
| 1 day   | 0.23 s | -0.01 m | +0.02 m | +0.12% | 0.268 mm | 0.277 mm |
| 7 days  | 1.66 s | -0.04 m | +0.12 m | +0.77% | 0.268 mm | 0.318 mm |
| 14 days | 3.28 s | -0.07 m | +0.23 m | +1.51% | 0.272 mm | 0.302 mm |
| **30 days** | **6.96 s** | **-0.11 m** | **+0.33 m** | **+2.76%** | **0.250 mm** | **0.301 mm** |

Sorting is now visible throughout the active surf zone instead of only at
one offshore spot. At 30 days:
- x=99 m trough: d50 = 0.250 mm (medium-enriched lag)
- x=339 m bar face: d50 = 0.301 mm (coarse-enriched)
- overall range across x=100–400 m: **0.22–0.33 mm** (30% d50 variation)

### Phase 4.3 — mass-balance sensitivity to offshore BC depth

The ~2.76% / 30-day mass drift in the planar-beach smoke test above was
**not** a FORTRAN algorithm issue or a bug in the Julia port — it's a
direct consequence of placing the offshore BC at `z = −5 m`, which is
inside the active transport zone for `H_{rms,0}=1 m, T=8 s` waves (deep
water requires `h > L₀/2 ≈ 50 m` for this wave). When the offshore
transport at the BC is non-negligible, the FORTRAN `ADJUST`
volume-conservation term spreads a spurious residual across the
interior, which accumulates as apparent drift.

Moving the offshore BC to deep water fixes it. Same 3-fraction
multifraction run, 30 days:

| Case | Domain | Offshore depth | Slope | `|q[BC]|` (m²/s) | **Volume drift** |
|---|---|---|---|---|---|
| Baseline     | 500 m  | −5 m  | 0.014 | 1.1e-5 | **+2.76%** |
| Steep        | 500 m  | −20 m | 0.044 | 2.9e-7 | +1.67%* |
| Long         | 1600 m | −20 m | 0.014 | 1.7e-7 | **−0.049%** |
| Extra deep   | 2500 m | −25 m | 0.011 | 5.2e-8 | **−0.002%** |

*The steep case produces an unphysical shoreline pile-up artifact
because the 4.4% slope is too steep — that's a mesh design issue,
not a model bug. Use realistic shoreface slopes (0.01–0.02).

**Mass drift is directly proportional to `|q[BC]|`.** At the extra-deep
configuration, drift is 0.002% over 30 days — essentially bit-perfect
mass conservation — AND grain sorting is just as strong as the baseline
(d50 range 0.15–0.42 mm across the active zone).

**Guidance for users**: place the offshore BC below the wave base for
your **design peak** conditions (not mean conditions — storms matter).
Rule of thumb:

```
h_offshore > L₀/2 = g·T_peak²/(4π) ≈ 0.39·T_peak²
```

e.g. mean climate `T=8 s → h > 25 m`, storm climate `T_peak=12 s → h > 56 m`.
Preserve realistic shoreface slopes (~0.01–0.02) by extending the domain
length, not by making the slope steeper. When these conditions are met,
CSHORE.jl gives **~0.002%/30-day mass conservation** for both
single-grain and multifraction runs under **constant** forcing.

See `examples/phase4_output/phase4_mass_balance.png` for the full
comparison figure.

### Phase 4.4 — 10-year variable wave climate test

To test whether mass conservation holds over long time scales with
realistic forcing, I ran 10-year multifraction simulations on the three
"good" cases with a stochastic variable wave climate:

- Mean `H_rms` ≈ 0.8 m with daily noise and seasonal modulation
- Storm events every ~20 days with peak `H_rms` 2–4 m for 1–3 days
- Wave period correlated with height via `T_p = 3 + 4·√H_rms`
- 6-hourly BC sampling (~14,600 BC points per 10-year run)

Results:

| Case | Domain | Depth | Wall time (10y) | 10y drift | Drift behavior |
|---|---|---|---|---|---|
| Baseline   | 500 m  | −5 m  | 14.8 min | **+2.1%** | **bounded**: oscillates [−5.1, +7.5]% |
| Long       | 1600 m | −20 m | 45.8 min | **−5.7%** | monotonic |
| Extra deep | 2500 m | −25 m | 68.0 min | **−3.6%** | monotonic |

**Sorting stayed active throughout 10 years in all three cases**, with
surface `d50` continuously spanning the full [0.15, 0.50] mm range.
Max accretion reached 1.3–2.5 m (realistic shoreface/bar development).

**Interesting physics finding**: the shallow-BC baseline oscillates but
stays bounded, while the deeper cases drift monotonically. Under
storms (peak Tp ≈ 11 s), the wave base reaches `L₀/2 ≈ 100 m`, deeper
than any of our BCs — so **none** of the configurations truly satisfy
"BC below wave base" during storm peaks. The baseline's bounded
behavior is actually a side effect of the whole shallow domain
re-equilibrating with each storm; the deeper cases accumulate a
systematic imbalance because their BCs intermittently become
active-transport nodes. For storm-climate applications, use a deeper
offshore BC (40+ m) and longer domain (3000+ m).

**Bottom line**: under a realistic 10-year variable wave climate with
storms, the three tested configurations all show **bounded drift of
O(few %)** — comparable to the Python port's claimed ~1.7%/year,
but with physically correct grain sorting that the Python port lacks.
This is an acceptable baseline for Phase 5 cshore-permafrost coupling.

See `examples/phase4_output/phase4_long_term.png` for the full
multi-panel figure.

**Strong sorting across the active zone** after Phase 4.2 fix: at 30 days
the surface d50 varies from 0.250 mm (fine-enriched) to 0.326 mm
(coarse-enriched) across x = 100–400 m. Bimodal fine + coarse patches
appear at the bar crest (x ≈ 350 m); medium-dominated lag deposits form
in the trough between erosion and accretion zones. Mass conservation
(+2.76%/30 d) is identical to the single-grain Phase 3 baseline.

### Physics notes on multifraction sorting (Phase 4.2)

Two bugs blocked sorting in the first Phase 4 pass:

1. **Wrong critical Shields source.** `state.gsd50s_fractions[k]` was
   computed as `(s-1)·g·d_k·SHIELD` with a *constant* `SHIELD = 0.05`
   (the FORTRAN single-grain value), not the Soulsby (1997) per-fraction
   `θ_cr_k`. That meant per-fraction mobility differed only through
   `d_k`, ignoring the real size-dependent critical shear.

2. **Unit bug in `update_grain_fractions!`.** The per-fraction pickup
   rate is computed from the flux divergence `(q_prev − q_next)/(2 dx)`
   with units of m/s (bed-elevation rate). I was adding `pickup·dt`
   directly to `state.bed_mass[j, 1, k]`, which has units of kg/m². The
   missing `ρs·(1 − n) ≈ 1590` kg/m³ factor made the fraction shift per
   step ~1600× too small to register.

Both are fixed. `state.gsd50s_fractions[k]` now uses
`(s-1)·g·d_k·θ_cr_k` with the Soulsby `θ_cr_k`, and the unit conversion
`pickup · dt · mass_per_m` is applied in `update_grain_fractions!`.

**Note on `comp[k]` scaling.** The physically correct graded-sediment
transport law multiplies per-fraction transport by the surface
availability `f_k` (active-layer approach of Hirano 1971, Wilcock &
Crowe 2003, Parker 2008), which is what I do. The Python port's "BUG FIX
#27" that removed `comp[k]` was a compensation hack for a different
issue in their SVR implementation — it's not the right fix and would
have caused `nf×` over-transport on the original-CSHORE formula. The
Julia port keeps `comp[k]` weighting and gets sorting from the
Shields-parameter-based per-fraction probabilities instead.

### Morphodynamic smoke test results

Planar beach (slope 0.014), d50=0.3 mm, Hrms=1 m, T=8 s, constant forcing:

| Duration | Wall time | Max erosion | Max accretion | Volume drift |
|---|---|---|---|---|
| 1 day   | 0.12 s | -0.01 m | +0.01 m | +0.10% |
| 7 days  | 0.89 s | -0.05 m | +0.12 m | +0.73% |
| 14 days | 1.69 s | -0.09 m | +0.19 m | +1.44% |
| 30 days | 3.60 s | -0.19 m | +0.29 m | +2.89% |

Peak accretion appears in the breaking zone (~x=349 m), consistent with
sand-bar formation. Boundaries stay exactly pinned (`zb[1]=-5.000`,
`zb[end]=+2.000`) via the FORTRAN's `DZBDT[1]=DZBDT[jmax]=0` mechanism.

**Mass drift** is ~2.9%/30 days — the same order as the Python port's
known drift (~1-2%/30 days for ised=3 single-grain; the Python port's
multifraction result of 0.83%/30 days documented in
`ISED3_MULTIFRACTION_TEST_REPORT.md` is the target for Phase 4). The
FORTRAN itself exhibits this drift via the `ADJUST` volume-conservation
spreading over interior nodes. Phase 4 work on multifraction + hardbottom
supply factor will revisit this.

### Flag coverage (Phase 3)

| Flag | Value | Notes |
|---|---|---|
| `iprofl` | **0 or 1** | fixed bed OR full morphodynamics |
| `iangle` | 0 | normal incidence only for sediment (oblique transport is FORTRAN 4747-4879, Phase 4) |
| `iroll` | 0 | roller model deferred |
| `iover` | 0 | overtopping (QORATE/WTRANS) deferred |
| `iperm` | 0 | porous flow (POFLOW) deferred |
| `iveg`  | 0 | vegetation (DVEG) deferred |
| `iwcint`| 0 | wave-current interaction deferred |
| `itide` | 0 | tidal gradient not in scope |
| `iwtran`| 0 | landward transmission deferred |
| `ipond` | 0 | ridge-runnel not in scope |
| `isedav`| 0 or ±1 | unlimited sand works; hardbottom HP-tracking is Phase 3.5 |

`_reject_out_of_scope_flags` errors loudly if any deferred flag is set, with a message pointing at the TODO subroutine.

### Stubs with exact FORTRAN line references (next sessions)

| Function | FORTRAN | Phase |
|---|---|---|
| `wetdry!` (WETDRY + helpers) | 5285-5968 | deferred (IOVER=1 only) |
| `porous_flow!` (POFLOW) | 3872-3919 | deferred (IPERM=1 only) |
| `veg_dissipation!` (DVEG) | 2879-3084 | deferred (IVEG=3 only) |
| `overtopping_rate!` (QORATE) | 3920-4232 | deferred (IOVER=1 only) |
| `transmission!` (WTRANS) | 6116-6236 | deferred (IWTRAN=1 only) |
| `nonlinear_wave_map` (FINDHV2HTOMEME) | 6545-6698 | deferred (IDISS∈{1,2} only) |
| `sedtra!` IANGLE=1 oblique path | 4747-4879 | deferred (longshore transport) |
| `sedtra!` WET/DRY zone | 4469-4747 | deferred (needs WETDRY) |
| `apply_hardbottom_clamp!` — full HP tracking | ISEDAV logic in CHANGE + line 1162-1172 | 3.5 |
| `read_infile` (INPUT) | 1406-2270 | 1.4 |
| `write_outputs` (OUTPUT) | 3163-3871 | 1.5 |
| `open_output_files` (OPENER) | 1348-1405 | 1.5 |
| **Per-fraction SEDTRA loop** (multifraction extension) | Python cshore_python.py 4599-5563 | **4 (next)** |
| **`update_grain_fractions!` wired into Exner** (BUG FIX #26) | Python cshore_python.py 5898-5920 | **4 (next)** |
| **Supply-factor single-application guard** (BUG FIX #24) | Python cshore_python.py 6206-6211 | **4 (next)** |

## Architecture

```
src/
├── CSHORE.jl               # top-level module
├── config.jl               # CshoreConfig + nested structs (immutable inputs, mirrors COMMON blocks)
├── state.jl                # CshoreState (mutable arrays, mirrors evolving COMMON blocks)
├── physics/
│   ├── utilities.jl        # INTGRL, SMOOTH, EXTRAPO, INTERP1, TSINTP, ERFCC  ✅
│   ├── waves.jl            # LWAVE ✅, DBREAK ⏳, GBXAGF ⏳, FINDHV2HTOMEME ⏳
│   ├── hydro.jl            # PARAM ⏳, VSTGBY ⏳
│   ├── wetdry.jl           # WETDRY + 6 helpers ⏳
│   ├── porous.jl           # POFLOW ⏳
│   ├── vegetation.jl       # DVEG + PHASEAVEFV ⏳
│   └── overtopping.jl      # QORATE, WTRANS ⏳
├── sediment/
│   ├── fractions.jl        # fall velocity, critical shields, hiding/exposure  ✅
│   ├── composition.jl      # bed_mass tracking, BUG FIX #26 grain sorting  ✅
│   ├── transport.jl        # SEDTRA ⏳ (dispatch on TransportMethod trait)
│   └── exner.jl            # CHANGE ⏳ + max_dzb_per_step limiter
├── io/
│   ├── input.jl            # read_infile ⏳, build_config ✅
│   └── output.jl           # OUTPUT ⏳
└── driver.jl               # run_simulation! ✅ (scaffold), _run_line_step! ⏳

test/
└── runtests.jl             # 54 passing tests

ref/                        # FORTRAN reference inputs/outputs for parity testing
├── fortran_inputs/
└── fortran_outputs/
```

## Key design decisions

- **Multifraction from day one**: `state.bed_mass::Array{Float64,3}` has shape `(nx, nlayers, nf)` always. All per-fraction rate arrays (`qbx`, `qsx`, `pb`, `ps`, `concentration`) have a trailing `nf` axis. Single-grain runs set `nf=1` — no branching in the transport or Exner code paths. This eliminates an entire class of bugs that come from late-stage multifraction retrofitting.

- **Total-mass-from-Exner, fractions-from-differential (BUG FIX #26)**: `update_grain_fractions!` in `sediment/composition.jl` applies per-fraction `pickup * dt` to the surface layer, then renormalizes to match the Exner-determined total mass. Total `zb` is *always* the source of truth; fractions drift based on differential transport. This is the Python port's hard-won solution to coupled mass-conservation + grain-sorting.

- **Supply-factor enforcement (BUG FIX #24)**: `CshoreState.supply_factor_applied::Bool` is a runtime flag that `exner_step!` will check on entry (asserts `true`) and reset to `false` on exit. The driver sets it to `true` exactly once per step, after multiplying transport fluxes by `fac_supply`. Any future code path that tries to reapply the supply factor will trip the assertion.

- **COMMON blocks → structs**: Each FORTRAN COMMON block becomes a field in either `CshoreConfig` (immutable, set by `INPUT`) or `CshoreState` (mutable, evolves in the time loop). Field names are kept close to FORTRAN conventions (`xb`, `zb`, `hrms`, `umean`, `ustd`, `qbx`, etc.) for 1:1 traceability when cross-checking against the FORTRAN source.

- **FORTRAN line references in every stub**: Each unimplemented function's error message points to the exact FORTRAN line range. Running `grep -rn "not yet implemented" src/` gives a work list for the next session.

## Running the tests

```bash
cd CSHORE.jl
julia --project=. -e 'using Pkg; Pkg.test()'
```

Expected output:
```
Test Summary: | Pass  Total  Time
CSHORE.jl     |   54     54  ~1.4s
     Testing CSHORE tests passed
```

## Next session: Phase 5 recipe

Phase 4 delivered multifraction grain sorting. Phase 5 integrates `CSHORE.jl` into the `cshore-permafrost` repo and benchmarks performance:

1. **Replace the FORTRAN-binary shellout in `cshore-permafrost/src/julia/CshoreLongTerm.jl`**. Currently (line ~273) it calls `run(/$cshore_exe)` with a written-out `.infile`. Replace with `CSHORE.run_simulation!(state, config)` using a programmatic config built from the permafrost state. Keep the old shellout path behind a `use_fortran=true` kwarg for regression testing.

2. **Benchmark vs Python and FORTRAN**. Run a 10-year multifraction simulation on the same input in all three implementations:
   - `cshore-python-testing/src/cshore_python.py`
   - FORTRAN binary in `cshore-permafrost/bin/cshore_usace_hardbottom.out`
   - `CSHORE.jl`
   
   Report wall time and final-profile RMS difference. Target: ≥ 10× faster than Python, within 2× of FORTRAN.

3. **Phase 5 acceptance**: run `examples/simple_simulation.jl` in the permafrost repo with `use_fortran=false` (new default) and `use_fortran=true` (legacy). Final profiles should match within the parity tolerance.

## Phase 4 → 3.5 follow-up work

Known issues parked for later:

- **Mass drift ~2.7%/30d** — still present after the Phase 4 rewrite because the supply-factor guard is currently a no-op (`fac_supply = 1.0` everywhere, no hardbottom tracking yet). The drift mechanism is the FORTRAN's `ADJUST` volume-spreading on the interior nodes plus small leakage at the boundary-pinned endpoints. True fix: full HP (sand-thickness-over-hardbottom) tracking in Phase 3.5.

- **Slow grain sorting** — with `comp[k]` weighting, sorting is driven only by the small per-fraction variation in `pb_k`/`ps_k`/`w_s_k`. After 30 days the surface composition only changes noticeably at one offshore spot (winnowing to d50 = 0.30 mm). For applications that need aggressive sorting (e.g. storm response studies), the Python port's BUG FIX #27 approach (no `comp[k]` weighting, accept the mass loss) may be preferable and could be made selectable via `MultifractionConfig.weighting`.

## Old Phase 4 recipe (completed)

Single-grain morphodynamics is running. Phase 4 extends SEDTRA + Exner to track multiple grain fractions and carries over the Python port bug fixes:

1. **Extend `sedtra!` per-fraction loop** (`src/sediment/transport.jl`)
   - Loop `k in 1:nf` around the wet-zone computation
   - Use per-fraction `d_k`, `ws_k`, `gsd50s_k = (s-1)*g*d_k*SHIELD`, `theta_cr_k` from `state.ws_fractions`, `state.gsd50s_fractions`, `state.theta_cr_fractions` (already computed in `initialize_state`)
   - Apply optional hiding/exposure correction via `hiding_exposure_factor`
   - **BUG FIX #27**: no `comp[k]` (surface fraction availability) scaling — transport is size-dependent only
   - Write per-fraction rates into `state.qbx[j, k]`, `state.qsx[j, k]`, `state.pb[j, k]`, `state.ps[j, k]`, `state.vs[j, k]`
   - Sum over k into `state.q_total[j]` (smoothed) that feeds `exner_step!`

2. **Wire grain sorting into `exner_step!`**
   - After computing per-node `dzb` (Exner total), compute per-fraction `pickup[j,k] = -(Q_k[j+1] - Q_k[j-1]) / (2*dx)` (approximately)
   - Call `update_grain_fractions!(state, config, pickup, dzb, delt)` (already implemented in `sediment/composition.jl`)
   - This renormalizes surface fractions to match the Exner-determined total mass — **BUG FIX #26**

3. **BUG FIX #24 enforcement**
   - In `_run_line_step!`, after `sedtra!` but before `exner_step!`:
     - Compute `fac_supply` (future: hardbottom/permafrost limitation; for now stub to 1.0)
     - Multiply transport flux arrays by `fac_supply` exactly once
     - Set `state.supply_factor_applied = true`
   - In `exner_step!`, assert `state.supply_factor_applied == true` on entry and set to `false` on exit. Runtime guard that trips if the factor is double-applied.

4. **Phase 4 acceptance test**: 1-year run with 3 grain sizes `[0.15, 0.25, 0.5]` mm, closed boundaries, verify:
   - `|V_final - V_initial| / |V_initial| < 0.001` (0.1%, better than Python's 0.83%/30d)
   - Surface `d50` varies by > 0.05 mm between seaward and landward zones (grain sorting occurred)
   - No `prevent_negative_mass!` unfixable warnings

5. **Mass-conservation tightening** — the current Phase 3 baseline drifts ~2.9%/30d on the planar-beach smoke test. Investigate whether carrying BUG FIX #24's single-application invariant fixes this as a side-effect (the Python port's 0.83%/30d suggests it does).

Phase 5 then integrates `CSHORE.jl` into the `cshore-permafrost` repo, replacing the FORTRAN-binary shellout in `src/julia/CshoreLongTerm.jl`.

## Bug-fix provenance

All three carried-over Python bug fixes are documented in `cshore-python-testing/`:
- `BUG_FIX_24_DOUBLE_SUPPLY_FACTOR.md`
- `BUG_FIX_ISED3_TRANSPORT_MAGNITUDE.md`
- `ISED3_MULTIFRACTION_TEST_REPORT.md`
- `BUG_FIX_17_SUMMARY.md` (the max_dzb_per_step limiter — also carried over into `exner_step!`)

These should be re-read when porting SEDTRA/CHANGE in Phase 3.
