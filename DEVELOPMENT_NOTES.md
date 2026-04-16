# CSHORE.jl Development Notes

This document captures the current state of development (as of the `feature/phase2-physics` branch) and the roadmap for future work. It is the single source of truth for continuity across Claude sessions.

**Repository:** https://github.com/ncohn/CSHORE.jl (private)
**Active branch:** `feature/phase2-physics`
**Baseline branch:** `main` (thermal permafrost model only)

---

## Session 1 — Completed Work

### 1. Thermal / Permafrost Model (pre-existing on `main`)

The `main` branch has a well-developed 1D thermal permafrost submodel. In this session we refined it substantially:

#### 1.1 Surface BC improvements
- **Sharp waterline discontinuity fix** (`src/thermal/thermal.jl`): Blended surface temperature through the swash zone using the existing `state.pwet[j]` (wetting probability from `wetdry!`). Three zones: seaward of `jwd` = `T_water`; swash zone `jwd:jdry` = `pwet·T_water + (1-pwet)·T_air`; landward = sharp fallback.
- **Saturated moisture for submerged cells**: `moisture_eff=1.0` when submerged, `thconfig.moisture` when exposed, `pwet`-blended in between. Addresses the 2-3× latent heat difference between saturated and unsaturated soil.

#### 1.2 NbS thermal interventions
- **Thermosyphons** (`nbs_thermosyphon`): Passive heat extractors with Gaussian spatial influence kernel; one-way valve (only active when `T_surface < T[1]`). Typical params: `Q_peak=100 W/m²`, `spacing=3 m`, `radius=3 m`.
- **Sod/moss insulation** (`nbs_sod_insulation`): Surface thermal resistance `R = thickness/k_sod`.
- **Snow insulation** (`SnowConfig`): Degree-day accumulation/melt model with max depth cap; prescribed depth time series also supported; wave removal via `pwet` in swash zone.

#### 1.3 Column depth improvements
- **Variable column depth** via new `z_bottom` field on `ThermalConfig`. Previously all columns were `nz×dz` below the local surface — meant the -8°C BC was at +10 m elevation on a bluff but -15 m offshore. Now columns extend down to a common reference elevation, per-node `nz_node` computed automatically.

#### 1.4 New files / functions added
- `src/thermal/thermal.jl`: `probwd`, `update_snow!`, `_shift_column_up!` with `nz` parameter
- `src/presets.jl`: `nbs_thermosyphon`, `nbs_sod_insulation`, `seasonal_snow`
- `SnowConfig` struct, `snow_depth` field on `ThermalBoundaryTimeSeries`

### 2. Phase 2 Physics (this session, on `feature/phase2-physics`)

#### 2.1 Wave roller (IROLL=1)
Complete port of FORTRAN roller equation. Changes in `src/driver.jl` `transform_waves!`:
- Roller predictor (forward Euler) after energy flux predictor
- Roller corrector (trapezoidal/implicit) in iteration loop
- Roller Sxx contribution added at 3 points (predictor, corrector, final re-store)
- UMEAN modified by `(1 + C·RQ/(g·σ²))`
- Roller convergence check alongside sigma/h
- `src/sediment/transport.jl`: `rbeta·rq` replaces `dbsta` in suspended sediment stirring when `iroll=1` (in both `OriginalCshoreTransport` and oblique kernels)

#### 2.2 Wave-current interaction (IWCINT=1)
- `state.qwx` computed from `usigt × sigt × h` (undertow-based cross-shore flux) at j=1 and inside corrector loop
- Passed to `lwave!` via `qdisp` kwarg (kernel was already implemented)
- Energy flux correction `fe += wt·qwx/wd` activates automatically
- `min_depth_wcint` config field (default 0.10 m) prevents shallow-water artifacts

#### 2.3 Wind stress (IWIND=1)
- New scalar state fields `twxsta`, `twysta` (wind stress is uniform across profile, scalar sufficient)
- Computed each BC window: `τ_w/ρ_w/g = ρ_ratio · Cd · W10² / g`, projected onto x/y via angle
- Added to momentum equation in predictor, standard corrector, and IVEG=3 corrector branches
- `build_config` kwargs: `w10`, `wangle`, `windcd`
- `_interp_at` helper function added for point-in-time interpolation

#### 2.4 Longshore closure (IANGLE=1)
This was technically a bug fix — `vmean` was never computed and stayed at zero.
- `sxysta[jp1] = sigma² · fsy` tracked through predictor, corrector, and final re-store (with roller contribution)
- `gby = dSxy/dx / (fb2 · sigt²/g)` computed per node
- `vmean` computed via existing `longshore_vstgby()` function (pure function was already ported)
- Roller contribution to `qwy += rq · sin(θ)` accumulated in velocity moments loop

#### 2.5 Swash zone sediment transport (IOVER=1)
Biggest physics addition. Previously the swash zone was morphologically frozen.
- **`probwd()` function** in `src/physics/wetdry.jl`: swash probability-of-motion with exponential decay scaled by wetting probability (port of FORTRAN `PROBWD` lines 5945-5959)
- **Swash transport loop** in `src/sediment/transport.jl` `sedtra!` (~200 lines): `HDIP` dip-depth for ponding, `VBF`/`BLDS` calibration matching at jwd for transport continuity, hardbottom BRF limiting, SLPOT overtopping-driven onshore transport term
- **`tranwd!` blending** of transport arrays (pb, ps, vs, qbx, qsx, plus qby/qsy if iangle=1)
- **Exner face-flux domain extended** from `jr-1` to `jdry-1` when swash is active (`src/sediment/exner.jl`)

#### 2.6 Porous flow (IPERM=1)
- Full `porous_flow!` implementation (port of FORTRAN POFLOW lines 3872-3915): Forchheimer resistance for UPSTD, UPMEAN, QP, DPSTA with stability clipping on |UPMEAN/UPSTD| ≤ 0.5
- Called after `dbreak!` at j=1 and inside corrector loop in `src/driver.jl`
- DPSTA added to energy dissipation (predictor + corrector + IVEG=3 corrector)
- `PorousInput` struct has convenience constructor: `PorousInput(x, zp; porosity=0.4, stone_diameter=0.05)`
- Auto-config from `PorousInput` when `iperm=1`: `hardbottom_z` interpolated from `zpinp`, `isedav` auto-set to 1
- NbS presets: `nbs_gravel_revetment` (Dn50=20mm), `:cobble_revetment` (Dn50=50mm), `:rubble_mound` (Dn50=100mm) in `quick_run`
- Validation warnings for mismatched `iperm`/`porous` configurations
- Simple `build_config` kwargs: `porous_z`, `stone_diameter`, `porosity` (no need to construct `PorousInput` manually)

#### 2.7 Wave nonlinearity (IASYM=1, 2)
Two approaches for velocity skewness/asymmetry in phase-averaged framework:

**IASYM=1: Ruessink et al. (2012)** — Empirical Boltzmann sigmoid parameterization:
- `ursell_number(hrms, wn, h)` computes Ur = (3/8)·Hs·k/(kh)³
- `ruessink_skewness_asymmetry(ursell)` returns (Sk, As) with coefficients p1-p6 from Table 2 of the paper
- Widely used in XBeach/Delft3D

**IASYM=2: Stokes 2nd-order** — Zero-calibration physics-based alternative:
- `stokes2_skewness(wn, h, hrms)` computes u₂/u₁ = 0.75·a·k/sinh³(kh), capped at 0.5 for stability
- `Sk = <u³>/σ³ = (3/4)·r/((1+r²)/2)^(3/2)` analytically
- No empirical coefficients; consistent with phase-averaged framework

**Application:**
- Always stored as diagnostic fields: `state.ursell`, `state.skewness`, `state.asymmetry`
- Coupling to bedload gated by `options.iasym > 0`
- Additive bedload term in all three transport kernels: `qbx += bld·pb·gslope·ustd³ · (facSK·Sk + facAS·As)`
- Tuning: `facSK` (default 1.0), `facAS` (default 0.0) on `CshoreConfig`

### 3. NRC Lab Experiment Setup (`/Users/ncohn/Documents/Canada/NRC Lab/run_cshore_scenarios.jl`)

This is the user's primary validation use case — dynamic revetment laboratory experiments.
- Uses `PorousInput` with `xpinp`, `zpinp` matrices (porous bathymetry)
- Enabled features: `iprofl=1`, `ilab=1`, `iover=1`, `iperm=1`, `iasym=1` (Ruessink)
- Wave nonlinearity scaling: `facSK=1.0`, `facAS=0.0`
- Chained sequence of wave conditions per test series (MSA, MSB, GNNA, etc.)
- Output: NetCDF files per test step

---

## Key Files Modified

| File | Purpose | Major additions |
|------|---------|-----------------|
| `src/config.jl` | All config structs | `SnowConfig`, `PorousInput` conv ctor, `iasym`, `facSK`, `facAS`, `min_depth_wcint`, `z_bottom`, validation warnings |
| `src/state.jl` | Mutable state | `twxsta`, `twysta`, `ursell`, `skewness`, `asymmetry`, thermal intervention fields, `nz_node` |
| `src/driver.jl` | Main wave transform | Roller, WCI, wind, longshore closure, Ursell/Sk/As computation, POFLOW calls |
| `src/sediment/transport.jl` | Transport kernels | Swash loop (PROBWD, HDIP, VBF/BLDS, SLPOT), skewness bedload correction in 3 kernels |
| `src/sediment/exner.jl` | Morphology | Face-flux domain extension to jdry |
| `src/physics/waves.jl` | Wave physics | `ursell_number`, `ruessink_skewness_asymmetry`, `stokes2_skewness` |
| `src/physics/wetdry.jl` | Swash dynamics | `probwd` function |
| `src/physics/porous.jl` | Porous layer | Full POFLOW port (was stub) |
| `src/physics/hydro.jl` | Derived constants | Forchheimer coefficients for porous flow |
| `src/thermal/thermal.jl` | Permafrost | pwet blending, moisture_eff, snow, thermosyphon, sod, variable nz |
| `src/presets.jl` | NbS presets | `nbs_gravel_revetment`, thermal NbS, `seasonal_snow` |
| `src/io/input.jl` | build_config | `porous_z`, `stone_diameter`, wind BC, snow BC, facSK/facAS, auto-hardbottom from PorousInput |
| `src/CSHORE.jl` | Exports | All new preset functions |

---

## Comparison to FORTRAN CSHORE (feature completeness)

| Feature | FORTRAN flag | Julia status |
|---------|--------------|--------------|
| Linear wave transform | — | ✅ Complete |
| Snell refraction | IANGLE=1 | ✅ Complete |
| Wave breaking | — | ✅ Complete |
| Wave roller | IROLL=1 | ✅ Complete (this session) |
| Wave-current interaction | IWCINT=1 | ✅ Complete (this session) |
| Wind stress | IWIND=1 | ✅ Complete (this session) |
| Longshore momentum | IANGLE=1 | ✅ Complete (this session — fixed bug) |
| Porous layer | IPERM=1 | ✅ Complete (this session) |
| Vegetation | IVEG=1,2,3 | ✅ Complete (IDISS=1 for IVEG=3 only) |
| Swash/overtopping | IOVER=1 | ✅ Complete hydrodynamics + sediment (this session) |
| Hardbottom | ISEDAV=±1 | ✅ Complete |
| Wave nonlinearity | — | ✅ Added Ruessink + Stokes (this session) |
| Multi-fraction sediment | — | ✅ NEW in Julia (not in FORTRAN) |
| Thermal/permafrost | — | ✅ NEW in Julia |
| Snow insulation | — | ✅ NEW in Julia |
| Tidal gradient | ITIDE=1 | ❌ Not ported |
| Wave transmission | IWTRAN=1 | ❌ Stub only |
| Ponded water | IPOND=1 | ❌ Not ported |
| Infiltration | INFILT=1 | ❌ Not ported |
| Alongshore gradient | IQYDY=1 | ❌ Not ported |
| Dike erosion | IPROFL=2 | ❌ Not ported (explicitly out of scope) |
| Clay resistance | ICLAY=1 | ❌ Not ported |
| Wire mesh | ISEDAV=2 | ❌ Not ported |
| Weibull wave stats | IWEIBULL=1 | ❌ Not ported |
| Measured spectrum | IDISS=3 | ❌ Not ported |

---

## Future Development Roadmap

### High-impact, low-effort (recommended next)

1. **Vegetation uprooting** — `src/physics/vegetation.jl`
   - Adjust `vegh[j]` downward when bed erodes below `vegrd[j]` (root depth)
   - ~15 lines in the morphology loop (call after `exner_step!`)
   - Enables realistic dune grass response to storms

2. **Surf similarity parameter (SRFSP)** — `src/physics/waves.jl`
   - Standalone function computing SSP from deep-water Hrms and bed slope at runup
   - Already partially used by `wetdry!`; needs cleanup
   - Improves runup statistics output

3. **Tidal gradient (ITIDE=1)** — `src/driver.jl`
   - Cross-shore tidal flux QTIDE + longshore DETADY gradient
   - Important for inlets/estuaries
   - Probably 50-100 lines

### Medium effort

4. **Wave transmission (IWTRAN=1)** — `src/physics/overtopping.jl`
   - Stub exists; port FORTRAN WTRANS subroutine
   - Needed for breakwaters and sea walls
   - Wet zone landward of structure

5. **Infiltration (INFILT=1)** — `src/physics/wetdry.jl`
   - Add QP computation in swash zone (from porous flow)
   - Subtract from QWX in swash transport
   - `WPM` (maximum seepage velocity) already computed in `compute_derived_constants!`
   - Interacts with IPERM=1 for gravel beaches

6. **Alongshore gradient coupling (IQYDY=1)** — `src/sediment/exner.jl`
   - Multi-line coupling for 2DH effects
   - Requires IANGLE=1 + multi-line support (`iline > 1`)

7. **Nonlinear wave statistics (FINDHV2HTOMEME)** — `src/physics/waves.jl`
   - Port the 12-range piecewise polynomial for bispectral H²/H ratio
   - Only used by FORTRAN for vegetation, not sediment
   - Low priority unless doing IVEG=3 with high accuracy

### Specialized / harder

8. **Ponded water (IPOND=1)** — Ridge-runnel morphology
9. **Dike grass erosion (IPROFL=2)** — Entire EROSON subroutine (~600 lines)
10. **Clay erosion (ICLAY=1)** — Within EROSON
11. **Wire mesh (ISEDAV=2)** — Specialized structure
12. **Weibull/measured spectra** — Alternative wave statistics

### Julia-specific improvements (not in FORTRAN)

13. **Multi-year thermal simulations** — Currently tested to 1 year; thermosyphon effects compound over years
14. **2D thermal slab** — Lateral heat diffusion between columns (currently 1D at each x-node)
15. **Improved thermal properties** — Saturated vs unsaturated `k`, `C` (currently only moisture differs)
16. **Calibration framework** — Systematic skill scoring against NRC lab experiments, automated parameter tuning
17. **More NbS presets** — Oyster reefs, marsh sills, living shorelines
18. **Documentation website** — Docs.jl site with physics descriptions, examples, API reference

---

## Architecture Notes (for continuity)

### Module structure
```
CSHORE.jl (main module)
├── config.jl         — All immutable configuration structs + validation
├── state.jl          — Mutable simulation state (mirrors FORTRAN COMMON blocks)
├── driver.jl         — Main solver (transform_waves!, step_bc_window!)
├── physics/
│   ├── utilities.jl  — SMOOTH, INTGRL, erfcc, interp1
│   ├── waves.jl      — LWAVE, DBREAK, dispersion, Ruessink, Stokes
│   ├── hydro.jl      — PARAM (compute_derived_constants!), bed slope
│   ├── wetdry.jl     — WETDRY, TRANWD, PROBWD, GBWD, GDWD
│   ├── porous.jl     — POFLOW
│   ├── vegetation.jl — DVEG, PHASEAVEFV
│   ├── overtopping.jl — QORATE
│   └── diffusion.jl  — Hillslope diffusion (Julia-only)
├── sediment/
│   ├── fractions.jl     — Per-fraction fall velocity, Shields, hiding
│   ├── composition.jl   — Multi-fraction bed mass tracking
│   ├── transport.jl     — SEDTRA kernels (OriginalCshore, SVR, MPM, SizeAdaptive)
│   └── exner.jl         — CHANGE (bed update)
├── thermal/
│   └── thermal.jl    — Permafrost 1D heat eq (Julia-only)
├── io/
│   ├── input.jl      — .infile parser + build_config
│   ├── output.jl     — FORTRAN ASCII stubs (unused)
│   └── netcdf.jl     — NetcdfWriter (primary output)
├── bmi.jl            — Basic Model Interface wrapper
├── presets.jl        — NbS, profile, sediment, wave, thermal presets + quick_run
├── plotting.jl       — CairoMakie visualization helpers
└── data.jl           — NDBC/NOAA data fetching (optional)
```

### Key state patterns
- `state.X[j]` for scalar fields (nn,) 
- `state.X[j, l]` for per-line fields (nn, nl)
- `state.X[j, k]` for per-fraction fields (nn, nf)
- `state.bed_mass[j, layer, k]` — 3D mass tracking
- `state.thermal.X[j]` — per-node thermal fields
- `state.thermal.T[iz, j]` — per-node thermal columns

### Flow of control
1. `build_config(...)` — validated CshoreConfig
2. `initialize_state(cfg)` — allocate CshoreState
3. `apply_initial_bathymetry!(state, cfg)` — populate zb, zb_hard
4. `compute_derived_constants!(state, cfg)` — derived scalars, porous constants
5. `compute_bed_slope!(state, cfg, l)` — initial bslope
6. Optional: `state.thermal = initialize_thermal_state(cfg.thermal, state)`
7. Loop: `step_bc_window!(state, cfg, itime)` — one BC window per call
   - Inside: thermal → snow → wind → for each line: `_run_line_step!`
   - Inside line step: multiple wave sub-steps with `transform_waves!`, `sedtra!`, `exner_step!`

### Commit style
Commits on `feature/phase2-physics` follow a standard format:
```
<short description>

<detailed description>

Co-Authored-By: Claude Opus 4.6 (1M context) <noreply@anthropic.com>
```

---

## User Context

- User: Nick Cohn (ncohn@github), coastal geomorphologist
- Primary use case: Arctic/permafrost coastal erosion modeling + NRC Lab dynamic revetment validation
- Working directory: `/Users/ncohn/Documents/GitHub/CSHORE.jl`
- NRC lab experiments: `/Users/ncohn/Documents/Canada/NRC Lab/`
- Julia environment: `/Users/ncohn/Documents/GitHub/CSHORE.jl/examples/` (has CairoMakie, NCDatasets for testing/plotting)

### Key preferences observed
- Prefers incremental, well-tested additions over large refactors
- Values physical validity over FORTRAN parity in edge cases
- Wants visible test results (plots) after each feature
- Has been pushing frequently to preserve work
- Favors simple APIs — pushed for convenience constructors and presets
- Questions calibration-heavy parameterizations — introduced Stokes alternative specifically to reduce empirical tuning

---

## Immediate Next Steps (if session continues)

1. Continue monitoring NRC lab calibration results with `iasym=1` enabled
2. Consider adding vegetation uprooting (easy win, ~15 lines)
3. Consider implementing infiltration (INFILT=1) — natural complement to IPERM=1 for gravel beaches
4. Consider improving validation feedback in `build_config` (more warnings, less silent behavior)
