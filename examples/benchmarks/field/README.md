# Field-Scale Benchmarks

Storm and seasonal morphodynamic tests using bathymetry, wave and
water-level time series from published field campaigns. These are
harder tests than the analytical and flume cases — field conditions
include wave groups, tides, directional spread, and 3-D effects that a
1-D cross-shore model cannot fully capture — but they exercise the
full forcing chain and confirm that CSHORE.jl produces plausible
morphological response at real scales.

## Tests

### `duros_design_storm.jl` — Dutch normative-storm dune erosion

Transect 7000308 from the XBeach DUROS+ skillbed, driven by the Dutch
coastal-safety design storm (P_f = 1e-5): Hm0 = 10.4 m, Tp = 17.0 s,
SWL = +4.78 m NAP, D50 = 0.229 mm, 5 hr peak conditions. Produces
classic dune-face retreat (several m vertical scarp, ~50 m horizontal
retreat at the +10 m NAP contour) with storm-terrace deposition
seaward of the scarp.

**Data provenance:** `../xbeach/data/DUROS_7000308/` from
<https://svn.oss.deltares.nl/repos/xbeach/skillbed/input/DUROS/transect7000308/>

### `oysterville_bar_welding.jl` — Intertidal sandbar welding (Oysterville WA)

Reproduces the summer bar-welding dynamic documented during the SEDEX2
field experiment (Cohn & Ruggiero 2017; Cohn et al. 2018 GRL).
Idealised 4-bar dissipative profile (2 subtidal + 2 intertidal bars)
with D50 = 0.20 mm, forced by 7 days of Pacific-NW summer swell
(Hm0 ≈ 1.4 m, Tp ≈ 10 s) and a mixed semidiurnal tide (range ~2.6 m).
With IASYM=1 (Ruessink skewness) enabled, intertidal bars degrade and
sediment accumulates on the foreshore — the classic "beach growth
driven by intertidal sandbar welding" pattern. Diagnostics include
intertidal-zone volume loss, foreshore accretion, and bar centroid
tracking.

**Data provenance:** Synthetic profile calibrated to match cross-section
geometry reported in Cohn & Ruggiero (2017). Actual SEDEX2 bathymetry
is not bundled; this benchmark is a process-correctness check, not a
direct point-to-point replay of a field survey.

### `frf_duck_hindcast.jl` — Multi-year FRF Duck NC hindcast (yFRF≈960)

A multi-year **survey-to-survey hindcast** along the alongshore line
yFRF ≈ 960 m at the USACE Field Research Facility (Duck NC), driven
entirely by observations pulled lazily from the public ERDC THREDDS
server (<https://chldata.erdc.dren.mil/thredds/>).

For each pair of consecutive cross-shore beach surveys at y ≈ 960 m, the
driver builds a CSHORE forcing window from the:

- **8m-array directional wave gauge**  → Hs, Tp, mean direction
- **NOAA Duck Pier tide gauge**          → still water level (m NAVD88)
- **FRF derived wind product**            → 10-m wind speed and direction

runs CSHORE forward from survey N's bathymetry, then compares the modelled
profile at the time of survey N+1 against the actual survey N+1. The bed
is then anchored back to the observed survey N+1 before the next segment,
so per-segment skill is not contaminated by accumulated drift from prior
segments.

**Windows** (set via `WINDOW=…` env var; default `sandyduck`):

| Window      | Range                        | Notes |
|-------------|------------------------------|-------|
| `sandyduck` | 1996-09 → 2002-12 (~6.3 yr)  | Pre-major-nourishment baseline; rich SandyDuck-era literature |
| `dunex`     | 2019-01 → 2021-12 (~3 yr)    | Modern instrumentation. **Caveat:** Town-of-Duck nourishment 2017 — verify the fill did not extend to the FRF property at y=960 |
| `dunex2020` | 2020-04 → 2021-01 (~10 mo)   | Sub-window where sig940-300 currents are available |
| `test`      | 1996-08 → 1996-12            | 4-survey smoke test |

**Modes** (`MODE=reset|continuous`, default `reset`):

* `reset` — survey-to-survey re-initialisation. Each segment starts from the
  observed bathymetry of survey N, runs forward to survey N+1's date,
  RMSE/BSS computed at the endpoint, then bed is anchored to the observed
  survey N+1 before the next segment. Per-segment skill not contaminated
  by accumulated drift.

* `continuous` — single uninterrupted run. Bathymetry initialised from
  survey 1, all forcing concatenated to window end, snapshots taken at
  every later survey date and compared to obs WITHOUT resetting state.
  Output dir is suffixed `_continuous`. Much more demanding skill test —
  shows accumulated drift over the full window horizon.

**Optional alongshore-current forcing** (`USE_CURRENTS=true|false`,
default `false`; pair with `CURRENT_STATION=sig940-300|sig940-400|...`):

When enabled, depth-averaged alongshore V from the chosen FRF Signature
ADCP is rotated into FRF coordinates (+y = alongshore-north), resampled
onto the segment time grid, and passed to CSHORE via `ICURRENT=1` +
`CurrentInput`. The model then back-solves the alongshore surface
gradient that produces the observed V, tightening the longshore-momentum
balance and therefore the longshore sediment-transport calculation.

**Coverage caveat:** `sig940-300` (the only currents station overlapping any
of these windows) starts mid-2020 — `USE_CURRENTS=true` is therefore only
meaningful for `dunex` (partial) or `dunex2020` (full overlap). On
`sandyduck` the fetcher warns and falls back to ICURRENT=0.

**Data provenance:** Raw NetCDFs are downloaded once into
`data/frf_duck/raw/` (gitignored, ~1–5 GB); digested per-window forcing
CSVs are cached under `data/frf_duck/digest/`. The survey transect
aggregation (`surveyTransects.ncml`) is streamed via OPeNDAP, then
filtered to `|yFRF − 960| ≤ 10 m` and grouped by `surveyNumber`.

**Sediment setup — 6-class multifraction with cross-shore D50 trend:**

Six log-spaced grain-size classes (φ = 1.0, 1.5, 2.0, 2.5, 3.0, 3.5
→ D = 0.500, 0.354, 0.250, 0.177, 0.125, 0.088 mm) with a per-node
initial composition built from a log-normal grain-size PDF
(σ_φ = 0.5, well-sorted) centred on the elevation-dependent target D50:

| Elevation                    | Target D50 |
|------------------------------|------------|
| ≤ −8 m NAVD88 (8m-array)     | 0.15 mm    |
| ≈ +1 m (upper beach / berm)  | 0.35 mm    |
| ≥ +5 m (dune)                | 0.30 mm    |

Linear interpolation in elevation between break-points. The prescribed
distribution is dumped to `grain_distribution_seg1.csv` for inspection.
Tweak via `GRAIN_CLASSES_MM`, `D50_BREAKPOINTS`, `SIGMA_PHI` in the driver.

**What to look for:**

- **Per-segment RMSE** (`skill_summary.csv`): bed-level RMSE between model
  and survey N+1, ~0.2–0.5 m is typical for sandy-bar systems
- **BSS vs. persistence**: positive ⇒ model beats "do nothing"
- **Intermediate profiles**: `intermediate_profiles.nc` stores observed
  start, observed end, and modelled end of every segment

**Important caveats:**

- The 8m-array and tide gauge sit a few km offshore of y=960; small
  alongshore variability is unaccounted for in 1-D
- Wind is collected but not yet routed into an aeolian transport module
  by default — flip `IWIND` / `aeolian` in the driver if you want it
- Bathymetry seaward of the survey extent (~xFRF > 400 m) is linearly
  extrapolated to z = −8 m using the offshore-most 30 m slope of the
  survey; this is approximate and will affect the offshore boundary
- Surveys at exactly y=960 are rare; the driver pools shots within
  ±10 m and de-duplicates onto 0.5 m bins via median z. Document the
  effective alongshore footprint when reporting results.

**References:**

- Birkemeier, W.A. et al. (1985). *A user's guide to CRAB.* CERC.
- Long, C.E. & Oltman-Shay, J.M. (1991). *Directional characteristics
  of waves in shallow water.* CERC TR-91-1.
- Plant, N.G. & Holman, R.A. (1996). *Intertidal beach profile
  estimation using video images.* Marine Geology 140, 1–24.
- ERDC FRF data: <https://chldata.erdc.dren.mil/thredds/>

### `egmond_1998_storm.jl` — Egmond aan Zee, Oct 1998

A ~37-hour storm event with sustained onshore waves of Hm0 up to
~5.2 m and storm surge raising SWL from roughly -0.5 m to +2.1 m.
The event is widely used for cross-shore model intercomparison
(Ruessink 2001; van Rijn 2003; XBeach skillbed).

**Forcing (XBeach skillbed Egmond / T_0):**
- Initial bathymetry: 354-node variable-resolution profile, -18 m to
  +22 m (backshore dune), interpolated linearly to uniform dx = 2 m
  (811 nodes)
- Wave forcing: 39 hourly JONSWAP records (Hm0, Tp, mean direction,
  γ, s) from `jonswap.txt`
- Water level: 2-minute tide time series from `tide.txt`

**Physics enabled:** Ruessink asymmetry (IASYM=1), roller (IROLL=1),
overtopping/swash (IOVER=1), directional waves (IANGLE auto-enabled
when mean direction ≠ shore-normal).

**What to look for:**
- Erosion in the mid surf zone with a deposition lobe just shoreward
  (classic "bar building" under storm waves)
- Dune-region volume loss during the peak surge hours
- Hrms snapshots that show wave breaking inshore as the storm peaks

**Important caveat:** The XBeach skillbed provides the initial profile
and forcing but NOT the observed post-storm profile for point-by-point
validation. This benchmark is a *qualitative* check — do we produce
reasonable magnitudes and spatial patterns? For quantitative profile
comparison, the digitised post-storm profile from Ruessink (2001) or
van Rijn (2003) would be needed.

## Data provenance

`Egmond_T0/` contains files pulled directly from the XBeach public
skillbed repository:

    https://svn.oss.deltares.nl/repos/xbeach/skillbed/input/Egmond/T_0/

- `bed.dep`, `x.grd` — initial bathymetry and grid
- `jonswap.txt` — hourly wave spectral parameters
- `tide.txt` — water-level time series
- `params.txt` — XBeach parameter file (reference only; not read by CSHORE.jl)

## References

- Ruessink, B.G. (2001). *Validation of XBeach against Egmond field
  data*.
- van Rijn, L.C. (2003). *The Egmond coast: Morphology, field
  measurements and model simulations*.
- XBeach skillbed: <https://oss.deltares.nl/web/xbeach/>

## Running

```bash
cd /path/to/CSHORE.jl
julia --project=examples examples/benchmarks/field/egmond_1998_storm.jl
```

Output figures are saved to `examples/benchmarks/output/`.
