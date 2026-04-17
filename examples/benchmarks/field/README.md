# Field-Scale Benchmarks

Storm and seasonal morphodynamic tests using bathymetry, wave and
water-level time series from published field campaigns. These are
harder tests than the analytical and flume cases — field conditions
include wave groups, tides, directional spread, and 3-D effects that a
1-D cross-shore model cannot fully capture — but they exercise the
full forcing chain and confirm that CSHORE.jl produces plausible
morphological response at real scales.

## Tests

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
