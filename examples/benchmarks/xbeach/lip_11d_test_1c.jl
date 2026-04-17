#==============================================================================
lip_11d_test_1c.jl — LIP 11D Delta Flume, Test 1C (accretive case).

The LIP 11D experiments (Roelvink & Reniers 1995) in Delft Hydraulics'
Delta Flume are THE standard benchmark for cross-shore morphodynamic
models. Three experiments covered stable (1A), erosive (1B), and
accretive (1C) conditions. Test 1C is the classic onshore bar migration
case — after a storm (1B) offshore-migrates the bar, milder waves of 1C
push it shoreward.

CITATION:
  Roelvink, J. A., & Reniers, A. J. H. M. (1995). LIP 11D Delta Flume
  experiments: A dataset for profile model validation. Delft Hydraulics
  report H2130.

TEST 1C CONDITIONS (published):
  - Flume: 200 m long, 4.1 m deep working section
  - Initial profile: final state of LIP-1B (barred erosive profile)
  - Waves: Hm0 = 0.60 m, Tp = 8.0 s, JONSWAP γ=3.3
  - Duration: ~13 hours total
  - Sediment: d50 = 0.22 mm, ws ≈ 25 mm/s
  - Observed: onshore bar migration (~5-10 m over the experiment)

APPROXIMATION USED HERE:
  We don't have the exact bar profile digitised from the published data,
  so we construct a representative barred profile based on the published
  bathymetry sketches (Roelvink & Reniers 1995, also appears in multiple
  XBeach validation reports). The bar is a smooth Gaussian bump at
  x ≈ 140 m with height ~0.4 m, crest depth ~0.8 m below SWL.

  For a fully rigorous comparison to LIP-1C observations, the digitised
  initial profile from the LIP dataset should be substituted. This
  script uses a synthetic approximation to exercise the bar-migration
  physics in CSHORE.jl; the qualitative response (onshore bar migration)
  is what we're checking.

EXPECTED FROM CSHORE.jl:
  - Waves propagate from 4 m depth, shoaling over the bar
  - Moderate breaking over the bar crest (quorum ~50-80%)
  - Undertow drives offshore transport on the seaward face;
    wave asymmetry (via IASYM=1) drives onshore bedload shoreward
  - Net effect: bar migrates onshore (positive dzb on shoreward side,
    negative on offshore side → bar translation)

References:
  * Roelvink & Reniers 1995 LIP 11D report
  * XBeach Validation Report (Deltares) — LIP 11D Chapter
  * CROCO documentation — sandbar test case
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# Flume and initial profile
# ------------------------------------------------------------------
# LIP 11D working section: 200 m long, sand bed over concrete, 4.1 m deep
# at the deep end. The initial profile for 1C is the final state of LIP-1B.
DX = 1.0
x = collect(0.0:DX:200.0)

# Synthesize a representative barred profile:
#   - Deep offshore at -4.1 m (x=0)
#   - Gently sloping shoreface to x ~ 120 m
#   - Bar crest around x = 140 m, crest depth ~0.8 m
#   - Beach face rising from x = 180 m to +1.5 m at x = 200 m
# This captures the post-LIP-1B "erosive" geometry.
function lip1b_final_profile(x::Float64)
    if x < 100.0
        # Linear deep slope from -4.1 m at x=0 to -2.2 m at x=100
        return -4.1 + (1.9 / 100.0) * x
    elseif x < 120.0
        # Inner shoreface
        return -2.2 + (0.4 / 20.0) * (x - 100.0)    # -2.2 → -1.8
    elseif x < 155.0
        # Bar region: trough at x=125 (depth 2.0), crest at x=140 (depth 0.8)
        # Use a Gaussian bar superimposed on a gentle shoreward trend
        trend = -1.8 + 0.02 * (x - 120.0)
        bar = 1.2 * exp(-((x - 140.0) / 8.0)^2)     # crest 1.2 m above trend
        trough = -0.5 * exp(-((x - 125.0) / 4.0)^2) # trough 0.5 m below trend
        return trend + bar + trough
    elseif x < 180.0
        # Inner surf zone sloping to SWL
        return -0.6 + (0.6 / 25.0) * (x - 155.0)    # -0.6 → 0.0
    else
        # Beach face
        return (1.5 / 20.0) * (x - 180.0)            # 0.0 → +1.5
    end
end

z0 = [lip1b_final_profile(xi) for xi in x]

# ------------------------------------------------------------------
# Wave forcing (Test 1C)
# ------------------------------------------------------------------
# Published values: Hm0 = 0.6 m, Tp = 8.0 s
# Hrms = Hm0 / √2 for Rayleigh-distributed heights
Hm0 = 0.60
Hrms = Hm0 / sqrt(2.0)
Tp = 8.0
SWL = 0.0                # flume datum; beach crest at +1.5 m above SWL

# Run 13 hours (the full 1C experiment)
DURATION_HOURS = 13.0
ntimes = 14              # hourly output
timebc = collect(range(0.0, DURATION_HOURS*3600.0; length=ntimes))

# ------------------------------------------------------------------
# Sediment (medium-fine sand, LIP 11D d50 = 0.22 mm)
# ------------------------------------------------------------------
d50 = 0.22e-3

mf = MultifractionConfig(
    grain_sizes = [d50],
    nlayers = 3,
    layer_thickness = 0.3,
    porosity = 0.4,
    initial_fractions = [1.0],
)

# Two cases: with and without wave asymmetry (Ruessink 2012)
# Asymmetry is the key mechanism for onshore bar migration in accretive cases

function run_case(label; iasym=0, facSK=1.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc = fill(Tp, ntimes),
        hrmsbc = fill(Hrms, ntimes),
        swlbc = fill(SWL, ntimes),
        options = OptionFlags(iprofl=1, iasym=iasym),
        sediment = make_sediment(d50=d50),
        multifraction = mf,
        facSK = facSK,
        max_dzb_per_step = 0.05,
    )
    state = initialize_state(cfg)
    apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes-1); step_bc_window!(state, cfg, itime); end
    jmax = state.jmax[1]
    return state, jmax
end

println("Running LIP 11D Test 1C ($(DURATION_HOURS) hours)...")
s_linear, jm = run_case("Linear (iasym=0)"; iasym=0)
s_asym, _   = run_case("With skewness (iasym=1)"; iasym=1, facSK=1.0)

# ------------------------------------------------------------------
# Bar tracking: locate bar crest before and after
# ------------------------------------------------------------------
function bar_crest_x(xb, zb; xrange=(110.0, 160.0))
    js = findall(x -> xrange[1] <= x <= xrange[2], xb)
    isempty(js) && return NaN, NaN
    imax = js[argmax(zb[js])]
    return xb[imax], zb[imax]
end

x_init = s_linear.xb[1:jm]
xbar_init, zbar_init = bar_crest_x(x_init, z0[1:jm])
xbar_lin,  zbar_lin  = bar_crest_x(x_init, s_linear.zb[1:jm, 1])
xbar_asy,  zbar_asy  = bar_crest_x(x_init, s_asym.zb[1:jm, 1])

@printf("\n=== LIP 11D Test 1C — Bar Crest Tracking ===\n")
@printf("Initial bar:          x = %.1f m, z = %+.2f m\n", xbar_init, zbar_init)
@printf("Linear (iasym=0):     x = %.1f m  (ΔX = %+.1f m)\n",
        xbar_lin, xbar_lin - xbar_init)
@printf("With skewness (iasym=1): x = %.1f m  (ΔX = %+.1f m)\n",
        xbar_asy, xbar_asy - xbar_init)
@printf("\nExpected (published): onshore migration of ~5–10 m.\n")
@printf("Positive ΔX = onshore migration (correct direction for 1C).\n\n")

# Compute volume transport
dx_fin = x_init[2] - x_init[1]
vol_change_lin = sum(s_linear.zb[1:jm, 1] .- z0[1:jm]) * dx_fin
vol_change_asy = sum(s_asym.zb[1:jm, 1] .- z0[1:jm]) * dx_fin
@printf("Volume change (should be ~0 for mass-conserving flume):\n")
@printf("  Linear:   %+.4f m²\n", vol_change_lin)
@printf("  Skewness: %+.4f m²\n", vol_change_asy)

# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1200, 1000), backgroundcolor=:white)

ax1 = CM.Axis(fig[1,1];
    ylabel = "Elevation (m)",
    title  = "LIP 11D Test 1C — $(DURATION_HOURS)h accretive run (Hm0=$(Hm0)m, Tp=$(Tp)s)")
CM.lines!(ax1, x_init, z0[1:jm];
          color=:gray, linewidth=1.5, linestyle=:dash,
          label="Initial (≈ LIP-1B final)")
CM.lines!(ax1, x_init, s_linear.zb[1:jm,1];
          color=:black, linewidth=2, label="iasym=0 (linear waves)")
CM.lines!(ax1, x_init, s_asym.zb[1:jm,1];
          color=:red, linewidth=2, label="iasym=1 (Ruessink skewness)")
CM.vlines!(ax1, [xbar_init]; color=:gray, linestyle=:dot, linewidth=1)
CM.vlines!(ax1, [xbar_lin];  color=:black, linestyle=:dot, linewidth=1)
CM.vlines!(ax1, [xbar_asy];  color=:red, linestyle=:dot, linewidth=1)
CM.hlines!(ax1, [SWL]; color=:cyan, linewidth=1, linestyle=:dot, label="SWL")
CM.axislegend(ax1; position=:lt, labelsize=11)
CM.hidexdecorations!(ax1; grid=false)

# Bed change
dzb_lin = s_linear.zb[1:jm,1] .- z0[1:jm]
dzb_asy = s_asym.zb[1:jm,1]   .- z0[1:jm]
ax2 = CM.Axis(fig[2,1]; ylabel="Bed change Δzb (m)")
CM.lines!(ax2, x_init, dzb_lin; color=:black, linewidth=2, label="iasym=0")
CM.lines!(ax2, x_init, dzb_asy; color=:red, linewidth=2, label="iasym=1")
CM.hlines!(ax2, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.axislegend(ax2; position=:lt, labelsize=11)
CM.hidexdecorations!(ax2; grid=false)

# Wave height
ax3 = CM.Axis(fig[3,1]; ylabel="Hrms (m)")
CM.lines!(ax3, x_init, s_linear.hrms[1:jm]; color=:black, linewidth=2, label="iasym=0")
CM.lines!(ax3, x_init, s_asym.hrms[1:jm];   color=:red, linewidth=2, label="iasym=1")
CM.axislegend(ax3; position=:lb, labelsize=11)
CM.hidexdecorations!(ax3; grid=false)

# Undertow
ax4 = CM.Axis(fig[4,1]; xlabel="Cross-shore distance (m)",
              ylabel="umean (m/s)")
CM.lines!(ax4, x_init, s_linear.umean[1:jm]; color=:black, linewidth=2, label="iasym=0")
CM.lines!(ax4, x_init, s_asym.umean[1:jm];   color=:red, linewidth=2, label="iasym=1")
CM.hlines!(ax4, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.axislegend(ax4; position=:lb, labelsize=11)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_xbeach_lip_11d_1c.png")
CM.save(outpath, fig; px_per_unit=2)
println("Saved figure: $outpath")
