#!/usr/bin/env julia
"""
new_features_demo.jl — Demonstrate oblique waves + overtopping capabilities.

Runs 6 scenarios and writes profile/wave/transport snapshots for plotting:
  1. Normal incidence baseline (IANGLE=0)
  2. Oblique 15° (IANGLE=1)
  3. Oblique 30° (IANGLE=1)
  4. Overtopping — low dune, high surge (IOVER=1)
  5. Overtopping — high dune, moderate surge (IOVER=1)
  6. Combined — oblique + overtopping (IANGLE=1, IOVER=1)
"""

using CSHORE
using CSHORE: build_config, run_simulation!, make_sediment, OptionFlags,
              MultifractionConfig, VegetationInput
using Printf

const DX = 1.0
const OUTDIR = joinpath(@__DIR__, "movie_output", "new_features")
mkpath(OUTDIR)

# ============================================================================
# Scenario definitions
# ============================================================================
function run_scenario(name; angle=0.0, iover=0, rcrest=NaN,
                       swl=0.0, hrms=1.2, tp=9.0, ndays=3,
                       crest_elev=nothing)
    # Beach + dune profile
    x_pts = [0.0, 500.0, 530.0, 540.0, 550.0, 600.0]
    z_pts = [-6.0,  0.0,   1.2,   3.0,   3.0,   3.0]  # default dune at +3m

    if crest_elev !== nothing
        z_pts[4] = crest_elev
        z_pts[5] = crest_elev
        z_pts[6] = crest_elev
    end

    x = collect(0.0:DX:x_pts[end])
    z = [_linterp(x_pts, z_pts, xi) for xi in x]
    np = length(x)
    ntimes = ndays * 24 + 1
    t = collect(range(0.0, ndays * 86400.0; length=ntimes))

    iangle = angle > 0 ? 1 : 0
    isedav_val = 0

    cfg = build_config(
        dx=DX, bathymetry_x=x, bathymetry_z=z, friction=0.002,
        timebc=t, tpbc=fill(tp, ntimes), hrmsbc=fill(hrms, ntimes),
        swlbc=fill(swl, ntimes),
        wangbc=fill(angle, ntimes),
        options=OptionFlags(iprofl=1, iangle=iangle, iover=iover),
        sediment=make_sediment(d50=0.3e-3),
        rcrest=rcrest,
    )
    state = run_simulation!(cfg)
    jmax = state.jmax[1]

    # Write output
    fname = replace(lowercase(name), " " => "_", "+" => "_", "°" => "deg")
    open(joinpath(OUTDIR, "$(fname).txt"), "w") do f
        for j in 1:jmax
            @printf(f, "%.2f %.6f %.6f %.6f %.6e %.6e %.6e %.6e %.6f\n",
                    x[j], z[j], state.zb[j, 1], state.hrms[j],
                    state.qbx[j, 1], state.qsx[j, 1],
                    state.qby[j, 1], state.qsy[j, 1],
                    state.pwet[j])
        end
    end

    qo = state.qo[1]
    @printf("  %-35s  QO=%.4f m²/s  jr=%d  jdry=%d\n", name, qo, state.jr, state.jdry)
    return (; name, qo, jr=state.jr, jdry=state.jdry, jmax)
end

function _linterp(xp, zp, xi)
    xi ≤ xp[1] && return zp[1]
    xi ≥ xp[end] && return zp[end]
    for k in 1:(length(xp)-1)
        if xp[k] ≤ xi ≤ xp[k+1]
            t = (xi - xp[k]) / (xp[k+1] - xp[k])
            return zp[k] + t * (zp[k+1] - zp[k])
        end
    end
    return zp[end]
end

# ============================================================================
# Run all scenarios
# ============================================================================
println("=" ^ 70)
println("  CSHORE.jl — New Features Demo: Oblique Waves + Overtopping")
println("=" ^ 70)

# Oblique wave scenarios
run_scenario("Normal incidence (baseline)"; angle=0.0)
run_scenario("Oblique 15 deg"; angle=15.0)
run_scenario("Oblique 30 deg"; angle=30.0)

# Overtopping scenarios
run_scenario("Overtopping low dune + surge";
    iover=1, rcrest=2.0, swl=1.5, crest_elev=2.0)
run_scenario("Overtopping high dune + surge";
    iover=1, rcrest=3.0, swl=1.5, crest_elev=3.0)
run_scenario("Oblique 20 deg + overtopping";
    angle=20.0, iover=1, rcrest=2.5, swl=1.2, crest_elev=2.5)

println("=" ^ 70)
println("Output written to: $OUTDIR")
