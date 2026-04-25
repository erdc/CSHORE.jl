#==============================================================================
02_riverbank_iv_transport.jl — Effect of IV_TRANSPORT=1 on bank erosion

Builds on 01_riverbank_current_test.jl. With IV_TRANSPORT=0 (FORTRAN parity),
the alongshore current does not enter the cross-shore transport kernels —
even a 1.5 m/s current produces zero bed change without waves. This script
sweeps IV_TRANSPORT ∈ {0, 1} on:

  - Two bank steepnesses (1:5 = 11°, 1:2 = 27°)
  - Two forcing combinations (V only, V + waves)

so we can isolate (a) the effect of the new flag and (b) its sensitivity
to bank slope.

PHYSICS UNDER IV_TRANSPORT=1:
  • Bed-shear entrainment uses total current magnitude  Umag = √(U² + V²)
    instead of just U_x. So vmean now contributes to entrainment via Ueff
    in the Soulsby-Van Rijn formula.
  • Cross-shore direction blends from sign(U)·gslope (FORTRAN parity)
    toward sign(downhill)·bs_factor (slope-cascade) as |V| dominates over
    wave/cross-shore drive. This captures the cross-shore consequence
    of V-driven entrainment on a sloping bed.

EXPECTED:
  • IV_TRANSPORT=0:  V-only cases produce ~zero bed change (Gap B unfixed)
  • IV_TRANSPORT=1:  V-only cases produce visible bank scarp, increasing
                     with bank steepness
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              CurrentInput
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# Profile builder — bank steepness as a parameter
# ------------------------------------------------------------------
function build_profile(; dx::Float64=1.0, L::Float64=100.0,
                         z_thalweg::Float64=-3.0, z_bank::Float64=1.0,
                         bank_run::Float64=20.0)
    x = collect(0.0:dx:L)
    flat_end = L - bank_run                 # flat to here
    waterline = L - bank_run + z_thalweg / (-(z_bank - z_thalweg) / bank_run) *
                  (-1)                       # solve for z=0 (informational)
    function z(xi)
        if xi <= flat_end
            return z_thalweg
        else
            s = (xi - flat_end) / bank_run
            return z_thalweg + s * (z_bank - z_thalweg)
        end
    end
    return x, [z(xi) for xi in x]
end

# ------------------------------------------------------------------
# Run a single case
# ------------------------------------------------------------------
T_HRS  = 6.0
ntimes = 13
timebc = collect(range(0.0, T_HRS * 3600.0; length = ntimes))

function run_case(; iv_transport::Int, Hm0::Float64, vbc::Float64,
                    bank_run::Float64=20.0)
    x, z0 = build_profile(bank_run = bank_run)
    DX = x[2] - x[1]
    Hrms0 = Hm0 / sqrt(2.0)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes),
        hrmsbc = fill(Hrms0, ntimes),
        swlbc  = fill(0.0, ntimes),
        wangbc = fill(0.0, ntimes),
        options = OptionFlags(
            iprofl = 1, iangle = 1,
            icurrent = vbc != 0 ? 1 : 0,
            iv_transport = iv_transport,
        ),
        sediment = make_sediment(d50 = 0.5e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.5e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive,
        ),
        current = vbc != 0 ?
                  CurrentInput(time=[timebc[1], timebc[end]], vbc=[vbc, vbc]) :
                  nothing,
    )
    state = initialize_state(cfg)
    apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes - 1)
        step_bc_window!(state, cfg, itime)
    end
    jm = state.jmax[1]
    return (
        x = state.xb[1:jm], z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        vmean = state.vmean[1:jm],
        umean = state.umean[1:jm],
        ustd  = state.ustd[1:jm],
        bslope = state.bslope[1:jm, 1],
        detady = state.detady_now,
    )
end

# ------------------------------------------------------------------
# Matrix sweep
# ------------------------------------------------------------------
println("=== IV_TRANSPORT diagnostic: V-driven bank erosion ===")
println("D50 = 0.5 mm sand, 6 hr simulation, transport_formula = :size_adaptive")
println()

scenarios = [
    (label="V only",       Hm0 = 0.0, vbc = 1.5),
    (label="V + Hm0=0.3 m", Hm0 = 0.3, vbc = 1.5),
]
banks = [(label="1:5  (11°)", run = 20.0),
         (label="1:2  (27°)", run = 8.0)]

results = Dict{Tuple{String,String,Int}, Any}()
for s in scenarios, b in banks
    for iv in (0, 1)
        results[(s.label, b.label, iv)] = run_case(
            iv_transport = iv, Hm0 = s.Hm0, vbc = s.vbc, bank_run = b.run)
    end
end

# Diagnostics
@printf("%-14s   %-12s   %3s   %12s   %12s   %12s\n",
        "scenario", "bank", "iv", "max |V|", "max |Δz|", "Δz at toe")
println("─"^90)
for s in scenarios, b in banks, iv in (0, 1)
    r = results[(s.label, b.label, iv)]
    dz = r.zb_final .- r.z0
    # toe = where pre-storm profile crosses z=0 (or nearest)
    i_toe = findfirst(z -> z >= 0.0, r.z0)
    if i_toe === nothing; i_toe = length(r.z0); end
    @printf("%-14s   %-12s   %3d   %+10.3f   %+10.4f   %+10.4f\n",
            s.label, b.label, iv,
            maximum(abs, r.vmean), maximum(abs, dz), dz[i_toe])
end

println()
println("Bank-toe response (Δz at z=0 crossing):")
for s in scenarios, b in banks
    r0 = results[(s.label, b.label, 0)]
    r1 = results[(s.label, b.label, 1)]
    i_toe = findfirst(z -> z >= 0.0, r0.z0)
    if i_toe === nothing; continue; end
    dz0 = r0.zb_final[i_toe] - r0.z0[i_toe]
    dz1 = r1.zb_final[i_toe] - r1.z0[i_toe]
    @printf("  %-14s %-12s : iv=0 Δz=%+.4f m   iv=1 Δz=%+.4f m   diff=%+.4f m\n",
            s.label, b.label, dz0, dz1, dz1 - dz0)
end

# ------------------------------------------------------------------
# Plot — iv=0 vs iv=1 on the same panels
# ------------------------------------------------------------------
fig = CM.Figure(size=(1300, 1000), backgroundcolor=:white)

for (i, b) in enumerate(banks)
    # Bed change
    ax = CM.Axis(fig[i, 1];
                 xlabel = i == length(banks) ? "x (m)" : "",
                 ylabel = "Δzb (m)",
                 title = "Bank: $(b.label) — bed change after $(T_HRS) hr")
    for s in scenarios
        r0 = results[(s.label, b.label, 0)]
        r1 = results[(s.label, b.label, 1)]
        dz0 = r0.zb_final .- r0.z0
        dz1 = r1.zb_final .- r1.z0
        CM.lines!(ax, r0.x, dz0;
                  linewidth = 1.5, linestyle = :dash,
                  label = "$(s.label), iv=0")
        CM.lines!(ax, r1.x, dz1;
                  linewidth = 2.0,
                  label = "$(s.label), iv=1")
    end
    CM.hlines!(ax, [0.0]; color=:gray, linewidth=0.5, linestyle=:dot)
    CM.axislegend(ax; position = :lb, labelsize = 9)

    # Profile (final)
    ax2 = CM.Axis(fig[i, 2];
                  xlabel = i == length(banks) ? "x (m)" : "",
                  ylabel = "z (m)",
                  title = "Bank: $(b.label) — final profile")
    r0 = results[(scenarios[1].label, b.label, 0)]   # any case has same z0
    CM.lines!(ax2, r0.x, r0.z0; color=:black, linewidth=2.5,
              linestyle=:dash, label="initial")
    CM.lines!(ax2, r0.x, fill(0.0, length(r0.x));
              color=:cyan, linewidth=1, linestyle=:dot)
    for s in scenarios
        r1 = results[(s.label, b.label, 1)]
        CM.lines!(ax2, r1.x, r1.zb_final; linewidth = 1.5,
                  label = "$(s.label) (iv=1)")
    end
    CM.axislegend(ax2; position = :lt, labelsize = 9)
end

CM.rowgap!(fig.layout, 8)
outpath = joinpath(OUTDIR, "benchmark_fluvial_iv_transport.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
