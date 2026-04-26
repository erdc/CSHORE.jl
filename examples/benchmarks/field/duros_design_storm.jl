#==============================================================================
duros_design_storm.jl — Dutch normative-storm dune erosion (DUROS+ skillbed)

The DUROS+ test suite is the Dutch coastal-safety assessment reference: each
transect is run with the ~1-in-100,000-year design storm to check whether the
dune row can absorb the expected retreat. Transect 7000308 is a
representative North Sea coastal section with a pronounced foredune rising to
~+15 m NAP atop a deep shoreface at -27 m.

DATA PROVENANCE
  XBeach skillbed:
  https://svn.oss.deltares.nl/repos/xbeach/skillbed/input/DUROS/transect7000308/
    - bed.dep, x.grd   : 234-node variable-resolution profile
    - params.txt       : XBeach reference parameters
    - jonswap          : stationary JONSWAP spectrum at peak storm

DESIGN STORM (from info.txt):
    P_f         = 1.0e-5  (exceedance probability)
    water level = +4.775 m NAP
    wave height = Hm0 = 10.43 m
    peak period = Tp = 16.98 s  (fp = 0.0589 Hz)
    D50         = 0.229 mm

The storm is driven as a stationary spectrum (no hydrograph here — the Dutch
DUROS convention idealises the design storm as steady peak conditions over
the duration). With XBeach morfac=5 and tstop=18670 s, the effective
morphology time is ~26 hr. We run at morfac=1 with a shorter duration to
stay inside the CSHORE quasi-steady regime.

EXPECTED BEHAVIOUR
  - Surf-zone erosion across the shoreface from breaking
  - Pronounced dune-face retreat (several m horizontally, ~1 m vertically)
  - Sediment deposition seaward of the scarp (storm terrace)

CITATION
  van Gent, M.R.A., van Thiel de Vries, J.S.M., Coeveld, E.M.,
  de Vroeg, J.H., & van de Graaff, J. (2008). Large-scale dune erosion
  tests to study the influence of wave periods. Coastal Engineering, 55,
  1041-1051. (DUROS+ background)
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, DelimitedFiles
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
const CM = CSHORE.CairoMakie

const OUTDIR  = joinpath(@__DIR__, "..", "output")
const DATADIR = joinpath(@__DIR__, "..", "xbeach", "data", "DUROS_7000308")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# 1. Load bathymetry & storm forcing
# ------------------------------------------------------------------
x_raw = vec(readdlm(joinpath(DATADIR, "x.grd")))
z_raw = vec(readdlm(joinpath(DATADIR, "bed.dep")))

# posdwn=-1 in XBeach params → elevations are positive-up already; keep as-is.
# Re-interpolate to uniform dx (CSHORE requirement).
DX = 2.0
# x_raw is monotonically increasing (variable dx). Build uniform grid.
x = collect(first(x_raw):DX:last(x_raw))

function linear_interp(xp::Vector{Float64}, zp::Vector{Float64}, xi::Float64)
    xi <= xp[1]   && return zp[1]
    xi >= xp[end] && return zp[end]
    i = searchsortedlast(xp, xi)
    i = clamp(i, 1, length(xp)-1)
    w = (xi - xp[i]) / (xp[i+1] - xp[i])
    return (1-w)*zp[i] + w*zp[i+1]
end

z0 = [linear_interp(x_raw, z_raw, xi) for xi in x]

# Storm forcing (from info.txt / jonswap)
Hm0    = 10.432
Tp     = 16.981
zs0    = 4.775
d50    = 0.229e-3
ang0   = 0.0                  # shore-normal

# Stationary storm — total duration 5 hr (morfac=5 in XBeach × ~1 hr real waves
# for the test here; DUROS+ standard is 5 hr peak conditions).
T_STORM = 5.0 * 3600.0        # 5 hours
N_WIN   = 10                  # 10 half-hour BC windows

timebc = range(0.0, T_STORM; length=N_WIN+1) |> collect
Hm0_bc = fill(Hm0, length(timebc))
Tp_bc  = fill(Tp,  length(timebc))
swl_bc = fill(zs0, length(timebc))
ang_bc = fill(ang0, length(timebc))
Hrms_bc = Hm0_bc ./ sqrt(2.0)

println("=== DUROS+ transect 7000308 — Dutch normative design storm ===")
@printf("Original grid:       %d nodes, dx = %.1f to %.1f m\n",
        length(x_raw), minimum(diff(x_raw)), maximum(diff(x_raw)))
@printf("Interpolated grid:   %d nodes, uniform dx = %.1f m\n", length(x), DX)
@printf("Cross-shore extent:  %.1f → %.1f m\n", x[1], x[end])
@printf("Elevation:           %.2f m (offshore) → %.2f m (dune crest)\n",
        z0[1], maximum(z0))
@printf("Storm forcing (stationary, P_f = 1e-5):\n")
@printf("  Hm0  = %.2f m,  Tp = %.2f s\n", Hm0, Tp)
@printf("  SWL  = %+.2f m NAP\n", zs0)
@printf("  d50  = %.3f mm\n", d50*1000)
@printf("Duration: %.1f hr (%d BC windows)\n", T_STORM/3600, N_WIN)

# ------------------------------------------------------------------
# 2. Run CSHORE
# ------------------------------------------------------------------
mf = MultifractionConfig(
    grain_sizes = [d50],
    nlayers = 3,
    layer_thickness = 0.5,
    porosity = 0.4,
    initial_fractions = [1.0],
)

cfg = build_config(
    dx = DX,
    bathymetry_x = x,
    bathymetry_z = copy(z0),
    friction = 0.003,
    timebc = timebc,
    tpbc = Tp_bc,
    hrmsbc = Hrms_bc,
    swlbc = swl_bc,
    wangbc = ang_bc,
    options = OptionFlags(
        iprofl = 1,
        iangle = 0,
        iover  = 1,
        iasym  = 1,
        iroll  = 1,
    ),
    sediment = make_sediment(d50=d50, sporo=0.4),
    multifraction = mf,
    rcrest = maximum(z0),
    facSK = 1.0,
    max_dzb_per_step = 0.05,
)

println("\n=== Running CSHORE for DUROS+ design storm ($(round(T_STORM/3600,digits=1)) hr) ===")
state = initialize_state(cfg)
apply_initial_bathymetry!(state, cfg)
compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

snap_interval = 2
snap_times = Float64[]
snap_profiles = Vector{Vector{Float64}}()
snap_hrms     = Vector{Vector{Float64}}()

t0 = time()
for itime in 1:N_WIN
    step_bc_window!(state, cfg, itime)
    if itime % snap_interval == 0 || itime == N_WIN
        push!(snap_times, state.time / 3600)
        push!(snap_profiles, copy(state.zb[1:state.jmax[1], 1]))
        push!(snap_hrms,     copy(state.hrms[1:state.jmax[1]]))
    end
end
elapsed = time() - t0
@printf("Simulation complete (wall time: %.2f s)\n", elapsed)

jm       = state.jmax[1]
xp       = state.xb[1:jm]
zb_final = state.zb[1:jm, 1]
dzb      = zb_final .- z0[1:jm]

# ------------------------------------------------------------------
# 3. DUROS-style dune retreat diagnostics
# ------------------------------------------------------------------
# Retreat distance is defined (roughly) at a reference elevation above SWL
# near the pre-storm dune face. Use z_ref = zs0 + 0.5 * Hm0 as a proxy for
# 2%-runup elevation on the dune.
z_ref = zs0 + 0.5 * Hm0
# Find the seaward-most x where the pre-storm profile crosses z_ref
function first_crossing(x, z, zref)
    for i in 2:length(z)
        if z[i-1] < zref && z[i] >= zref
            w = (zref - z[i-1]) / (z[i] - z[i-1])
            return x[i-1] + w * (x[i] - x[i-1])
        end
    end
    return NaN
end

x_pre  = first_crossing(xp, z0[1:jm], z_ref)
x_post = first_crossing(xp, zb_final, z_ref)
retreat = isnan(x_pre) || isnan(x_post) ? NaN : (x_post - x_pre)

# Eroded volume above SWL (dune + upper beach)
above_swl = z0[1:jm] .> zs0
vol_eroded = -sum(min.(0.0, dzb[above_swl])) * DX
vol_deposited = sum(max.(0.0, dzb[above_swl])) * DX

@printf("\n=== Morphology Response ===\n")
@printf("Reference elevation z_ref = %.2f m NAP  (SWL + 0.5·Hm0)\n", z_ref)
@printf("  Pre-storm  crossing: %.1f m\n", x_pre)
@printf("  Post-storm crossing: %.1f m\n", x_post)
@printf("  Horizontal retreat:  %+.1f m  (positive = landward)\n", retreat)
@printf("Volumes above SWL:\n")
@printf("  Eroded:     %.1f m³/m\n", vol_eroded)
@printf("  Deposited:  %.1f m³/m\n", vol_deposited)
@printf("  Net:        %+.1f m³/m\n", vol_deposited - vol_eroded)

max_ero_i = argmin(dzb); max_dep_i = argmax(dzb)
@printf("Max erosion:  %+.3f m at x = %.1f m (z0 = %.2f m)\n",
        dzb[max_ero_i], xp[max_ero_i], z0[max_ero_i])
@printf("Max accretion: %+.3f m at x = %.1f m (z0 = %.2f m)\n",
        dzb[max_dep_i], xp[max_dep_i], z0[max_dep_i])

# ------------------------------------------------------------------
# 4. Plot
# ------------------------------------------------------------------
# Focus window — from offshore bar toe (~700 m) to behind dune
x_lo = max(xp[1], 1100.0)
x_hi = xp[end]

fig = CM.Figure(size=(1200, 1000), backgroundcolor=:white)

ax1 = CM.Axis(fig[1,1]; ylabel = "Elevation (m NAP)",
              title = "DUROS+ transect 7000308 — Dutch 1:100,000 yr design storm")
CM.hlines!(ax1, [zs0]; color=:cyan, linewidth=1, linestyle=:dash, label="SWL = +4.78 m")
CM.hlines!(ax1, [z_ref]; color=:orange, linewidth=1, linestyle=:dash,
           label=@sprintf("z_ref = SWL+0.5·Hm0 = %.2f m", z_ref))
CM.lines!(ax1, xp, z0[1:jm];
          color=:gray, linewidth=1.5, linestyle=:dash, label="Initial (XBeach DUROS)")
colors = CM.cgrad(:plasma, length(snap_profiles); categorical=true)
for (i, (t_snap, prof)) in enumerate(zip(snap_times, snap_profiles))
    CM.lines!(ax1, xp, prof;
              color=colors[i], linewidth=1.5,
              label=@sprintf("t = %.1f h", t_snap))
end
CM.xlims!(ax1, x_lo, x_hi)
CM.ylims!(ax1, 0, 17)
CM.axislegend(ax1; position=:lt, labelsize=9)
CM.hidexdecorations!(ax1; grid=false)

ax2 = CM.Axis(fig[2,1]; ylabel = "Bed change Δzb (m)")
CM.lines!(ax2, xp, dzb; color=:red, linewidth=2)
CM.hlines!(ax2, [0.0]; color=:gray, linewidth=0.5, linestyle=:dash)
CM.xlims!(ax2, x_lo, x_hi)
CM.hidexdecorations!(ax2; grid=false)

ax3 = CM.Axis(fig[3,1]; xlabel = "Cross-shore distance (m)",
              ylabel = "Hrms (m)",
              title = "Wave height evolution (dune-retreat driver)")
for (i, (t_snap, hrms_snap)) in enumerate(zip(snap_times, snap_hrms))
    CM.lines!(ax3, xp, hrms_snap;
              color=colors[i], linewidth=1.5,
              label=@sprintf("t = %.1f h", t_snap))
end
CM.xlims!(ax3, x_lo, x_hi)
CM.axislegend(ax3; position=:rt, labelsize=9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_field_duros_7000308.png")
CM.save(outpath, fig; px_per_unit=2)
println("\nSaved figure: $outpath")
