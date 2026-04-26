#==============================================================================
frf_segment_focus.jl — Isolated single-segment CSHORE run for the best-skill
                       survey pair from the dunex2020 hindcast.

Segment 5 (default): 2020-06-23 → 2020-07-21
  RMSE = 0.184 m   BSS = +0.239   (highest BSS in dunex2020)

Env vars:
  SEG_START=20200623   survey_n date (YYYYMMDD, matches skill_summary.csv)
  SEG_END=20200721     survey_np1 date
  WINDOW=dunex2020     which digest cache to pull from
  MORPH_FACTOR=1.0     morphological acceleration factor

Run:
  julia --project=examples examples/benchmarks/field/frf_segment_focus.jl
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Dates, Statistics
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              CurrentInput,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!
using DataFrames
using SpecialFunctions: erf
import CSV
const CM = CSHORE.CairoMakie

include(joinpath(@__DIR__, "frf_thredds.jl"))

# ── config ──────────────────────────────────────────────────────────────────
const WINDOW      = lowercase(get(ENV, "WINDOW",      "dunex2020"))
const SEG_START   = get(ENV, "SEG_START", "20200623")
const SEG_END     = get(ENV, "SEG_END",   "20200721")
const MORPH_FACTOR = parse(Float64, get(ENV, "MORPH_FACTOR", "1.0"))

const DATE_START  = Date(SEG_START, dateformat"yyyymmdd")
const DATE_END    = Date(SEG_END,   dateformat"yyyymmdd")

# Fetch window: generous ±2 days around the segment for forcing
const T_FETCH_START = DateTime(DATE_START) - Day(2)
const T_FETCH_END   = DateTime(DATE_END)   + Day(2)

const Y_TARGET   = 960.0
const Y_TOL      = 10.0
const DX         = 2.0
const OFFSHORE_Z = -8.0

const GRAIN_CLASSES_MM = [0.088, 0.125, 0.177, 0.250, 0.354, 0.500]
const SIGMA_PHI        = 0.5
const D50_BREAKPOINTS  = [(-8.0, 0.15), (1.0, 0.35), (5.0, 0.30)]

const WINDOW_BOUNDS = Dict(
    "sandyduck" => (DateTime(1996, 9, 1),  DateTime(2002,12,31, 23,59)),
    "dunex"     => (DateTime(2019, 1, 1),  DateTime(2021,12,31, 23,59)),
    "dunex2020" => (DateTime(2020, 4, 1),  DateTime(2021, 1,31, 23,59)),
    "test"      => (DateTime(1996, 8, 1),  DateTime(1996,12,31, 23,59)),
)
const T_WIN_START, T_WIN_END = WINDOW_BOUNDS[WINDOW]

const CACHE  = joinpath(@__DIR__, "data", "frf_duck")
const OUTDIR = joinpath(@__DIR__, "..", "output", "frf_duck_$(WINDOW)")
mkpath(OUTDIR)

@printf("\nFRF Duck — focused segment run\n")
@printf("Segment:  %s  →  %s\n", DATE_START, DATE_END)
@printf("Window:   %s  (cache from %s)\n", WINDOW, OUTDIR)
@printf("MorphFac: %.2f\n\n", MORPH_FACTOR)

# ── shared helpers (same as hindcast driver) ────────────────────────────────
function linear_interp(xp::AbstractVector, yp::AbstractVector, xi::Real)
    xi <= xp[1]   && return yp[1]
    xi >= xp[end] && return yp[end]
    i = searchsortedlast(xp, xi)
    i = clamp(i, 1, length(xp)-1)
    w = (xi - xp[i]) / (xp[i+1] - xp[i])
    return (1-w)*yp[i] + w*yp[i+1]
end

function build_profile_grid(s::Survey; dx=DX, offshore_z=OFFSHORE_Z)
    xs, zs = s.x_frf, s.z
    deep_mask = xs .>= (xs[end] - 30.0)
    if count(deep_mask) >= 3
        x_deep = xs[deep_mask]; z_deep = zs[deep_mask]
        slope = (z_deep[end] - z_deep[1]) / (x_deep[end] - x_deep[1])
    else
        slope = -0.01
    end
    slope >= 0 && (slope = -0.01)
    x_off = xs[end] + (offshore_z - zs[end]) / slope
    x_off = max(x_off, xs[end] + 5*dx)
    x_frf_full = collect(xs[1] : dx : x_off)
    z_frf_full = similar(x_frf_full)
    @inbounds for i in eachindex(x_frf_full)
        if x_frf_full[i] <= xs[end]
            z_frf_full[i] = linear_interp(xs, zs, x_frf_full[i])
        else
            z_frf_full[i] = zs[end] + slope * (x_frf_full[i] - xs[end])
        end
    end
    xfrf_ref = x_frf_full[end]
    x_cshore = xfrf_ref .- reverse(x_frf_full)
    z_cshore = reverse(z_frf_full)
    return x_cshore, z_cshore, xfrf_ref
end

function target_d50_mm(z::Real)
    bp = D50_BREAKPOINTS
    z <= bp[1][1]   && return bp[1][2]
    z >= bp[end][1] && return bp[end][2]
    for k in 1:length(bp)-1
        z0, d0 = bp[k]; z1, d1 = bp[k+1]
        z <= z1 && return d0 + (z-z0)/(z1-z0) * (d1-d0)
    end
    return bp[end][2]
end

function build_spatial_fractions(z_nodes, classes_mm; sigma_phi=SIGMA_PHI)
    nf = length(classes_mm); np = length(z_nodes)
    phi = -log2.(classes_mm); order = sortperm(phi); phi_s = phi[order]
    edges = Vector{Float64}(undef, nf+1)
    edges[1]   = phi_s[1]   - 0.5*(phi_s[2]   - phi_s[1])
    edges[end] = phi_s[end] + 0.5*(phi_s[end]  - phi_s[end-1])
    for k in 2:nf; edges[k] = 0.5*(phi_s[k-1]+phi_s[k]); end
    Φ(x) = 0.5*(1 + erf(x/sqrt(2)))
    fracs = zeros(np, nf)
    for i in 1:np
        mu = -log2(target_d50_mm(z_nodes[i]))
        for ks in 1:nf
            fracs[i, order[ks]] = Φ((edges[ks+1]-mu)/sigma_phi) -
                                   Φ((edges[ks]  -mu)/sigma_phi)
        end
        s = sum(view(fracs,i,:)); s > 0 && (fracs[i,:] ./= s)
    end
    return fracs
end

function resample_hourly(t0, t1, df, value_cols)
    t_grid = collect(t0:Hour(1):t1)
    out = DataFrame(time=t_grid)
    if isempty(df)
        for c in value_cols; out[!,c] = fill(NaN, length(t_grid)); end
        return out
    end
    t_unix_src = datetime2unix.(df.time)
    t_unix_dst = datetime2unix.(t_grid)
    for c in value_cols
        v = [linear_interp(t_unix_src, Float64.(df[!,c]), t) for t in t_unix_dst]
        last_v = NaN
        for i in eachindex(v)
            isnan(v[i]) ? (v[i]=last_v) : (last_v=v[i])
        end
        out[!,c] = v
    end
    return out
end

# ── 1. Load cached observations ──────────────────────────────────────────────
println("[1/4] Loading observations from cache …")
waves   = fetch_waves_8m(T_WIN_START, T_WIN_END; cache_dir=CACHE)
wlts    = fetch_waterlevel(T_WIN_START, T_WIN_END; cache_dir=CACHE)
wind    = fetch_winds(T_WIN_START, T_WIN_END; cache_dir=CACHE)
surveys = fetch_surveys(T_WIN_START, T_WIN_END;
                        ytarget=Y_TARGET, ytol=Y_TOL, cache_dir=CACHE)
@printf("  waves %d  wl %d  wind %d  surveys %d\n",
        nrow(waves), nrow(wlts), nrow(wind), length(surveys))

# ── 2. Find the two surveys bounding this segment ────────────────────────────
idx_n   = findfirst(s -> Date(s.date) == DATE_START, surveys)
idx_np1 = findfirst(s -> Date(s.date) == DATE_END,   surveys)
(idx_n   === nothing) && error("Survey $DATE_START not found. Available: $(Date.(getfield.(surveys,:date)))")
(idx_np1 === nothing) && error("Survey $DATE_END not found.")

sv_n   = surveys[idx_n]
sv_np1 = surveys[idx_np1]
t0, t1 = sv_n.date, sv_np1.date
@printf("  Survey N:   %s  (%d pts, yFRF mean=%.1f m)\n",
        Date(t0), length(sv_n.x_frf), sv_n.y_mean)
@printf("  Survey N+1: %s  (%d pts, yFRF mean=%.1f m)\n",
        Date(t1), length(sv_np1.x_frf), sv_np1.y_mean)

# ── 3. Build CSHORE grid & forcing ──────────────────────────────────────────
println("\n[2/4] Building grid and forcing …")
x_cshore, z_init, xfrf_ref = build_profile_grid(sv_n)
np = length(x_cshore)
@printf("  Grid: %d nodes, dx=%.1f m, xFRF ∈ [%.0f, %.0f] m\n",
        np, DX, xfrf_ref - x_cshore[end], xfrf_ref - x_cshore[1])

fwave_h = resample_hourly(t0, t1, waves, [:Hs, :Tp, :dir_landward])
fwl_h   = resample_hourly(t0, t1, wlts,  [:swl_navd88])

seg_hours = round(Int, Dates.value(t1 - t0) / (3600*1000))
timebc = collect(0.0 : 3600.0 : seg_hours * 3600.0)
nbc = length(timebc)

pad_to_nbc!(v) = while length(v) < nbc; push!(v, isempty(v) ? 0.0 : v[end]); end

Hrms_bc = Float64.(fwave_h.Hs[1:min(nbc,nrow(fwave_h))]) ./ sqrt(2.0)
Tp_bc   = Float64.(fwave_h.Tp[1:min(nbc,nrow(fwave_h))])
ang_bc  = Float64.(fwave_h.dir_landward[1:min(nbc,nrow(fwave_h))])
swl_bc  = Float64.(fwl_h.swl_navd88[1:min(nbc,nrow(fwl_h))])
pad_to_nbc!(Hrms_bc); pad_to_nbc!(Tp_bc); pad_to_nbc!(ang_bc); pad_to_nbc!(swl_bc)
replace!(x->isnan(x) ? 0.05 : x, Hrms_bc)
replace!(x->isnan(x) ? 6.0  : x, Tp_bc)
replace!(x->isnan(x) ? 0.0  : x, ang_bc)
replace!(x->isnan(x) ? 0.0  : x, swl_bc)

grain_sizes_m = GRAIN_CLASSES_MM .* 1e-3
fracs = build_spatial_fractions(z_init, GRAIN_CLASSES_MM)
mfc = MultifractionConfig(
    grain_sizes = grain_sizes_m,
    nlayers = 3,
    layer_thickness = 0.3,
    porosity = 0.4,
    initial_fractions = fill(1.0/length(grain_sizes_m), length(grain_sizes_m)),
    initial_fractions_spatial = fracs,
)

cfg = build_config(
    dx            = DX,
    bathymetry_x  = x_cshore,
    bathymetry_z  = copy(z_init),
    friction      = 0.003,
    timebc        = timebc,
    hrmsbc        = Hrms_bc,
    tpbc          = Tp_bc,
    wangbc        = ang_bc,
    swlbc         = swl_bc,
    options       = OptionFlags(
        iprofl = 1,
        iangle = maximum(abs, ang_bc) > 1.0 ? 1 : 0,
        iover  = 1,
        iasym  = 1,
        iroll  = 1,
    ),
    sediment      = make_sediment(d50 = 0.00025, sporo=0.4),
    multifraction = mfc,
    rcrest        = maximum(z_init),
    facSK         = 1.0,
    max_dzb_per_step = 0.05,
)

# ── 4. Run CSHORE ────────────────────────────────────────────────────────────
println("\n[3/4] Running CSHORE …")
state = initialize_state(cfg)
apply_initial_bathymetry!(state, cfg)
compute_derived_constants!(state, cfg)
for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

t_run = @elapsed begin
    for i in 1:(nbc-1)
        step_bc_window!(state, cfg, i)
    end
end
@printf("  Done in %.1f s   (%d BC windows)\n", t_run, nbc-1)

# ── 5. Extract model output ──────────────────────────────────────────────────
jm           = state.jmax[1]
x_mod_cshore = state.xb[1:jm]
z_mod        = state.zb[1:jm, 1]
xfrf_mod     = xfrf_ref .- x_mod_cshore

# Observed final profile on the same model x-grid
xfrf_obs_np1 = sv_np1.x_frf
z_obs_np1    = sv_np1.z

# Common xFRF grid for skill
x_common = collect(70.0:2.0:400.0)
function interp_to_common(xfrf_raw, z_raw, x_grid)
    ord = sortperm(xfrf_raw)
    xs = xfrf_raw[ord]; zs = z_raw[ord]
    [linear_interp(xs, zs, xi) for xi in x_grid]
end

z_obs_init_c = interp_to_common(sv_n.x_frf,   sv_n.z,      x_common)
z_obs_end_c  = interp_to_common(xfrf_obs_np1, z_obs_np1,   x_common)
z_mod_end_c  = interp_to_common(xfrf_mod,     z_mod,       x_common)

# Only compare where both obs are valid
valid = .!isnan.(z_obs_init_c) .& .!isnan.(z_obs_end_c) .& .!isnan.(z_mod_end_c)
rmse      = sqrt(mean((z_mod_end_c[valid] .- z_obs_end_c[valid]).^2))
rmse_per  = sqrt(mean((z_obs_init_c[valid] .- z_obs_end_c[valid]).^2))
bss       = 1.0 - rmse^2 / rmse_per^2

@printf("\n  RMSE       = %.3f m\n", rmse)
@printf("  RMSE_pers  = %.3f m\n", rmse_per)
@printf("  BSS        = %.3f\n",   bss)

dz_obs = z_obs_end_c .- z_obs_init_c   # observed change
dz_mod = z_mod_end_c .- z_obs_init_c   # modelled change (from same start)
err    = z_mod_end_c .- z_obs_end_c    # model − obs at end

# ── 6. Figure ────────────────────────────────────────────────────────────────
println("\n[4/4] Plotting …")
fig = CM.Figure(size=(1300, 1100), backgroundcolor=:white)

# ── panel A: profile comparison ──────────────────────────────────────────────
ax_prof = CM.Axis(fig[1, 1:2],
    xlabel = "xFRF (m)", ylabel = "Elevation (m NAVD88)",
    title  = @sprintf("Profile comparison  —  %s → %s   (RMSE=%.3f m, BSS=%.3f)",
                      DATE_START, DATE_END, rmse, bss))
# shading between init and end obs
xv = x_common[valid]
CM.band!(ax_prof, xv,
         z_obs_init_c[valid], z_obs_end_c[valid];
         color=(:steelblue, 0.12), label="Obs Δz band")
CM.lines!(ax_prof, x_common, z_obs_init_c;
          color=:steelblue, linewidth=2.0, linestyle=:dash,
          label="Obs start  $(DATE_START)")
CM.lines!(ax_prof, x_common, z_obs_end_c;
          color=:steelblue, linewidth=2.5,
          label="Obs end    $(DATE_END)")
CM.lines!(ax_prof, x_common, z_mod_end_c;
          color=:firebrick, linewidth=2.5,
          label="Model end  (CSHORE)")
CM.hlines!(ax_prof, [0.0]; color=(:black,0.3), linewidth=0.8)
CM.axislegend(ax_prof; position=:lt, labelsize=11)
CM.ylims!(ax_prof, -6.0, 4.0)

# ── panel B: bed-change error ────────────────────────────────────────────────
ax_dz = CM.Axis(fig[2, 1:2],
    xlabel = "xFRF (m)", ylabel = "Δz  (m)",
    title  = "Bed-level change and model error")
CM.hlines!(ax_dz, [0.0]; color=(:black,0.4), linewidth=0.8)
CM.lines!(ax_dz, x_common, dz_obs; color=:steelblue, linewidth=2.0, label="Obs Δz")
CM.lines!(ax_dz, x_common, dz_mod; color=:firebrick, linewidth=2.0, label="Mod Δz")
CM.lines!(ax_dz, x_common, err;    color=:darkorange, linewidth=1.5,
          linestyle=:dash, label="Error (mod−obs)")
CM.axislegend(ax_dz; position=:lt, labelsize=11)

# ── panel C: Hs forcing ──────────────────────────────────────────────────────
t_grid = collect(t0:Hour(1):t1)
t_yr   = [datetime2unix(t)/86400/365.25+1970.0 for t in t_grid[1:nbc]]
Hs_plot = Hrms_bc .* sqrt(2.0)

ax_hs = CM.Axis(fig[3, 1],
    xlabel="Date", ylabel="Hs (m)",
    title="Wave forcing (8m-array)")
CM.lines!(ax_hs, t_yr, Hs_plot; color=:navy, linewidth=1.2)
CM.ylims!(ax_hs, 0, nothing)

# ── panel D: SWL forcing ─────────────────────────────────────────────────────
ax_swl = CM.Axis(fig[3, 2],
    xlabel="Date", ylabel="SWL (m NAVD88)",
    title="Water level (Duck Pier)")
CM.lines!(ax_swl, t_yr, swl_bc[1:nbc]; color=:teal, linewidth=0.8)
CM.hlines!(ax_swl, [0.0]; color=(:black,0.4), linewidth=0.7)

# shared x-tick labels (weekly)
for ax in (ax_hs, ax_swl)
    yr_min, yr_max = extrema(t_yr)
    ticks = collect(range(floor(yr_min*52)/52, ceil(yr_max*52)/52; step=1/52))
    filter!(t -> t >= yr_min && t <= yr_max, ticks)
    tlabs = [Dates.format(Date(round(Int,y),1,1) +
                          Day(round(Int,(y-floor(y))*365)), "mm-dd")
             for y in ticks]
    ax.xticks = (ticks, tlabs)
    ax.xticklabelrotation = π/4
end

CM.Label(fig[0, 1:2],
    @sprintf("FRF Duck — y≈960 m — dunex2020 segment %s→%s   MorphFac=%.1f",
             DATE_START, DATE_END, MORPH_FACTOR),
    fontsize=16, halign=:center)

outfile = joinpath(OUTDIR, "segment_$(SEG_START)_$(SEG_END)_focus.png")
CM.save(outfile, fig; px_per_unit=2)
println("wrote $outfile")
println("Done.")
