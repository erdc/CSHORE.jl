#==============================================================================
11_hardbottom.jl — Aeolian transport over a hardbottom layer

Validates that the IAEOLIAN=1 path respects state.zb_hard (revetment,
bedrock, permafrost active-layer base, etc.). Three configurations on
the same beach + wind:

  A. No hardbottom (ISEDAV=0)              — beach erodes freely
  B. Hardbottom 0.3 m below initial bed     — erosion stops at hardbottom
  C. Hardbottom 0.05 m below initial bed    — strong limit; tiny dune

Setup: same dune-building scenario as 08_dune_growth_20yr but compressed
into a 5-year run with constant 14 m/s onshore wind to drive a clear
erosion signal. Vegetation contour at +1.5 m so a dune does form
landward; we want to see the *seaward* beach-toe erosion stop at the
hardbottom while the dune keeps building landward.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, ContourVegetation, WindShearConfig
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

DX = 1.0
x = collect(0.0:DX:200.0)
function profile_z(xi)
    if xi <= 60.0;  return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0; return 1.0 * (xi - 60.0) / 20.0
    else; return 1.0
    end
end
z0 = [profile_z(xi) for xi in x]

# 5 years, daily wind windows
N_DAYS = 5 * 365
SECONDS_PER_DAY = 86400.0
timebc = collect(0.0:SECONDS_PER_DAY:(N_DAYS * SECONDS_PER_DAY))
ntimes = length(timebc)
u10_series    = fill(14.0, ntimes)              # constant strong onshore wind
wangle_series = fill(0.0,  ntimes)              # shore-normal
hrms_series   = fill(0.0,  ntimes)
tp_series     = fill(8.0,  ntimes)
swl_series    = fill(0.0,  ntimes)
wangbc_series = fill(0.0,  ntimes)

function run_case(; label::String, hard_offset::Float64, isedav::Int)
    # Build a hardbottom array offset below the initial bed.
    # Sentinel -Inf where there's no hardbottom (the offshore shoreface).
    hard_z = fill(-Inf, length(x))
    if hard_offset > -Inf
        for j in eachindex(x)
            if x[j] >= 60                       # only on the dry-beach side
                hard_z[j] = z0[j] - hard_offset
            end
        end
    end
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        hardbottom_z = hard_z,
        friction = 0.003,
        timebc = timebc,
        tpbc   = tp_series,   hrmsbc = hrms_series,
        swlbc  = swl_series,  wangbc = wangbc_series,
        w10    = u10_series,  wangle = wangle_series,
        options = OptionFlags(
            iprofl = 1, iangle = 0, isedav = isedav,
            iaeolian = 1, iwindshear = 0, iwind = 0),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 5,
            layer_thickness = 0.5, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = ContourVegetation(z_contour = NaN),     # bypass to landward edge
            Ck = 1.8, saturation_length = 5.0,
            dune_decay_length = 5.0,
            deposition_shape = :exponential),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes - 1); step_bc_window!(state, cfg, itime); end
    jm = state.jmax[1]
    return (
        label = label,
        hard_offset = hard_offset,
        x = state.xb[1:jm],
        z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        zb_hard  = state.zb_hard[1:jm, 1],
        loss_landward = state.ae_loss_landward,
    )
end

cases = [
    run_case(label = "A. ISEDAV=0  (no hardbottom)",          hard_offset = -Inf, isedav = 0),
    run_case(label = "B. Hardbottom 0.30 m below initial",    hard_offset = 0.30,  isedav = 1),
    run_case(label = "C. Hardbottom 0.05 m below initial",    hard_offset = 0.05,  isedav = 1),
]

println("=== Aeolian hardbottom test (5 yr, u10 = 14 m/s onshore) ===")
@printf("%-50s   %12s   %12s   %14s\n",
        "case", "max erosion", "min zb-zhard", "loss landward")
println("─"^110)
for c in cases
    dz = c.zb_final .- c.z0
    valid = findall(isfinite, c.zb_hard)
    minH = isempty(valid) ? Inf : minimum(c.zb_final[valid] .- c.zb_hard[valid])
    @printf("%-50s   %+10.4f   %+10.4f   %12.3f m³/m\n",
            c.label, minimum(dz), minH, c.loss_landward)
end

# Plot
fig = CM.Figure(size=(1300, 900), backgroundcolor=:white)
xlo, xhi = 50.0, 150.0
case_colors = (:gray, :firebrick, :darkblue)

ax_p = CM.Axis(fig[1, 1]; ylabel = "z (m)",
               title = "Profile after 5 yr — hardbottom limits erosion")
mask = (x .>= xlo) .& (x .<= xhi)
CM.lines!(ax_p, x[mask], z0[mask]; color = :black, linewidth = 1.6,
          linestyle = :dash, label = "initial")
for (i, c) in enumerate(cases)
    m = (c.x .>= xlo) .& (c.x .<= xhi)
    CM.lines!(ax_p, c.x[m], c.zb_final[m];
              color = case_colors[i], linewidth = 1.8, label = c.label)
    if c.hard_offset > -Inf
        valid_mask = isfinite.(c.zb_hard) .& m
        if any(valid_mask)
            CM.lines!(ax_p, c.x[valid_mask], c.zb_hard[valid_mask];
                      color = case_colors[i], linewidth = 0.8, linestyle = :dot,
                      label = nothing)
        end
    end
end
CM.xlims!(ax_p, xlo, xhi)
CM.axislegend(ax_p; position = :rt, labelsize = 9)
CM.hidexdecorations!(ax_p; grid = false)

ax_dz = CM.Axis(fig[2, 1]; xlabel = "x (m)", ylabel = "Δzb (m)",
                title = "Bed change — sand depth above hardbottom limits how much sand can be eroded")
for (i, c) in enumerate(cases)
    dz = c.zb_final .- c.z0
    m = (c.x .>= xlo) .& (c.x .<= xhi)
    CM.lines!(ax_dz, c.x[m], dz[m];
              color = case_colors[i], linewidth = 1.8, label = c.label)
end
CM.hlines!(ax_dz, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_dz, xlo, xhi)
CM.axislegend(ax_dz; position = :lb, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_hardbottom.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
