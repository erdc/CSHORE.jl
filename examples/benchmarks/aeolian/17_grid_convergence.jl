#==============================================================================
17_grid_convergence.jl — Aeolian numerical accuracy vs grid resolution

Runs the same physical scenario at three grid spacings (dx = 0.5, 1.0,
2.0 m) and compares final dune volume, crest elevation, and beach
erosion. Tells users whether dx = 1 m is fine for engineering work or
whether finer resolution materially changes results.

Setup mirrors `08_dune_growth_20yr` but compressed to 5 yr (sufficient
to develop a substantial dune) and with 100% onshore winds (avoids the
wave-aeolian-coupling gap that bit 14_*).

Diagnostic per resolution:
  - Final dune crest elevation (m)
  - Total accumulated dune volume above contour (m³/m alongshore)
  - Max beach erosion magnitude (m)
  - Wall-clock runtime (s)

Convergence is judged by relative errors between the three resolutions.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Random
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, ContourVegetation, WindShearConfig
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# Profile builder — same shape regardless of dx
# ------------------------------------------------------------------
function build_profile(DX::Float64)
    x = collect(0.0:DX:200.0)
    z = Float64[]
    for xi in x
        zi = if xi <= 60.0
            -3.0 + 3.0 * (xi / 60.0)
        elseif xi <= 80.0
            1.0 * (xi - 60.0) / 20.0
        else
            1.0
        end
        push!(z, zi)
    end
    return x, z
end

const Z_VEG_CONTOUR = 1.0    # contour right at the back-beach elevation
const N_DAYS = 5 * 365
const SEC_PER_DAY = 86400.0

function build_winds()
    Random.seed!(20250425)              # same seed for all dx
    day_of_year = (1:N_DAYS) .% 365
    seasonal = 1.0 .+ 0.25 .* sin.(2π .* (day_of_year .- 90) ./ 365)
    sigma_w  = 5.6                      # mean ≈ 7 m/s
    u10 = Float64[]
    for d in 1:N_DAYS
        U = max(rand(), 1e-12)
        u = sigma_w * seasonal[d] * sqrt(-2 * log(U))
        push!(u10, u)
    end
    u10 .= min.(u10, 22.0)
    push!(u10, u10[end])
    wangle = [deg2rad((rand() - 0.5) * 60) for _ in 1:N_DAYS]   # ±30° onshore
    push!(wangle, wangle[end])
    return u10, wangle
end

# ------------------------------------------------------------------
# Run a single resolution
# ------------------------------------------------------------------
function run_dx(DX::Float64; u10_series, wangle_series)
    x, z0 = build_profile(DX)
    n = length(x)

    timebc = collect(0.0:SEC_PER_DAY:(N_DAYS * SEC_PER_DAY))
    ntimes = length(timebc)
    hrms_series   = fill(0.0, ntimes)
    tp_series     = fill(8.0, ntimes)
    swl_series    = fill(0.0, ntimes)
    wangbc_series = fill(0.0, ntimes)

    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = tp_series,   hrmsbc = hrms_series,
        swlbc  = swl_series,  wangbc = wangbc_series,
        w10    = u10_series,  wangle = wangle_series,
        options = OptionFlags(
            iprofl = 1, iangle = 0,
            iaeolian = 1, iwindshear = 1, iwind = 0),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 5,
            layer_thickness = 0.5, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            vegetation = ContourVegetation(z_contour = Z_VEG_CONTOUR),
            Ck = 1.8,
            saturation_length = 5.0,
            dune_decay_length = 8.0,
            deposition_shape = :triangular),
        windshear = WindShearConfig(
            shear_method = :duna_kroy,
            tau_smooth_sigma = 2.0,
            mask_bathymetry = true,
            lee_slope = 0.4),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end

    t0 = time()
    for itime in 1:(ntimes - 1)
        step_bc_window!(state, cfg, itime)
    end
    elapsed = time() - t0
    jm = state.jmax[1]
    zb_final = state.zb[1:jm, 1]
    dz = zb_final .- z0[1:jm]
    crest_z = maximum(zb_final)
    i_crest = argmax(zb_final)
    vol = sum(max.(zb_final .- Z_VEG_CONTOUR, 0.0)) * DX
    return (
        dx = DX, n = n,
        x = state.xb[1:jm],
        z0 = z0[1:jm],
        zb_final = zb_final,
        crest_z = crest_z,
        x_crest = state.xb[i_crest],
        max_erosion = -minimum(dz),
        x_erosion = state.xb[argmin(dz)],
        vol_above_contour = vol,
        elapsed = elapsed,
        loss_landward = state.ae_loss_landward,
    )
end

# ------------------------------------------------------------------
# Run the scan with a SHARED wind record (same physical event sequence)
# ------------------------------------------------------------------
u10, wangle = build_winds()

println("=== Aeolian grid convergence test ===")
println("5-yr run, mean u10 ≈ 7 m/s onshore-only, vegetation contour at z = 1.0 m\n")

results = Dict{Float64,Any}()
for dx in (2.0, 1.0, 0.5)
    println("Running dx = $(dx) m ...")
    r = run_dx(dx; u10_series = u10, wangle_series = wangle)
    results[dx] = r
    @printf("  N = %4d, elapsed = %.1f s, crest %.2f m @ x=%.1f m, vol %.2f m³/m, max erosion %.3f m\n",
            r.n, r.elapsed, r.crest_z, r.x_crest, r.vol_above_contour, r.max_erosion)
end

# ------------------------------------------------------------------
# Convergence diagnostics
# ------------------------------------------------------------------
function rel_err(coarse, fine)
    abs(coarse - fine) / max(abs(fine), 1e-12)
end

println()
println("=== Convergence (relative error vs dx = 0.5 m baseline) ===")
fine = results[0.5]
@printf("%-15s   %-12s   %-12s   %-12s\n", "metric", "dx=2 m", "dx=1 m", "dx=0.5 m")
println("─" ^ 80)
for (label, getter) in [
    ("crest z (m)",       r -> r.crest_z),
    ("dune volume (m³/m)", r -> r.vol_above_contour),
    ("max erosion (m)",   r -> r.max_erosion),
]
    v_2  = getter(results[2.0])
    v_1  = getter(results[1.0])
    v_05 = getter(fine)
    @printf("%-15s   %.3f (%4.1f%%)   %.3f (%4.1f%%)   %.3f (ref)\n",
            label,
            v_2,  100 * rel_err(v_2,  v_05),
            v_1,  100 * rel_err(v_1,  v_05),
            v_05)
end
@printf("%-15s   %.1f s          %.1f s          %.1f s\n",
        "runtime",
        results[2.0].elapsed, results[1.0].elapsed, results[0.5].elapsed)

# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1300, 800), backgroundcolor=:white)
xlo, xhi = 50.0, 130.0
case_colors = Dict(2.0 => :firebrick, 1.0 => :royalblue, 0.5 => :darkgreen)

ax_p = CM.Axis(fig[1, 1]; ylabel = "z (m)",
               title = "Final profile — three resolutions on the same wind record")
# Initial (use coarsest grid as reference)
r_ref = results[2.0]
mask_ref = (r_ref.x .>= xlo) .& (r_ref.x .<= xhi)
CM.band!(ax_p, r_ref.x[mask_ref], fill(0.0, sum(mask_ref)), r_ref.z0[mask_ref];
         color = (:tan, 0.4))
CM.lines!(ax_p, r_ref.x[mask_ref], r_ref.z0[mask_ref];
          color = :black, linewidth = 1.6, linestyle = :dash, label = "initial")
for dx in (2.0, 1.0, 0.5)
    r = results[dx]
    m = (r.x .>= xlo) .& (r.x .<= xhi)
    CM.lines!(ax_p, r.x[m], r.zb_final[m];
              color = case_colors[dx], linewidth = 1.5,
              label = @sprintf("dx = %.1f m", dx))
end
CM.xlims!(ax_p, xlo, xhi)
CM.axislegend(ax_p; position = :lt, labelsize = 9)
CM.hidexdecorations!(ax_p; grid = false)

ax_dz = CM.Axis(fig[2, 1]; xlabel = "x (m)", ylabel = "Δzb (m)",
                title = "Cumulative bed change — convergence with refinement")
for dx in (2.0, 1.0, 0.5)
    r = results[dx]
    dz = r.zb_final .- r.z0
    m = (r.x .>= xlo) .& (r.x .<= xhi)
    CM.lines!(ax_dz, r.x[m], dz[m];
              color = case_colors[dx], linewidth = 1.5,
              label = @sprintf("dx = %.1f m", dx))
end
CM.hlines!(ax_dz, [0.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.xlims!(ax_dz, xlo, xhi)
CM.axislegend(ax_dz; position = :lt, labelsize = 9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_grid_convergence.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
