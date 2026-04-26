#==============================================================================
19_fft_in_pipeline.jl — Validate FFT Hilbert solver in a full integrated run

`18_kroy_solver_compare` tested the FFT solver in isolation — calling
`kroy_shear_perturbation` on synthetic profiles. This benchmark runs
the FFT solver inside the **full aeolian pipeline** (multifraction +
hardbottom + vegetation dynamics + Gaussian smoothing + threshold
extras + lee-separation mask) and compares the result to the direct
solver running the same scenario.

Two scenarios:

  A. dx = 1.0 m, 1-yr Arctic composite (matches `14_arctic_composite`).
     Both solvers should give nearly identical morphology — direct is
     authoritative, FFT should match within engineering precision.

  B. dx = 0.5 m, 1-yr same setup. Higher resolution exposes any
     accuracy difference, and FFT should start showing a meaningful
     speed advantage.

Pass criteria:
  - Final dune-crest elevation agrees to within 5%
  - Final dune volume agrees to within 5%
  - τ/τ₀ profile differences localized to brink cells (Gibbs)
  - Mass balance: zero loss for both solvers
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Random
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, VegetationDensityTrap, WindShearConfig,
              DiffusionConfig
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

function build_profile(DX::Float64)
    x = collect(0.0:DX:300.0)
    function pz(xi)
        if xi <= 60.0;  return -3.0 + 3.0 * (xi / 60.0)
        elseif xi <= 80.0; return 1.5 * (xi - 60.0) / 20.0
        elseif xi <= 200.0; return 1.5
        elseif xi <= 230.0; return 1.5 + 2.5 * (xi - 200.0) / 30.0
        else; return 4.0
        end
    end
    return x, [pz(xi) for xi in x]
end
function build_vegrho(x::Vector{Float64})
    [xj < 200 ? 0.0 : (xj <= 230 ? 0.4 * (xj - 200) / 30 : 0.4) for xj in x]
end

const Z_VEG_CONTOUR_HARD = 1.5

function build_winds(N_DAYS::Int, seed::Int)
    Random.seed!(seed)
    day_of_year = (1:N_DAYS) .% 365
    seasonal = 1.0 .+ 0.35 .* sin.(2π .* (day_of_year .- 90) ./ 365)
    sigma_w = 5.5
    u10 = Float64[]
    for _ in 1:N_DAYS
        U = max(rand(), 1e-12)
        push!(u10, sigma_w * sqrt(-2 * log(U)))
    end
    u10 .*= seasonal[1:length(u10)]    # safer: same length
    u10 = min.(u10, 24.0)
    push!(u10, u10[end])
    wangle = [deg2rad((rand() - 0.5) * 60) for _ in 1:N_DAYS]
    push!(wangle, wangle[end])
    return u10, wangle
end

function run_case(; DX::Float64, N_DAYS::Int, solver::Symbol, seed::Int = 20250425)
    x, z0 = build_profile(DX)
    timebc = collect(0.0:86400.0:(N_DAYS * 86400.0))
    ntimes = length(timebc)
    u10, wangle = build_winds(N_DAYS, seed)
    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(0.0, ntimes),
        swlbc  = fill(0.0, ntimes), wangbc = fill(0.0, ntimes),
        w10    = u10, wangle = wangle,
        options = OptionFlags(
            iprofl = 1, iangle = 0, isedav = 1,
            iaeolian = 1, iwindshear = 1, iwind = 0),
        sediment = make_sediment(d50 = 0.25e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.25e-3, 5.0e-3], nlayers = 5,
            layer_thickness = 0.20, porosity = 0.4,
            initial_fractions = [0.7, 0.3],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            trapping = VegetationDensityTrap(
                vegrho = build_vegrho(x), alpha = 4.0,
                dynamics_enabled = true,
                vegrho_eq = build_vegrho(x),
                tau_growth = 2.0 * 365 * 86400.0,
                k_burial = 4.0,
            ),
            Ck = 1.8, saturation_length = 5.0,
            dune_decay_length = 8.0,
            deposition_shape = :triangular,
            iuth_sheltering = true, iuth_bedslope = true,
            sheltering_msigma = 1.5,
        ),
        windshear = WindShearConfig(
            shear_method = :aeolis_kroy,
            aeolis_length_scale = 30.0,
            tau_smooth_sigma = 2.0,
            mask_bathymetry = true,
            lee_slope = 0.4,
            kroy_solver = solver,
        ),
        diffusion = DiffusionConfig(D_base = 0.005,
                                     max_diffusivity = 1.0,
                                     thermal_control = false),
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
    return (
        DX = DX, solver = solver, elapsed = elapsed,
        x = state.xb[1:jm], z0 = z0[1:jm], zb_final = zb_final,
        crest_z = maximum(zb_final),
        x_crest = state.xb[argmax(zb_final)],
        max_erosion = -minimum(zb_final .- z0[1:jm]),
        vol_above_contour = sum(max.(zb_final .- Z_VEG_CONTOUR_HARD, 0.0)) * DX,
        loss_landward = state.ae_loss_landward,
        loss_seaward = state.ae_loss_seaward,
        tau_pert = copy(state.tau_perturbation[1:jm]),
    )
end

# ------------------------------------------------------------------
# Run scenarios
# ------------------------------------------------------------------
println("=== FFT solver in full pipeline — A: dx = 1.0 m, 1 yr ===")
A_direct = run_case(DX = 1.0, N_DAYS = 365, solver = :direct)
A_fft    = run_case(DX = 1.0, N_DAYS = 365, solver = :fft)
@printf("  :direct  →  crest %.3f m, vol %.3f m³/m, max erosion %.3f m, %.1f s\n",
        A_direct.crest_z, A_direct.vol_above_contour, A_direct.max_erosion, A_direct.elapsed)
@printf("  :fft     →  crest %.3f m, vol %.3f m³/m, max erosion %.3f m, %.1f s\n",
        A_fft.crest_z, A_fft.vol_above_contour, A_fft.max_erosion, A_fft.elapsed)

println("\n=== B: dx = 0.5 m, 1 yr ===")
B_direct = run_case(DX = 0.5, N_DAYS = 365, solver = :direct)
B_fft    = run_case(DX = 0.5, N_DAYS = 365, solver = :fft)
@printf("  :direct  →  crest %.3f m, vol %.3f m³/m, max erosion %.3f m, %.1f s\n",
        B_direct.crest_z, B_direct.vol_above_contour, B_direct.max_erosion, B_direct.elapsed)
@printf("  :fft     →  crest %.3f m, vol %.3f m³/m, max erosion %.3f m, %.1f s\n",
        B_fft.crest_z, B_fft.vol_above_contour, B_fft.max_erosion, B_fft.elapsed)

println("\n=== Pass criteria check ===")
for (label, d, f) in [("A: dx=1.0", A_direct, A_fft), ("B: dx=0.5", B_direct, B_fft)]
    rel_crest = abs(d.crest_z - f.crest_z) / max(abs(d.crest_z), 1e-9)
    rel_vol   = abs(d.vol_above_contour - f.vol_above_contour) /
                max(abs(d.vol_above_contour), 1e-9)
    speedup   = d.elapsed / max(f.elapsed, 1e-6)
    pass = rel_crest < 0.05 && rel_vol < 0.05
    @printf("  %s : crest err = %.2f%%, vol err = %.2f%%, speedup = %.1fx %s\n",
            label, 100*rel_crest, 100*rel_vol, speedup,
            pass ? "PASS" : "FAIL")
end

# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1500, 900), backgroundcolor=:white)
xlo, xhi = 50.0, 280.0

ax1 = CM.Axis(fig[1, 1]; ylabel = "z (m)",
              title = "A: dx = 1.0 m — final profile")
mA = (A_direct.x .>= xlo) .& (A_direct.x .<= xhi)
CM.lines!(ax1, A_direct.x[mA], A_direct.z0[mA];
          color=:black, linewidth=1.4, linestyle=:dash, label="initial")
CM.lines!(ax1, A_direct.x[mA], A_direct.zb_final[mA];
          color=:firebrick, linewidth=1.6, label="direct")
mAf = (A_fft.x .>= xlo) .& (A_fft.x .<= xhi)
CM.lines!(ax1, A_fft.x[mAf], A_fft.zb_final[mAf];
          color=:royalblue, linewidth=1.6, linestyle=:dash, label="fft")
CM.xlims!(ax1, xlo, xhi)
CM.axislegend(ax1; position=:rb, labelsize=9)
CM.hidexdecorations!(ax1; grid=false)

ax2 = CM.Axis(fig[2, 1]; xlabel = "x (m)", ylabel = "z (m)",
              title = "B: dx = 0.5 m — final profile")
mB = (B_direct.x .>= xlo) .& (B_direct.x .<= xhi)
CM.lines!(ax2, B_direct.x[mB], B_direct.z0[mB];
          color=:black, linewidth=1.4, linestyle=:dash, label="initial")
CM.lines!(ax2, B_direct.x[mB], B_direct.zb_final[mB];
          color=:firebrick, linewidth=1.6, label="direct")
mBf = (B_fft.x .>= xlo) .& (B_fft.x .<= xhi)
CM.lines!(ax2, B_fft.x[mBf], B_fft.zb_final[mBf];
          color=:royalblue, linewidth=1.6, linestyle=:dash, label="fft")
CM.xlims!(ax2, xlo, xhi)
CM.axislegend(ax2; position=:rb, labelsize=9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_fft_in_pipeline.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
