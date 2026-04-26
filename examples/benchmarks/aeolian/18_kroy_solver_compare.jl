#==============================================================================
18_kroy_solver_compare.jl — Direct vs FFT Hilbert solvers for the Kroy shear

Validates that the new `:fft` solver produces τ/τ₀ profiles that match
the existing `:direct` (O(N²)) solver to engineering precision, and
documents the runtime crossover where FFT becomes worthwhile.

Three diagnostics:

  (1) **Numerical agreement** on a clean smooth bed (Gaussian dune
      and asymmetric stoss/lee dune). Both solvers should give the
      same τ/τ₀ profile within rounding.

  (2) **Smoothing requirement check**. The discrete Hilbert transform
      can amplify grid-scale noise in ∂z/∂x — the existing
      `tau_smooth_sigma` Gaussian smoothing was added to suppress
      sub-meter spikes from the direct solver. The FFT solver uses
      even-symmetric reflection at the boundaries to avoid Gibbs
      ringing, so it shouldn't need MORE smoothing than the direct
      one. We check by comparing peak τ/τ₀ values with σ = 0 (no
      smoothing) for both solvers.

  (3) **Runtime scaling**. Sweep N = 100, 200, 400, 800, 1600 cells
      and compare wall-clock time per Hilbert call. The direct
      solver should show O(N²) scaling; the FFT solver should be
      O(N log N).

==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf
using CSHORE: kroy_shear_perturbation
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

# ------------------------------------------------------------------
# (1) Numerical agreement on smooth dunes
# ------------------------------------------------------------------
function gaussian_dune(N::Int)
    x = collect(range(0.0, 200.0, length = N))
    z = [5.0 * exp(-((xi - 100.0) / 15.0)^2) for xi in x]
    return x, z
end
function asymmetric_dune(N::Int)
    x = collect(range(0.0, 200.0, length = N))
    z = Float64[]
    for xi in x
        zi = if xi < 80; 0.0
        elseif xi < 120; 5.0 * (xi - 80.0) / 40.0    # 1:8 stoss
        elseif xi < 130; 5.0 * (130.0 - xi) / 10.0   # 1:2 slip face
        else; 0.0
        end
        push!(z, zi)
    end
    return x, z
end

println("=== Direct vs FFT Hilbert agreement (no smoothing) ===\n")
for (label, builder) in [
    ("Symmetric Gaussian dune", N -> gaussian_dune(N)),
    ("Asymmetric stoss/lee dune", N -> asymmetric_dune(N)),
]
    for N in (101, 401)
        x, z = builder(N)
        tau_d = kroy_shear_perturbation(x, z; alpha=3.0, beta=0.2, solver=:direct)
        tau_f = kroy_shear_perturbation(x, z; alpha=3.0, beta=0.2, solver=:fft)
        max_abs = maximum(abs.(tau_d .- tau_f))
        rel_at_peak = max_abs / max(maximum(tau_d), 1e-9)
        @printf("%-30s  N = %4d   max|Δτ/τ₀| = %.4f  (%.1f%% of peak)\n",
                label, N, max_abs, 100 * rel_at_peak)
    end
end

# ------------------------------------------------------------------
# (2) Smoothing requirement: do the FFT and direct solvers introduce
# different levels of grid-scale noise on a noisy realistic profile?
# ------------------------------------------------------------------
println("\n=== Solver noise on a realistic-noise dune (no smoothing) ===")
N_noise = 401
x_n  = collect(range(0.0, 200.0, length = N_noise))
# Asymmetric dune + small white-noise perturbation (1% of dune height)
import Random
Random.seed!(42)
z_n  = [5.0 * exp(-((xi - 110.0) / 20.0)^2) + 0.05 * randn() for xi in x_n]
tau_d = kroy_shear_perturbation(x_n, z_n; alpha=3.0, beta=0.2, solver=:direct)
tau_f = kroy_shear_perturbation(x_n, z_n; alpha=3.0, beta=0.2, solver=:fft)
@printf("  direct: max τ = %.3f, min τ = %.3f, peak-to-peak high-k = %.3f\n",
        maximum(tau_d), minimum(tau_d),
        maximum(tau_d) - minimum(tau_d))
@printf("  fft:    max τ = %.3f, min τ = %.3f, peak-to-peak high-k = %.3f\n",
        maximum(tau_f), minimum(tau_f),
        maximum(tau_f) - minimum(tau_f))

# ------------------------------------------------------------------
# (3) Runtime scaling
# ------------------------------------------------------------------
println("\n=== Runtime scaling (per Hilbert call, 100 trials averaged) ===")
sizes = (100, 200, 400, 800, 1600, 3200)
n_trials = 100
println(@sprintf("%5s  %12s  %12s  %s", "N", "direct (ms)", "fft (ms)", "speedup"))
println("─" ^ 50)
direct_ms = Float64[]; fft_ms = Float64[]
for N in sizes
    x, z = gaussian_dune(N)
    # Warmup
    kroy_shear_perturbation(x, z; alpha=3.0, beta=0.2, solver=:direct)
    kroy_shear_perturbation(x, z; alpha=3.0, beta=0.2, solver=:fft)
    # Direct
    t0 = time()
    for _ in 1:n_trials
        kroy_shear_perturbation(x, z; alpha=3.0, beta=0.2, solver=:direct)
    end
    td = 1000 * (time() - t0) / n_trials
    # FFT
    t0 = time()
    for _ in 1:n_trials
        kroy_shear_perturbation(x, z; alpha=3.0, beta=0.2, solver=:fft)
    end
    tf = 1000 * (time() - t0) / n_trials
    push!(direct_ms, td); push!(fft_ms, tf)
    @printf("%5d  %12.3f  %12.3f  %5.1fx\n", N, td, tf, td/max(tf, 1e-6))
end

# ------------------------------------------------------------------
# Plot
# ------------------------------------------------------------------
fig = CM.Figure(size=(1500, 800), backgroundcolor=:white)

# (a) τ/τ₀ on the asymmetric dune
ax_a = CM.Axis(fig[1, 1]; ylabel = "τ/τ₀",
               title = "Asymmetric dune (N=401) — direct vs FFT")
x_a, z_a = asymmetric_dune(401)
tau_d = kroy_shear_perturbation(x_a, z_a; alpha=3.0, beta=0.2, solver=:direct)
tau_f = kroy_shear_perturbation(x_a, z_a; alpha=3.0, beta=0.2, solver=:fft)
CM.lines!(ax_a, x_a, tau_d; color = :firebrick, linewidth = 1.8, label = ":direct")
CM.lines!(ax_a, x_a, tau_f; color = :royalblue, linewidth = 1.8,
          linestyle = :dash, label = ":fft")
CM.hlines!(ax_a, [1.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.axislegend(ax_a; position = :rt, labelsize = 9)
CM.hidexdecorations!(ax_a; grid = false)

# (b) noisy bed comparison
ax_b = CM.Axis(fig[2, 1]; xlabel = "x (m)", ylabel = "τ/τ₀",
               title = "Noisy bed (white-noise added) — solver noise comparison")
tau_d = kroy_shear_perturbation(x_n, z_n; alpha=3.0, beta=0.2, solver=:direct)
tau_f = kroy_shear_perturbation(x_n, z_n; alpha=3.0, beta=0.2, solver=:fft)
CM.lines!(ax_b, x_n, tau_d; color = :firebrick, linewidth = 1.0, label = ":direct")
CM.lines!(ax_b, x_n, tau_f; color = :royalblue, linewidth = 1.0,
          linestyle = :dash, label = ":fft")
CM.hlines!(ax_b, [1.0]; color = :black, linewidth = 0.4, linestyle = :dot)
CM.axislegend(ax_b; position = :rt, labelsize = 9)

# (c) scaling
ax_c = CM.Axis(fig[1, 2]; xlabel = "N", ylabel = "ms / Hilbert call",
               title = "Runtime scaling — O(N²) vs O(N log N)",
               xscale = log10, yscale = log10)
CM.lines!(ax_c, collect(sizes), direct_ms; color = :firebrick,
          linewidth = 1.8, label = ":direct (O(N²))")
CM.scatter!(ax_c, collect(sizes), direct_ms; color = :firebrick, markersize = 8)
CM.lines!(ax_c, collect(sizes), fft_ms; color = :royalblue,
          linewidth = 1.8, label = ":fft (O(N log N))")
CM.scatter!(ax_c, collect(sizes), fft_ms; color = :royalblue, markersize = 8)
CM.axislegend(ax_c; position = :lt, labelsize = 9)

# (d) speedup
ax_d = CM.Axis(fig[2, 2]; xlabel = "N", ylabel = "speedup (direct / fft)",
               title = "Crossover", xscale = log10)
speedup = direct_ms ./ max.(fft_ms, 1e-9)
CM.lines!(ax_d, collect(sizes), speedup; color = :darkgreen, linewidth = 1.8)
CM.scatter!(ax_d, collect(sizes), speedup; color = :darkgreen, markersize = 8)
CM.hlines!(ax_d, [1.0]; color = :gray, linewidth = 0.4, linestyle = :dash)

CM.rowgap!(fig.layout, 5)
CM.colgap!(fig.layout, 8)
outpath = joinpath(OUTDIR, "benchmark_aeolian_kroy_solver_compare.png")
CM.save(outpath, fig; px_per_unit = 2)
println("\nSaved figure: $outpath")
