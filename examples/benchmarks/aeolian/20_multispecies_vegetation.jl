#==============================================================================
20_multispecies_vegetation.jl — GenVeg-inspired multi-species vegetation trap

Demonstrates the new `MultiSpeciesVegetationTrap` that distinguishes
biomass from cover and supports multiple plant functional types
(dune-grass / shrub / forb), inspired by ERDC's GenVeg / Landlab work.

Key idea: a single-density trap (`VegetationDensityTrap`) collapses
plant-functional-type differences into one number, hiding the fact that
e.g. a brittle forb and a burial-tolerant grass at the same surface
density behave very differently when buried by aeolian sand. The new
multi-species trap evolves per-species biomass independently and
aggregates trap efficiency across species.

Three configurations on the same 1-yr Arctic-style scenario:

  A. dune-grass only       — burial-tolerant pioneer (`k_burial = 1`,
                              τ_growth = 1 yr); should re-establish
                              after burial.
  B. forb only             — brittle annual (`k_burial = 5`,
                              τ_growth = 6 mo); fast turnover but
                              easily killed.
  C. dune-grass + forb mix — combined trap; species lifecycles
                              compete spatially.

Diagnostics: per-species final biomass profile, total cover profile,
and aggregate trap-efficiency profile.
==============================================================================#

import Pkg; Pkg.activate(joinpath(@__DIR__, "..", "..", ".."), io=devnull)
using CSHORE, Printf, Random
using CSHORE: build_config, OptionFlags, make_sediment, MultifractionConfig,
              initialize_state, apply_initial_bathymetry!,
              compute_derived_constants!, compute_bed_slope!, step_bc_window!,
              AeolianConfig, MultiSpeciesVegetationTrap, VegetationSpecies,
              species_dune_grass, species_shrub, species_forb,
              WindShearConfig
const CM = CSHORE.CairoMakie

const OUTDIR = joinpath(@__DIR__, "..", "output")
mkpath(OUTDIR)

DX = 1.0
x = collect(0.0:DX:200.0)
function profile_z(xi)
    if xi <= 60.0;  return -3.0 + 3.0 * (xi / 60.0)
    elseif xi <= 80.0; return 1.5 * (xi - 60.0) / 20.0
    else; return 1.5
    end
end
z0 = [profile_z(xi) for xi in x]

# Equilibrium-biomass map: vegetation lives x ≥ 100 m only (back-beach)
function build_biomass_eq(x::Vector{Float64}, sp::VegetationSpecies)
    n = length(x)
    Beq = zeros(n)
    for (j, xj) in enumerate(x)
        if xj >= 100
            Beq[j] = sp.biomass_eq
        end
    end
    return Beq
end

const N_DAYS = 1 * 365
const SEC_PER_DAY = 86400.0

# Wind: same as 14 — strong onshore, seasonal modulation
function build_winds(seed::Int = 20251102)
    Random.seed!(seed)
    day_of_year = (1:N_DAYS) .% 365
    seasonal = 1.0 .+ 0.35 .* sin.(2π .* (day_of_year .- 90) ./ 365)
    sigma_w = 5.5
    u10 = Float64[]
    for d in 1:N_DAYS
        U = max(rand(), 1e-12)
        push!(u10, sigma_w * seasonal[d] * sqrt(-2 * log(U)))
    end
    u10 = min.(u10, 24.0)
    push!(u10, u10[end])
    wangle = [deg2rad((rand() - 0.5) * 60) for _ in 1:N_DAYS]
    push!(wangle, wangle[end])
    return u10, wangle
end

function run_case(; label::String, species::Vector{VegetationSpecies})
    nspecies = length(species)
    n = length(x)
    biomass = zeros(n, nspecies)
    biomass_eq = zeros(n, nspecies)
    for s in 1:nspecies
        Beq = build_biomass_eq(x, species[s])
        biomass[:, s] = Beq
        biomass_eq[:, s] = Beq
    end
    timebc = collect(0.0:SEC_PER_DAY:(N_DAYS * SEC_PER_DAY))
    ntimes = length(timebc)
    u10, wangle = build_winds()

    cfg = build_config(
        dx = DX, bathymetry_x = x, bathymetry_z = copy(z0),
        friction = 0.003,
        timebc = timebc,
        tpbc   = fill(8.0, ntimes), hrmsbc = fill(0.0, ntimes),
        swlbc  = fill(0.0, ntimes), wangbc = fill(0.0, ntimes),
        w10    = u10, wangle = wangle,
        options = OptionFlags(iprofl=1, iangle=0,
                              iaeolian=1, iwindshear=1, iwind=0),
        sediment = make_sediment(d50 = 0.3e-3),
        multifraction = MultifractionConfig(
            grain_sizes = [0.3e-3], nlayers = 3,
            layer_thickness = 0.3, porosity = 0.4,
            initial_fractions = [1.0],
            transport_formula = :size_adaptive),
        aeolian = AeolianConfig(
            trapping = MultiSpeciesVegetationTrap(
                species = species,
                biomass = biomass,
                biomass_eq = biomass_eq,
                dynamics_enabled = true,
            ),
            Ck = 1.8, saturation_length = 5.0,
            dune_decay_length = 8.0,
            deposition_shape = :triangular,
        ),
        windshear = WindShearConfig(
            tau_smooth_sigma = 2.0,
            mask_bathymetry = true,
            lee_slope = 0.4,
        ),
    )
    state = initialize_state(cfg); apply_initial_bathymetry!(state, cfg)
    compute_derived_constants!(state, cfg)
    for l in 1:cfg.options.iline; compute_bed_slope!(state, cfg, l); end
    for itime in 1:(ntimes - 1)
        step_bc_window!(state, cfg, itime)
    end
    jm = state.jmax[1]
    trap = cfg.aeolian.trapping
    return (
        label = label,
        species = species,
        x = state.xb[1:jm],
        z0 = z0[1:jm],
        zb_final = state.zb[1:jm, 1],
        biomass_final = copy(trap.biomass[1:jm, :]),
        biomass_init = build_biomass_eq.(Ref(x[1:jm]), species),
        loss_landward = state.ae_loss_landward,
    )
end

case_grass = run_case(label = "A. dune-grass only",
                      species = [species_dune_grass()])
case_forb  = run_case(label = "B. forb only",
                      species = [species_forb()])
case_mix   = run_case(label = "C. grass + forb mix",
                      species = [species_dune_grass(), species_forb()])

println("=== Multi-species vegetation trap, 1-yr Arctic-style run ===\n")
for c in (case_grass, case_forb, case_mix)
    dz = c.zb_final .- c.z0
    @printf("%-30s  max accretion = %+.3f m  loss landward = %.3f m³/m\n",
            c.label, maximum(dz), c.loss_landward)
end

# Per-species end-of-run biomass at probe x=102 m (right where the
# heaviest burial happens — at the seaward edge of the vegetated zone).
i_probe = findfirst(xi -> xi >= 102.0, case_grass.x)
println("\nFinal biomass at probe x = 102 m (in the burial zone):")
for c in (case_grass, case_forb, case_mix)
    Bvec = c.biomass_final[i_probe, :]
    Beq_vec = [sp.biomass_eq for sp in c.species]
    Bstr = join([@sprintf("%s = %.3f (eq %.3f)",
                          c.species[s].name, Bvec[s], Beq_vec[s])
                 for s in 1:length(c.species)], ", ")
    @printf("  %-25s  %s\n", c.label, Bstr)
end

# Plot
fig = CM.Figure(size=(1500, 1000), backgroundcolor=:white)

# Top: profiles
ax_p = CM.Axis(fig[1, 1]; ylabel = "z (m)",
               title = "Final profile after 1 yr — three species configurations")
CM.lines!(ax_p, x, z0; color=:black, linewidth=1.5,
          linestyle=:dash, label="initial")
case_colors = (:firebrick, :goldenrod, :darkblue)
for (i, c) in enumerate((case_grass, case_forb, case_mix))
    CM.lines!(ax_p, c.x, c.zb_final; color=case_colors[i],
              linewidth=1.8, label=c.label)
end
CM.xlims!(ax_p, 50, 200)
CM.axislegend(ax_p; position=:rt, labelsize=9)
CM.hidexdecorations!(ax_p; grid=false)

# Middle: biomass profiles
ax_b = CM.Axis(fig[2, 1]; ylabel = "Biomass (kg/m²)",
               title = "Per-species biomass — burial response differs")
species_colors = (:darkgreen, :goldenrod, :tomato)
for (i, c) in enumerate((case_grass, case_forb, case_mix))
    for (s, sp) in enumerate(c.species)
        CM.lines!(ax_b, c.x, c.biomass_final[:, s];
                  color = case_colors[i], linewidth = 1.5,
                  linestyle = sp.name == "dune_grass" ? :solid : :dash,
                  label = "$(c.label) — $(sp.name)")
    end
end
CM.xlims!(ax_b, 50, 200)
CM.ylims!(ax_b, -0.05, 1.2)
CM.axislegend(ax_b; position=:rt, labelsize=8)
CM.hidexdecorations!(ax_b; grid=false)

# Bottom: bed change
ax_dz = CM.Axis(fig[3, 1]; xlabel = "x (m)", ylabel = "Δzb (m)",
                title = "Bed change — burial-tolerant grass produces taller dune than brittle forb")
for (i, c) in enumerate((case_grass, case_forb, case_mix))
    dz = c.zb_final .- c.z0
    CM.lines!(ax_dz, c.x, dz; color=case_colors[i],
              linewidth=1.8, label=c.label)
end
CM.hlines!(ax_dz, [0.0]; color=:black, linewidth=0.4, linestyle=:dot)
CM.xlims!(ax_dz, 50, 200)
CM.axislegend(ax_dz; position=:rt, labelsize=9)

CM.rowgap!(fig.layout, 5)
outpath = joinpath(OUTDIR, "benchmark_aeolian_multispecies.png")
CM.save(outpath, fig; px_per_unit=2)
println("\nSaved figure: $outpath")
