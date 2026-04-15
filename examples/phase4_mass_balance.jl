#==============================================================================
phase4_mass_balance.jl

Demonstrates that the apparent "mass drift" seen in the Phase 3/4 smoke tests
was caused by placing the offshore BC at a depth where waves still generate
non-negligible sediment transport. With the offshore BC below the wave base
(truly deep water), the FORTRAN ADJUST mass-conservation mechanism works
correctly and mass conservation is ~0.002%/30 days.

Generates one CSV per offshore-depth case for plotting by
`phase4_mass_balance_plot.py`.
==============================================================================#

using CSHORE, Printf
using CSHORE: build_config, run_simulation!, OptionFlags, make_sediment,
              MultifractionConfig, surface_d50

outdir = joinpath(@__DIR__, "phase4_output")
mkpath(outdir)

sed = make_sediment(d50=0.3e-3)
mf  = MultifractionConfig(
    grain_sizes=[0.15e-3, 0.25e-3, 0.50e-3],
    nlayers=3, layer_thickness=0.1, porosity=0.4,
    initial_fractions=[0.3, 0.5, 0.2],
    use_size_dependent_shields=true,
)

# Four cases with progressively deeper offshore BC and longer domain
cases = [
    (name="baseline_5m",     x=collect(0.0:1.0:500.0),  z_offshore=-5.0),
    (name="deeper_20m_500",  x=collect(0.0:1.0:500.0),  z_offshore=-20.0),
    (name="long_20m_1600",   x=collect(0.0:1.0:1600.0), z_offshore=-20.0),
    (name="long_25m_2500",   x=collect(0.0:1.0:2500.0), z_offshore=-25.0),
]

days = 30
ntimes = days * 24 + 1
tbc = collect(range(0.0, days * 86400.0; length=ntimes))

summary = []
for c in cases
    z0 = range(c.z_offshore, 2.0; length=length(c.x)) |> collect
    slope = (2.0 - c.z_offshore) / (last(c.x) - first(c.x))
    cfg = build_config(
        dx=1.0, bathymetry_x=c.x, bathymetry_z=copy(z0), friction=0.002,
        timebc=tbc, tpbc=fill(8.0, ntimes),
        hrmsbc=fill(1.0, ntimes), swlbc=fill(0.0, ntimes),
        options=OptionFlags(iprofl=1), sediment=sed, multifraction=mf,
    )
    st = run_simulation!(cfg)
    jmax = st.jmax[1]
    dzb = st.zb[1:jmax, 1] .- z0[1:jmax]
    vol0 = sum(z0[1:jmax])
    drift = 100 * sum(dzb) / abs(vol0)
    @printf("%-20s slope=%.4f  L=%5.0fm  zb_off=%+.1fm  dV=%+9.5f%%  q[1]=%+.3e  d50_range=[%.3f, %.3f]\n",
        c.name, slope, last(c.x), c.z_offshore, drift, st.q_total[1],
        minimum(surface_d50(st, cfg, j) for j in 10:jmax)*1000,
        maximum(surface_d50(st, cfg, j) for j in 10:jmax)*1000)

    push!(summary, (name=c.name, x=c.x, z0=z0, st=st, drift=drift, slope=slope))

    # CSV dump for plotting
    open(joinpath(outdir, "mb_$(c.name).csv"), "w") do io
        println(io, "j,x,zb0,zb,dzb,d50,frac_f,frac_m,frac_c,qtot")
        for j in 1:jmax
            total = sum(st.bed_mass[j, 1, :])
            f = total > 0 ? st.bed_mass[j, 1, :] / total : zeros(3)
            d50s = surface_d50(st, cfg, j) * 1000
            @printf(io, "%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6e\n",
                j, c.x[j], z0[j], st.zb[j,1], st.zb[j,1]-z0[j], d50s,
                f[1], f[2], f[3], st.q_total[j])
        end
    end
end

println()
println("CSVs written to: ", outdir)
println("Plot with:  python examples/phase4_mass_balance_plot.py")
