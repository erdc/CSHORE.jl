#==============================================================================
phase4_multifraction.jl

Runs a 30-day multifraction morphodynamic simulation with 3 grain sizes
([0.15, 0.25, 0.50] mm) and dumps CSV files for plotting. Companion plot
script: `phase4_multifraction_plot.py`.

Usage:
    julia --project=. examples/phase4_multifraction.jl
==============================================================================#

using CSHORE, Printf
using CSHORE: build_config, run_simulation!, OptionFlags, make_sediment,
              MultifractionConfig, surface_d50

x  = collect(0.0:1.0:500.0)
z0 = range(-5.0, 2.0; length=length(x)) |> collect
sed = make_sediment(d50=0.3e-3)
mf  = MultifractionConfig(
    grain_sizes=[0.15e-3, 0.25e-3, 0.50e-3],
    nlayers=3, layer_thickness=0.1, porosity=0.4,
    initial_fractions=[0.3, 0.5, 0.2],
    use_size_dependent_shields=true,
)

function run_days(ndays)
    ntimes = ndays * 24 + 1
    tbc = collect(range(0.0, ndays * 86400.0; length=ntimes))
    cfg = build_config(
        dx=1.0, bathymetry_x=x, bathymetry_z=copy(z0), friction=0.002,
        timebc=tbc,
        tpbc=fill(8.0, ntimes),
        hrmsbc=fill(1.0, ntimes),
        swlbc=fill(0.0, ntimes),
        options=OptionFlags(iprofl=1),
        sediment=sed,
        multifraction=mf,
    )
    return cfg, run_simulation!(cfg)
end

outdir = joinpath(@__DIR__, "phase4_output")
mkpath(outdir)

for d in [1, 7, 14, 30]
    cfg, st = run_days(d)
    jmax = st.jmax[1]
    nf = 3
    open(joinpath(outdir, "multifrac_$(d)d.csv"), "w") do io
        println(io, "j,x,zb0,zb,dzb,d50_surface," *
                    "frac_015,frac_025,frac_050," *
                    "qbx_015,qbx_025,qbx_050," *
                    "qsx_015,qsx_025,qsx_050")
        for j in 1:jmax
            total = sum(st.bed_mass[j, 1, :])
            f1 = total > 0 ? st.bed_mass[j,1,1]/total : 0.0
            f2 = total > 0 ? st.bed_mass[j,1,2]/total : 0.0
            f3 = total > 0 ? st.bed_mass[j,1,3]/total : 0.0
            d50s = surface_d50(st, cfg, j) * 1000  # mm
            @printf(io, "%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n",
                j, x[j], z0[j], st.zb[j,1], st.zb[j,1]-z0[j], d50s,
                f1, f2, f3,
                st.qbx[j,1], st.qbx[j,2], st.qbx[j,3],
                st.qsx[j,1], st.qsx[j,2], st.qsx[j,3])
        end
    end
    vol0 = sum(z0[1:jmax])
    vol1 = sum(st.zb[1:jmax, 1])
    drift = 100 * (vol1 - vol0) / abs(vol0)
    dzb = st.zb[1:jmax, 1] .- z0[1:jmax]
    @printf("multifrac_%dd.csv  dV=%+.4f%%  erosion=%+.3f  accretion=%+.3f  d50(99m)=%.3fmm  d50(339m)=%.3fmm\n",
        d, drift, minimum(dzb), maximum(dzb),
        surface_d50(st, cfg, 100) * 1000,
        surface_d50(st, cfg, 340) * 1000)
end

println()
println("CSVs written to: ", outdir)
println("Plot with:  python examples/phase4_multifraction_plot.py")
