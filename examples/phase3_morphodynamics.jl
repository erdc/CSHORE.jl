#==============================================================================
phase3_morphodynamics.jl

Runs the 30-day planar-beach morphodynamic smoke test at several snapshots
and dumps CSV files for plotting. Use `phase3_morphodynamics_plot.py` to
turn the CSVs into a multi-panel PNG.

Usage (from the CSHORE.jl root):
    julia --project=. examples/phase3_morphodynamics.jl
==============================================================================#

using CSHORE, Printf
using CSHORE: build_config, run_simulation!, OptionFlags, make_sediment,
              transform_waves!, _current_wave_params

# --- Common setup --------------------------------------------------------
x = collect(0.0:1.0:500.0)
z0 = range(-5.0, 2.0; length=length(x)) |> collect
sed = make_sediment(d50=0.3e-3)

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
    )
    return cfg, run_simulation!(cfg)
end

outdir = joinpath(@__DIR__, "phase3_output")
mkpath(outdir)

# --- (1) Phase 2 wave-transform snapshot (fixed bed) --------------------
# Separate run with iprofl=0 to get clean wave-transform diagnostics
ntimes = 2
cfg0 = build_config(
    dx=1.0, bathymetry_x=x, bathymetry_z=copy(z0), friction=0.002,
    timebc=[0.0, 3600.0], tpbc=[8.0, 8.0],
    hrmsbc=[1.0, 1.0], swlbc=[0.0, 0.0],
    options=OptionFlags(iprofl=0),
    sediment=sed,
)
st0 = run_simulation!(cfg0)
jr0 = st0.jr
open(joinpath(outdir, "waves_fixed.csv"), "w") do io
    println(io, "j,x,zb,h,hrms,wsetup,qbreak,umean,ustd,dbsta,dfsta")
    for j in 1:jr0
        @printf(io, "%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6e,%.6e\n",
            j, x[j], st0.zb[j,1], st0.h[j], st0.hrms[j], st0.wsetup[j],
            st0.qbreak[j], st0.umean[j], st0.ustd[j], st0.dbsta[j], st0.dfsta[j])
    end
end
@printf("waves_fixed.csv    jr=%d  max Hrms=%.3f  max Qb=%.3f  min Umean=%.3f\n",
    jr0, maximum(st0.hrms[1:jr0]), maximum(st0.qbreak[1:jr0]), minimum(st0.umean[1:jr0]))

# --- (2-5) Morphodynamic snapshots at 1, 7, 14, 30 days -----------------
snapshots = [1, 7, 14, 30]
for d in snapshots
    cfg, st = run_days(d)
    jmax = st.jmax[1]
    dzb = st.zb[1:jmax, 1] .- z0[1:jmax]
    vol0 = sum(z0[1:jmax])
    drift = 100 * sum(dzb) / abs(vol0)
    open(joinpath(outdir, "morph_$(d)d.csv"), "w") do io
        println(io, "j,x,zb0,zb,dzb,qbx,qsx,hrms,h,umean,ustd,qbreak")
        for j in 1:jmax
            @printf(io, "%d,%.6f,%.6f,%.6f,%.6f,%.6e,%.6e,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                j, x[j], z0[j], st.zb[j,1], dzb[j],
                st.qbx[j,1], st.qsx[j,1],
                st.hrms[j], st.h[j], st.umean[j], st.ustd[j], st.qbreak[j])
        end
    end
    @printf("morph_%dd.csv   dV=%+.4f%%  max erosion=%+.3f m  max accretion=%+.3f m\n",
        d, drift, minimum(dzb), maximum(dzb))
end

println()
println("CSVs written to: ", outdir)
println("Plot with:  python examples/phase3_morphodynamics_plot.py")
