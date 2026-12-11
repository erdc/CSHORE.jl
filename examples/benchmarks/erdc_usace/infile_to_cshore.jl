using CSHORE

const CASES_DIR = joinpath(@__DIR__, "cases")
const CONVERTED = ["agate_oct", "agate_sep", "frf_runup_2", "frf_runup_3", "lstf"]

_num(x::Real) = isinteger(x) && abs(x) < 1e15 ? string(Float64(x)) : repr(Float64(x))

function infile_to_cshore(case::AbstractString; dir::AbstractString = CASES_DIR)
    infile = joinpath(dir, "$case.infile")
    isfile(infile) || (infile = joinpath(dir, "infile"))
    u = read_infile(infile; mode = :extended).user
    i, f, b, h, s = u.initial, u.forcing, u.bed, u.hydro, u.structures

    unsupported = String[]
    isempty(i.lines) || push!(unsupported, "ILINE > 1")
    i.hardbottom_z === nothing || push!(unsupported, "hard bottom (ISEDAV)")
    (f.tide === nothing && f.current === nothing && f.wind === nothing) || push!(unsupported, "tide/current/wind")
    u.vegetation === nothing || push!(unsupported, "vegetation (IVEG)")
    u.groundwater === nothing || push!(unsupported, "infiltration/ponding")
    h.transmission && push!(unsupported, "IWTRAN")
    if s !== nothing
        (s.dike === nothing && s.porous === nothing && s.wire_mesh === nothing && !s.wall &&
         s.landward_swl_mode == 0 && isnan(s.crest_height)) || push!(unsupported, "porous/dike/wall structures")
    end
    b.clay === nothing || push!(unsupported, "ICLAY")
    isempty(unsupported) || error("infile_to_cshore($case): not expressible here: $(join(unsupported, ", "))")

    sed = b.sediment
    open(joinpath(dir, "$(case)_bathy.csv"), "w") do io
        println(io, "x,z,friction")
        for j in eachindex(i.x)
            println(io, _num(i.x[j]), ",", _num(i.z[j]), ",", _num(b.friction[j]))
        end
    end
    open(joinpath(dir, "$(case)_waves.csv"), "w") do io
        wset = f.wset !== nothing
        println(io, "time,hrms,tp,swl,wangle", wset ? ",wset" : "")
        for k in eachindex(f.time)
            print(io, join(_num.((f.time[k], f.hrms[k], f.tp[k], f.swl[k], f.wang[k])), ","))
            println(io, wset ? "," * _num(f.wset[k]) : "")
        end
    end

    open(joinpath(dir, "$case.cshore"), "w") do io
        println(io, "# '$case', converted from $(basename(infile)) by examples/benchmarks/erdc_usace/infile_to_cshore.jl.")
        println(io, "# Do not edit by hand: regenerate with that script.")
        println(io, "# Waves: `time` is the start of each window; [boundary].t_end ends the last one.")
        println(io)
        println(io, "allow_unbounded = true   # FORTRAN infiles carry no erosion bound")
        println(io)
        println(io, "[options]")
        println(io, "iprofl  = ", b.morphodynamic ? 1 : 0)
        println(io, "ilab    = ", f.lab_units ? 1 : 0)
        println(io, "iangle  = ", h.angle ? 1 : 0)
        println(io, "iroll   = ", h.roller ? 1 : 0)
        println(io, "iwcint  = ", h.wave_current ? 1 : 0)
        println(io, "ismooth = ", u.solver.smoothing ? 1 : 0)
        println(io)
        println(io, "[grid]")
        println(io, "dx = ", _num(i.dx))
        println(io)
        println(io, "[bathymetry]")
        println(io, "file = \"$(case)_bathy.csv\"   # x, z, friction (per node)")
        println(io)
        println(io, "[breaking]")
        println(io, "gamma = ", _num(h.breaking.gamma))
        println(io)
        println(io, "[sediment]")
        println(io, "d50      = ", _num(sed.d50))
        b.morphodynamic && println(io, "wf       = ", _num(sed.wf))
        println(io, "sg       = ", _num(sed.sg))
        println(io, "porosity = ", _num(1 - sed.sporo1))
        println(io, "shield   = ", _num(sed.shield))
        println(io, "effb     = ", _num(sed.effb))
        println(io, "efff     = ", _num(sed.efff))
        println(io, "slp      = ", _num(sed.slp))
        println(io, "slpot    = ", _num(sed.slpot))
        println(io, "tanphi   = ", _num(sed.tanphi))
        println(io, "blp      = ", _num(sed.blp))
        println(io)
        println(io, "[multifraction]")
        println(io, "grain_sizes = [", join(_num.(i.composition.grain_sizes), ", "), "]")
        println(io)
        println(io, "[boundary]")
        println(io, "bc_file = \"$(case)_waves.csv\"")
        f.t_end === nothing || println(io, "t_end   = ", _num(f.t_end))
        if s !== nothing && s.runup_wire_height != 0.02
            println(io)
            println(io, "[overtopping]")
            println(io, "rwh = ", _num(s.runup_wire_height), "   # runup-wire height (FORTRAN RWH)")
        end
    end
    return joinpath(dir, "$case.cshore")
end

if abspath(PROGRAM_FILE) == @__FILE__
    for case in (isempty(ARGS) ? CONVERTED : ARGS)
        println("wrote ", infile_to_cshore(case))
    end
end
