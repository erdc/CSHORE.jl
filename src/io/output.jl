# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

using Printf

"""
    _fF(x, w, d) -> String

Fortran `Fw.d` as gfortran writes it: the leading zero is dropped only when the field is too narrow, a minus
sign is kept for negative values that round to zero, and `w` asterisks mark a value that does not fit.
"""
function _fF(x::Real, w::Int, d::Int)
    x = Float64(x)
    isnan(x) && return lpad("NaN", w)
    if isinf(x)
        s = x > 0 ? "Infinity" : "-Infinity"
        length(s) > w && (s = x > 0 ? "Inf" : "-Inf")
        return length(s) > w ? "*"^w : lpad(s, w)
    end
    s = @sprintf("%.*f", d, x)
    if length(s) > w
        s = replace(s, r"^(-?)0\." => s"\1.")
    end
    return length(s) > w ? "*"^w : lpad(s, w)
end

"""Fortran `Iw`: right-justified integer, asterisks if it does not fit."""
_fI(n::Integer, w::Int) = (s = string(n); length(s) > w ? "*"^w : lpad(s, w))

"""
    _fE(x, w, d) -> String

Fortran `Ew.d` as gfortran writes it: `0.dddd` mantissa in [0.1, 1), `E±ee`.
"""
function _fE(x::Real, w::Int, d::Int)
    x = Float64(x)
    isnan(x) && return lpad("NaN", w)
    if x == 0.0
        s = "0." * "0"^d * "E+00"
    else
        e = floor(Int, log10(abs(x))) + 1
        m = round(abs(x) / 10.0^e; digits = d)
        if m >= 1.0
            m /= 10.0; e += 1
        elseif m < 0.1
            m *= 10.0; e -= 1
        end
        digs = @sprintf("%.*f", d, m)[3:end]
        s = (x < 0 ? "-" : "") * "0." * digs * "E" * (e < 0 ? "-" : "+") * lpad(string(abs(e)), 2, '0')
    end
    length(s) > w && (s = replace(s, r"^(-?)0\." => s"\1."))
    return length(s) > w ? "*"^w : lpad(s, w)
end

_rec(io::IO, parts...) = (for p in parts; print(io, p); end; print(io, '\n'))
_f1500(io::IO, vals...) = _rec(io, (_fF(v, 17, 9) for v in vals)...)
_f1490(io::IO, l, n, t) = _rec(io, _fI(l, 8), _fI(n, 8), _fF(t, 11, 1))

const FORTRAN_OUTPUT_FILES = (:ODOC, :OBPROF, :OSETUP, :OPARAM, :OXMOME, :OYMOME, :OENERG,
                              :OXVELO, :OYVELO, :OROLLE, :OBSUSL, :OPORUS, :OCROSS, :OLONGS,
                              :OSWASH, :OSWASE, :OTIMSE, :OCRVOL, :OLOVOL, :ODIKER, :OMESSG)

"""
Open handles to cshore.f's output files (see `open_fortran_output`). `ewd` holds the swash exceedance depth,
velocity and discharge by node as cshore.f QORATE last computed them; OUTPUT writes them to OSWASE even in a
window where it skips QORATE (IWTRAN = 1 with JR = JMAX).
"""
struct FortranOutput
    dir::String
    io::Dict{Symbol,IOStream}
    meta::Dict{Symbol,Any}
    ewd::NTuple{3,Vector{Float64}}
end

"""
    open_fortran_output(dir; prefix = "", meta = Dict()) -> FortranOutput

Create `dir` and open cshore.f's 21 output files in it (`prefix` as cshore.f's BASENAME); close with
`close_fortran_output!`.
"""
function open_fortran_output(dir::AbstractString; prefix::AbstractString = "",
                             meta::Dict{Symbol,Any} = Dict{Symbol,Any}())
    mkpath(dir)
    io = Dict{Symbol,IOStream}(f => open(joinpath(dir, prefix * string(f)), "w")
                               for f in FORTRAN_OUTPUT_FILES)
    return FortranOutput(String(dir), io, meta, (Float64[], Float64[], Float64[]))
end

close_fortran_output!(fo::FortranOutput) = (foreach(close, values(fo.io)); nothing)

const _FORTRAN_VER = rpad("CSHORE USACE version, 2014 last edit 2026-08-25", 70)

_awd_ewd(config::CshoreConfig) = begin
    oc = config.swash
    awd = oc.awd > 0 ? oc.awd :
          ((is_morphodynamic(config.user) && !is_dike_mode(config.user)) && !has_porous(config.user)) ? 1.6 : 2.0
    ewd = oc.ewd > 0 ? oc.ewd : (has_porous(config.user) ? 0.01 : 0.015)
    (awd, ewd)
end

function _smoothed(v::AbstractVector{Float64}, num::Int, npt::Int)
    out = copy(v)
    num >= 2 && smooth_boxcar!(view(out, 1:num), npt)
    return out
end

function _shoreline_x(xb::AbstractVector, zb::AbstractVector, n::Int)
    for k in 1:(n - 1)
        if zb[k] * zb[k + 1] <= 0.0
            slope = (zb[k + 1] - zb[k]) / (xb[k + 1] - xb[k])
            return xb[k + 1] - zb[k + 1] / slope
        end
    end
    return xb[n]
end

function _crest_before_last_update(state::CshoreState, config::CshoreConfig, l::Int)
    (is_morphodynamic(config.user) && !_ponding(config)) || return state.jcrest[l], state.rcrest[l]
    config.user.solver.fortran_numerics && state.jcrest_out[l] > 0 &&
        return state.jcrest_out[l], state.rcrest_out[l]
    z(j) = state.zb[j, l] - state.delzb[j, l]
    jc = state.jcrest[l]; rc = z(1)
    for j in 2:state.jmax[l]
        if z(j) - rc >= 0.0
            rc = z(j); jc = j
        end
    end
    return jc, rc
end

_rowsel(n::Int, j::Int, nlast4::Int) = j <= 5 || j >= nlast4

function _write_inputs!(fo::FortranOutput, state::CshoreState, config::CshoreConfig, l::Int)
    o = legacy_option_flags(config); od = fo.io[:ODOC]
    meta = isempty(fo.meta) ? config.fortran_meta : fo.meta
    bc = config.boundary; bi = config.bathymetry; u = config.user
    sed = sediment(u)
    nt = lab_units(u) ? ntime(bc) : ntime(bc) - 1
    if l == 1
        _rec(od, " ", _FORTRAN_VER)
        for c in get(meta, :header, String[])
            _rec(od, " ", rpad(first(c, 70), 70))
        end
        _rec(od, "COMPUTATION OPTION ILINE=", _fI(o.iline, 3))
        _rec(od, "Alongshore gradient IQYDY=", _fI(o.iqydy, 3))
        _rec(od, "ILINE cross-shore lines are computed together"); _rec(od)
        if o.iprofl == 0
            _rec(od, "COMPUTATION OPTION IPROFL =", _fI(0, 3))
            _rec(od, "Bottom profile is fixed and No sediment transport                is computed"); _rec(od)
        elseif o.iprofl == 1
            _rec(od, "COMPUTATION OPTION IPROFL =", _fI(1, 3))
            _rec(od, "Profile evolution is computed from Time = 0.0")
            _rec(od, "to Time = ", _fF(_window_end(config, nt, bc.timebc[nt]), 13, 1),
                 "  for NTIME = ", _fI(nt, 4)); _rec(od)
            if abs(o.isedav) == 1 && o.iclay == 0
                _rec(od, "ISEDAV=", _fI(o.isedav, 3), " for hard bottom with",
                     "bedload reduction factor BEDLM=", _fF(sed.bedlm, 4, 1)); _rec(od)
            end
            if o.iclay == 1
                _rec(od, "ICLAY=", _fI(1, 3), "for sand on erodible clay bottom")
                _rec(od, "with bedload reduction factor BEDLM=", _fF(sed.bedlm, 4, 1))
                _rec(od, "erosion efficiency DEEB=", _fF(u.bed.clay.deeb, 6, 4))
                _rec(od, "erosion efficiency DEEF=", _fF(u.bed.clay.deef, 6, 4)); _rec(od)
            end
            if o.isedav == 2
                _rec(od, "ISEDAV=", _fI(o.isedav, 3), " for wire mesh with",
                     "bedload reduction factor BEDLM=", _fF(sed.bedlm, 4, 1)); _rec(od)
            end
        else
            _rec(od, "COMPUTATIONAL OPTION IPROFL=", _fI(2, 3))
            _rec(od, "Dike erosion is computed from Time=0.0")
            _rec(od, "to Time=", _fF(_window_end(config, nt, bc.timebc[nt]), 13, 1), "  for NTIME=", _fI(nt, 4))
            dk = dike(u)
            _rec(od, "Efficiency DEEB=", _fF(dk === nothing ? 0.0 : dk.deeb, 6, 4))
            _rec(od, "Efficiency DEEF=", _fF(dk === nothing ? 0.0 : dk.deef, 6, 4)); _rec(od)
        end
        if o.iroll == 0
            _rec(od, "NO ROLLER is included in computation"); _rec(od)
        else
            _rec(od, "ROLLER is included in computation")
            _rec(od, "ROLLER slope Betazero =", _fF(config.user.solver.roller_beta, 9, 3)); _rec(od)
        end
        _rec(od, o.iwcint == 0 ? "NO wave and current interaction included" :
                                 "WAVE and current interaction included"); _rec(od)
        awd, ewd = _awd_ewd(config)
        if o.iover == 0
            _rec(od, "NO wave overtopping, overflow and seepage"); _rec(od)
        elseif _ponding(config)
            _rec(od, "PONDED WATER IN RUNNEL")
            _rec(od, "Runup wire height (m)               RWH=", _fF(config.swash.rwh, 9, 3))
            _rec(od, "Swash velocity parameter            AWD=", _fF(awd, 9, 3))
            _rec(od, "Output exceedance probability       EWD=", _fF(ewd, 9, 3))
            _rec(od, "Initial ponded water level (m)       ZW=", _fF(state.zw, 9, 3)); _rec(od)
        else
            jc = state.jcrest[l]
            _rec(od, "WAVE OVERTOPPING, OVERFLOW AND SEEPAGE")
            _rec(od, "Runup wire height (m)               RWH=", _fF(config.swash.rwh, 9, 3))
            _rec(od, "Initial crest location for L=1      JCREST=", _fI(jc, 6))
            _rec(od, "Initial crest height (m) for L=1    RCREST=", _fF(state.rcrest[l], 9, 3))
            _rec(od, "Swash velocity parameter            AWD=", _fF(awd, 9, 3))
            _rec(od, "Output exceedance probability       EWD=", _fF(ewd, 9, 3)); _rec(od)
        end
        if o.iperm == 0
            _rec(od, "IMPERMEABLE BOTTOM assumed"); _rec(od)
        else
            pr = porous(u)
            _rec(od, "PERMEABLE BOTTOM consisting of")
            _rec(od, "Stone porosity                       SNP=", _fF(pr.snp, 9, 3))
            _rec(od, "Nominal stone diameter (m)         DN50=", _fF(pr.sdp, 9, 4))
            _rec(od, "Critical stability number        CSTABN=", _fF(get(meta, :cstabn, NaN), 9, 3))
            _rec(od, "Water kinematic viscosity(m*m/s)       =", _fF(pr.wnu, 9, 7))
            _rec(od, "Maximum seepage velocity (m/s)      WPM=", _fF(_seepage_coefficients(config).wpm, 9, 5)); _rec(od)
        end
        if u.structures !== nothing && u.structures.stone_on_sand
            _rec(od, "ISTSAN=1 for fixed stone structure on sand bottom")
            _rec(od, "Empirical parameter CPSTON=", _fF(u.structures.cpston, 5, 2)); _rec(od)
        end
        if o.iwind == 0
            _rec(od, "NO wind shear stresses included"); _rec(od)
        else
            _rec(od, "WIND shear stresses in momentum equations")
            _rec(od, "Number of wind speed and direction input =", _fI(get(meta, :nwind, length(bc.w10)), 4)); _rec(od)
        end
        if o.iveg == 0
            _rec(od, "NO vegetation in computation domain"); _rec(od)
        else
            vd = veg_drag(u)
            txt = o.iveg == 2 ? "VEGETATION whose density,width and height are               specified as input" :
                                "VEGETATION whose density, width, height and root depth      are specified as input"
            _rec(od, txt)
            _rec(od, "Vegetation drag coefficient VEGCD=", _fF(vd.vegcd, 5, 2)); _rec(od)
        end
        _rec(od, "BREAKER RATIO PARAMETER")
        _rec(od, "Input Gamma =", _fF(u.hydro.breaking.gamma, 5, 2)); _rec(od)
        if o.iprofl == 1
            _rec(od, "SEDIMENT PARAMETERS if IPROFL=1")
            _rec(od, "Median diameter (mm)                D50=   ", _fF(sed.d50 * 1000.0, 8, 2))
            _rec(od, "Fall velocity (m/s)                  Wf=    ", _fF(sed.wf, 6, 4))
            _rec(od, "Specific gravity                     Sg=   ", _fF(sed.sg, 5, 2))
            _rec(od, "Suspension efficiency                eB=   ", _fF(sed.effb, 6, 3))
            _rec(od, "Suspended load parameter               =   ", _fF(sed.slp, 5, 2))
            _rec(od, "Tangent(friction angle)                =   ", _fF(sed.tanphi, 5, 2))
            _rec(od, "Bedload parameter                     b=    ", _fF(sed.blp, 6, 4))
            if o.iover == 1
                _rec(od, "Susp.load para. (IOVER=1)              =   ", _fF(sed.slpot, 5, 2)); _rec(od)
                if o.infilt == 1
                    _rec(od, "INFILT=1 and infiltr. velocity (m/s)   =   ", _fF(_seepage_coefficients(config).wpm, 7, 5)); _rec(od)
                end
            end
        end
        nout = 100
        _rec(od); _rec(od, "INPUT WAVE AND WATER LEVEL:NTIME=", _fI(nt, 6), " from TIME=0.0")
        _rec(od, "Output lines are limited to first and last", _fI(nout, 6), " lines")
        _rec(od, "End Time(sec) Tp (sec)  Hrms(m) Wave Setup(m)", "Storm tide(m) ANGLE(deg)"); _rec(od)
        ntim9 = nt > 2nout ? nt - (nout - 1) : nout + 1
        for i in 1:nt
            (i <= nout || i >= ntim9) || continue
            _rec(od, _fF(_window_end(config, i, bc.timebc[i]), 11, 1), _fF(bc.tpbc[i], 11, 4), _fF(bc.hrmsbc[i], 11, 4),
                 _fF(bc.wsetbc[i], 11, 4), _fF(bc.swlbc[i], 11, 4), _fF(bc.wangbc[i], 11, 4))
        end
    end
    nb = bi.nbinp[l]; xbi = view(bi.xbinp, :, l); zbi = view(bi.zbinp, :, l); fbi = view(bi.fbinp, :, l)
    yl = isempty(bi.yline) ? 0.0 : bi.yline[l]; ag = isempty(bi.agline) ? 0.0 : bi.agline[l]
    _rec(od); _rec(od, "INPUT BEACH AND STRUCTURE GEOMETRY")
    _rec(od, "Cross-shore line number               L=  ", _fI(l, 3))
    _rec(od, "Alongshore coordinate             YLINE=  ", _fF(yl, 13, 4))
    _rec(od, "Line angle(degrees)              AGLINE=  ", _fF(ag, 13, 4))
    _rec(od, "Depth at seaward boundary (m)          =  ", _fF(0.0 - zbi[1], 13, 6))
    _rec(od, "Number of input points            NBINP=  ", _fI(nb, 8))
    _rec(od, "Output lines are limited to first and last 5 lines")
    _rec(od, "Node spacing (m)                    DX=  ", _fF(config.grid.dx, 13, 6))
    if is_telescoping(config.grid)
        _rec(od, "Finest node spacing (m)          DXMIN=  ",
             _fF(minimum(state.xb[j + 1] - state.xb[j] for j in 1:(state.jmax[l] - 1)), 13, 6))
    end
    _rec(od, "Shoreline location (m) of Zb=0       Xs=  ", _fF(_shoreline_x(xbi, zbi, nb), 13, 6))
    _rec(od, "Maximum landward node              JMAX=", _fI(state.jmax[l], 8)); _rec(od)
    _rec(od, "X  (m)      Zb  (m)  Fric.factor  Wire mesh")
    _rec(od, _fF(xbi[1], 10, 3), _fF(zbi[1], 10, 3))
    nb4 = nb > 10 ? nb - 4 : 6
    wm = u.structures === nothing ? nothing : u.structures.wire_mesh
    for j in 2:nb
        _rowsel(nb, j, nb4) || continue
        if o.isedav == 2 && wm !== nothing
            _rec(od, _fF(xbi[j], 10, 3), _fF(zbi[j], 10, 3), _fF(fbi[j - 1], 10, 3), _fF(wm[j - 1], 10, 3))
        else
            _rec(od, _fF(xbi[j], 10, 3), _fF(zbi[j], 10, 3), _fF(fbi[j - 1], 10, 3))
        end
    end
    if o.iperm == 1 || abs(o.isedav) >= 1
        xp = get(meta, :xpinp, nothing); zp = get(meta, :zpinp, nothing)
        if xp !== nothing && l <= length(xp) && !isempty(xp[l])
            np = length(xp[l])
            if o.iclay == 0
                _rec(od); _rec(od, "INPUT IMPERMEABLE HARD BOTTOM GEOMETRY")
                _rec(od, "Number of input points for line L=", _fI(l, 3), " NPINP= ", _fI(np, 5)); _rec(od)
                _rec(od, "X  (m)        ZP  (m)  ")
            else
                _rec(od); _rec(od, "INPUT ERODIBLE CLAY BOTTOM ELEVATION")
                _rec(od, "Number of input points for line L=", _fI(l, 3), "NPINP= ", _fI(np, 5)); _rec(od)
                _rec(od, "X(m)      ZP(m)    RC(m*m/s/s),sand frac  ")
            end
            np4 = np > 10 ? np - 4 : 6
            for j in 1:np
                _rowsel(np, j, np4) || continue
                o.iclay == 0 ? _rec(od, _fF(xp[l][j], 10, 3), _fF(zp[l][j], 10, 3)) :
                    _rec(od, _fF(xp[l][j], 10, 3), _fF(zp[l][j], 10, 3), _fF(u.bed.clay.rcinp[j, l], 10, 3),
                         _fF(u.bed.clay.fcinp[j, l], 10, 3))
            end
        end
    end
    if o.iveg >= 1
        vd = veg_drag(u)
        vd.source === nothing || (vd = vd.source)
        if o.iveg == 1 || o.iveg == 3
            _rec(od); _rec(od, "INPUT VEGETATION CHARACTERISITCS"); _rec(od, "X(m)  DEN.(1/m/m) WID.(m) HEI.(m) ROD.(m)")
        else
            _rec(od); _rec(od, "INPUT VEGETATION CHARACTERISITCS"); _rec(od, "X (m)   DENSITY(1/m/m) WIDTH(m) HEIGHT(m) ")
        end
        for j in 2:nb
            _rowsel(nb, j, nb4) || continue
            j1 = j - 1
            if o.iveg == 1 || o.iveg == 3
                _rec(od, _fF(xbi[j], 8, 3), _fF(vd.vegn[j1, l], 8, 3), _fF(vd.vegb[j1, l], 8, 3),
                     _fF(vd.vegd[j1, l], 8, 3), _fF(vd.vegrd[j1, l], 8, 3))
            else
                _rec(od, _fF(xbi[j], 10, 3), _fF(vd.vegn[j1, l], 10, 3), _fF(vd.vegb[j1, l], 10, 3),
                     _fF(vd.vegd[j1, l], 10, 3))
            end
        end
    end
    if o.iprofl == 2 && (dk = dike(u)) !== nothing
        _rec(od); _rec(od, "INPUT GRASS AND SOIL CHARACTERISTICS"); _rec(od, "X (m)   THICKNESS(m)  RO(m*m/s/s)  RD(m*m/s/s)")
        for j in 2:nb
            _rowsel(nb, j, nb4) || continue
            _rec(od, _fF(xbi[j], 11, 3), _fF(dk.gdinp[j - 1, l], 11, 3), _fF(dk.grinp[j - 1, l], 11, 3),
                 _fF(dk.grdinp[j - 1, l], 11, 3))
        end
    end
    if l == 1
        nout = 100; ntim9 = nt > 2nout ? nt - (nout - 1) : nout + 1
        if o.iwind == 1
            _rec(od); _rec(od, "INPUT WIND SPEED, DIRECTION AND STRESSES")
            _rec(od, "Start & End Time(s) Speed(m/s) Dir(deg) DragCoef"); _rec(od)
            for i in 1:nt
                (i <= 10 || i >= ntim9) || continue
                wm(v) = (u.forcing.window_mean || lab_units(u)) ? v[i] : 0.5 * (v[i] + v[min(i + 1, length(v))])
                w = wm(bc.w10); a = wm(bc.wangle)
                cd = !isempty(bc.windcd) ? wm(bc.windcd) : (w < 11.0 ? 1.2e-3 : 0.49e-3 + 0.065e-3 * w)
                _rec(od, _fF(bc.timebc[i], 11, 1), _fF(_window_end(config, i, bc.timebc[i]), 11, 1), _fF(w, 11, 2),
                     _fF(a, 11, 2), _fE(cd, 11, 4))
            end
        end
        if o.iwtran == 1
            mode = u.structures === nothing ? 0 : u.structures.landward_swl_mode
            if mode == 0
                _rec(od); _rec(od, "INPUT LANDWARD STILL WATER LEVEL for IWTRAN=1 and ISWLSL=0")
                _rec(od, "same as input seaward still water level"); _rec(od)
            elseif mode == 1
                _rec(od); _rec(od, "INPUT LANDWARD STILL WATER LEVEL for IWTRAN=1 and ISWLSL=1")
                _rec(od, "Start & End Time(s) SWL(m) above datum"); _rec(od)
                for i in 1:nt
                    (i <= 10 || i >= ntim9) || continue
                    _rec(od, _fF(bc.timebc[i], 11, 1), _fF(_window_end(config, i, bc.timebc[i]), 11, 1),
                         _fF(state.swland[i], 11, 4))
                end
            else
                _rec(od); _rec(od, "IWTRAN=1 but ISWLSL=2 and NO WATER landward of crest")
                _rec(od, "Overflow occurs (IOFLOW=1) if crest is submerged"); _rec(od)
            end
        end
        if o.itide == 1
            td = u.forcing.tide
            _rec(od); _rec(od, "INPUT ALONGSHORE WATER LEVEL GRADIENT")
            _rec(od, "Start & End Time(s)      DETA/DY alongshore"); _rec(od)
            for i in 1:nt
                (i <= 10 || i >= ntim9) || continue
                t1 = _window_end(config, i, bc.timebc[i])
                dd = lab_units(u) ? (td.time == bc.timebc ? td.detady[i] : interp1(td.time, td.detady, bc.timebc[i])) :
                     0.5 * (interp1(td.time, td.detady, bc.timebc[i]) + interp1(td.time, td.detady, t1))
                _rec(od, _fF(bc.timebc[i], 11, 1), _fF(t1, 11, 1), _fF(dd, 11, 7))
            end
        end
    end
    ob = fo.io[:OBPROF]
    _f1490(ob, l, state.jmax[l], bc.timebc[1])
    for j in 1:state.jmax[l]
        if o.iperm == 0 && o.isedav == 0
            _f1500(ob, state.xb[j], state.zb[j, l])
        else
            (abs(o.isedav) == 1 || o.iperm == 1) && _f1500(ob, state.xb[j], state.zb[j, l], state.zb_hard[j, l])
            o.isedav == 2 && _f1500(ob, state.xb[j], state.zb[j, l], state.zmesh[j], state.zb_hard[j, l])
        end
    end
    return nothing
end

"""
    _write_window!(fo, state, config, itime, l)

cshore.f OUTPUT records of line `l` at the end of BC window `itime`. R1P is written as 0
when RCREST <= ERMEAN: QORATE leaves it unset there and compiled cshore.f prints 0.
"""
function _write_window!(fo::FortranOutput, state::CshoreState, config::CshoreConfig,
                        itime::Int, l::Int)
    o = legacy_option_flags(config); u = config.user; bc = config.boundary
    od = fo.io[:ODOC]; sed = sediment(u)
    jr = state.jr; jmax = state.jmax[l]; jwd = state.jwd; jdry = state.jdry
    timout = o.iprofl == 0 ? _window_end(config, itime, bc.timebc[itime]) : state.time
    _rec(od); _rec(od, "**********COMPUTED CROSS-SHORE VARIATIONS**********")
    if o.iprofl == 0
        _rec(od, "on input bottom profile at TIME =", _fF(timout, 11, 1), "  Line L=", _fI(l, 3)); _rec(od)
    else
        _rec(od, "on bottom profile computed at TIME (s) = ", _fF(timout, 11, 1), "  Line L=", _fI(l, 3)); _rec(od)
    end
    _rec(od, "LANDWARD WET COMPUTATION LIMIT")
    _rec(od, "Most landward node of wet zone computation    JR=", _fI(jr, 8))
    _rec(od, "X-coordinate at JR (m)                        XR=  ", _fF(state.xb[jr], 13, 6))
    _rec(od, "Bottom elevation at JR (m)                    ZR=  ", _fF(state.zb[jr, l], 13, 6))
    _rec(od, "Mean water depth at this node (m)          H(JR)=  ", _fF(state.h[jr], 13, 6)); _rec(od)
    jswl = state.jswl[l]
    if o.iover == 0 && jr > jswl && jswl < jmax
        dum = state.sigma[jswl]^2 * state.cp[jswl] * state.wn[jswl] / state.wn[1] / state.cp[1]
        sigref = sqrt(dum)
        _angle_on(state, config) && (sigref /= sqrt(state.ctheta[1] / state.ctheta[jswl]))
        _rec(od, "WAVE REFLECTION COEFFICIENT")
        _rec(od, "Wave reflection coefficient (at x=0) = ", _fF(sigref / state.sigma[1], 9, 6))
        _rec(od, "Still water shoreline node location JSWL =", _fI(jswl, 5)); _rec(od)
    end
    awd, ewd = _awd_ewd(config)
    jc, rcrest = _crest_before_last_update(state, config, l)
    if o.iover == 1 && (o.iwtran == 0 || jr < jmax)
        swl = bc.swlbc[clamp(itime, 1, length(bc.swlbc))]
        potf = jdry >= jc ? tanh(5.0 * state.pwet[jc])^0.8 : 0.0
        sprate = has_porous(u) ? state.sprate : 0.0
        _rec(od, "COMBINED WAVE OVERTOPPING AND OVERFLOW")
        _rec(od, "Still water level above Z=0 (m)              SWL=  ", _fF(swl, 13, 6))
        _rec(od, "Cross-shore line number                        L=  ", _fI(l, 3))
        _rec(od, "Structure or dune creat elevation (m)     RCREST=  ", _fF(rcrest, 13, 6))
        _rec(od, "Node number at SWL                          JSWL=  ", _fI(jswl, 6))
        _rec(od, "Wet and dry transition node                  JWD=  ", _fI(jwd, 6))
        _rec(od, "Mean water depth H1(m) at node JWD            H1=  ", _fF(state.h1, 13, 6))
        _rec(od, "End node of wet and dry zone                JDRY=  ", _fI(jdry, 6))
        _rec(od, "Wave overtopping probability at JCREST      POTF=  ", _fF(potf, 13, 6))
        _rec(od, "Comb. overtopping and overflow rate(m*m/s)  QOTF=  ", _fF(state.qo[l] - sprate, 13, 9))
        _rec(od, "Seepage rate(m*m/s) at JCREST                 QP=  ", _fF(sprate, 13, 9))
        _rec(od, "Total rate (QOTF+QP)(m*m/s)                     =  ", _fF(state.qo[l], 13, 9))
        _rec(od, "QO iteration number                        ITEQO=  ", _fI(state.iteqo, 3)); _rec(od)
        r = _runup_stats(state, config, itime, l; jcrest = jc, rcrest = rcrest)
        if r !== nothing
            _rec(od, "EMPIRICAL WAVE RUNUP")
            _rec(od, "Cross-shore line number                        L=  ", _fI(l, 3))
            _rec(od, "Swash zone bottome slope                  SLPRUN=  ", _fF(r.slprun, 13, 6))
            _rec(od, "Mean runup elevation above Z=0 (m)        ERMEAN=  ", _fF(r.ermean, 13, 6))
            _rec(od, "Runup standard deviation (m)              SIGRUN=  ", _fF(r.sigrun, 13, 6))
            _rec(od, "Significant runup height above Z=0 (m)       R13=  ", _fF(r.r13, 13, 6))
            _rec(od, "2 percent runup height above Z=0 (m)         R2P=  ", _fF(r.r2p, 13, 6))
            _rec(od, "1 Percent runup height above z=0 (m)         R1P=  ", _fF(rcrest > r.ermean ? r.r1p : 0.0, 13, 6)); _rec(od)
        end
        if o.iwtran == 1
            jsl = state.jsl
            _rec(od, "WAVE TRANSMISSION DUE TO OVERTOPPING")
            _rec(od, "Cross-shore line number                        L=  ", _fI(l, 3))
            _rec(od, "Starting node for wave transmission          JSL=  ", _fI(jsl, 6))
            _rec(od, "X-coordinate (m) at node JSL                  XB=  ", _fF(state.xb[jsl], 13, 6))
            _rec(od, "Wave setup (m) above SWL at node JSL      WSETUP=  ", _fF(state.wsetup[jsl], 13, 6))
            _rec(od, "Standard deviation (m) at node JSL         SIGMA=  ", _fF(state.sigma[jsl], 13, 6))
            _rec(od, "X-coordinate (m) at landward end node JMAX      =  ", _fF(state.xb[jmax], 13, 6))
            _rec(od, "Wave setup (m) above SWL at landward end node JMAX= ", _fF(state.wsetup[jmax], 13, 6))
            _rec(od, "Standard dev. (m) at landward end node JMAX     =  ", _fF(state.sigma[jmax], 13, 6))
            _rec(od, "Wave transmission coefficient at JMAX           =  ", _fF(state.sigma[jmax] / state.sigma[1], 13, 6))
            _rec(od)
        end
        if _ponding(config) && state.nopond == 0
            _rec(od, "PONDED WATER IN RUNNEL")
            _rec(od, "Cross-shore line number                        L=  ", _fI(l, 3))
            _rec(od, "Ridge crest node                          JCREST=  ", _fI(jc, 6))
            _rec(od, "Ponded water nodes from                      JXW=  ", _fI(state.jxw, 6))
            _rec(od, "                     to                      JX2=  ", _fI(state.jx2, 6))
            _rec(od, "Ponded water level (m)\t\t                ZW=  ", _fF(state.zw, 13, 6))
            _rec(od, "Wave-induced volume flux (m*m/s)              QD=  ", _fF(state.qd, 13, 6))
            _rec(od, "Wave overtopping rate (m*m/s) at JMAX         QM=  ", _fF(state.qm, 13, 6))
            _rec(od)
        end
    end
    if o.iwtran == 1 && jr == jmax
        _rec(od, "WAVE TRANSMISSION OVER SUBMERGED STRUCTURE")
        _rec(od, "Wave transmission coefficient =", _fF(state.sigma[jmax] / state.sigma[1], 9, 6))
        _rec(od, "    at landward end node JMAX=", _fI(jmax, 5))
        _rec(od, "Structure crest elevation (m),RCREST=", _fF(rcrest, 9, 4))
        _rec(od, "    at crest node JCREST=", _fI(jc, 5)); _rec(od)
    end
    dx = config.grid.dx; uniform = !is_telescoping(config.grid)
    trap(f, n) = sum(0.5 * (f(j) + f(j + 1)) * (state.xb[j + 1] - state.xb[j]) for j in 1:(n - 1); init = 0.0)
    if o.iprofl == 1 && _angle_on(state, config)
        qt(j) = sum(@view state.qby[j, :]) + sum(@view state.qsy[j, :])
        dum = 0.5 * qt(1)
        for j in 2:(jdry - 1); dum += qt(j); end
        dum += 0.5 * qt(jdry)
        qlong = uniform ? dum * dx : trap(qt, jdry)
        jb = 1; sigmax = state.sigma[1]
        for j in 2:jr
            state.sigma[j] > sigmax && (sigmax = state.sigma[j]; jb = j)
        end
        den = state.sigma[jb]^2 * state.cp[jb] * state.wn[jb] * state.ctheta[jb] * state.stheta[jb]
        _rec(od, "LONGSHORE SUSPENDED AND BEDLOAD SAND TRANSPORT RATE")
        _rec(od, "Transport Rate (m**3/s) =", _fF(qlong, 16, 8))
        _rec(od, "CERC Formula K=", _fF((sed.sg - 1.0) * qlong / den, 11, 3))
        _rec(od, "sin(breaker angle)=", _fF(state.stheta[jb], 11, 5)); _rec(od)
    end
    if o.iprofl == 1 && o.iperm == 1 && !(u.structures !== nothing && u.structures.stone_on_sand)
        sdp = porous(u).sdp
        edepth = [max(state.zb0[j, l] - state.zb[j, l], 0.0) for j in 1:jmax]
        edmax = max(0.0, maximum(state.zb0[j, l] - state.zb[j, l] for j in 1:jmax)) / sdp
        area = uniform ? _simpson(edepth, dx) : trap(j -> edepth[j], jmax)
        _rec(od, "STONE STRUCTURE DAMAGE")
        _rec(od, "Damage S=", _fF(area / sdp / sdp, 10, 3))
        _rec(od, "Normalized erosion depth E=", _fF(edmax, 10, 3))
        _rec(od, "Stability number Nmo=", _fF(SQR2 * state.hrms[1] / sdp / (sed.sg - 1.0), 8, 3)); _rec(od)
    end

    jswash = jdry - jwd + 1
    jdum = o.iover == 1 ? (o.iwtran == 1 && state.jsl < jmax ? jmax : jdry) : jr
    F = fo.io
    _f1490(F[:OSETUP], l, jdum, timout)
    for f in (:OPARAM, :OXMOME, :OYMOME, :OENERG); _f1490(F[f], l, jr, timout); end
    _f1490(F[:OXVELO], l, jdum, timout); _f1490(F[:OYVELO], l, jdum, timout)
    _f1490(F[:OROLLE], l, jr, timout); _f1490(F[:OBSUSL], l, jdum, timout)
    _f1490(F[:OPORUS], l, jr, timout)
    for f in (:OCROSS, :OLONGS, :OCRVOL, :OLOVOL, :ODIKER); _f1490(F[f], l, jmax, timout); end
    if o.iover == 1
        _f1490(F[:OSWASH], l, jdum, timout); _f1490(F[:OSWASE], l, jswash, timout)
        t1 = _window_end(config, itime, bc.timebc[itime])
        timid = 0.5 * (bc.timebc[itime] + t1)
        dt = t1 - bc.timebc[itime]
        _rec(F[:OTIMSE], _fI(l, 8), _fF(timid, 17, 9), _fF(state.tsqo[l] / dt, 17, 9),
             _fF(state.tsqbx[l] / dt, 17, 9), _fF(state.tsqsx[l] / dt, 17, 9))
    end

    if o.iprofl >= 1 && l == config.grid.nl
        ob = F[:OBPROF]
        for ll in 1:config.grid.nl
            _f1490(ob, ll, state.jmax[ll], timout)
            for j in 1:state.jmax[ll]
                if o.iperm == 0 && o.isedav == 0
                    (o.iveg == 1 || o.iveg == 3) ? _f1500(ob, state.xb[j], state.zb[j, ll], state.uproot[j, ll]) :
                                                  _f1500(ob, state.xb[j], state.zb[j, ll])
                elseif o.iveg == 1 || o.iveg == 3
                    _f1500(ob, state.xb[j], state.zb[j, ll], state.zb_hard[j, ll], state.uproot[j, ll])
                else
                    stone = u.structures !== nothing && u.structures.stone_on_sand
                    (abs(o.isedav) == 1 || o.iperm == 1) && !stone &&
                        _f1500(ob, state.xb[j], state.zb[j, ll], state.zb_hard[j, ll])
                    o.isedav == 2 && _f1500(ob, state.xb[j], state.zb[j, ll], state.zmesh[j], state.zb_hard[j, ll])
                    stone && _f1500(ob, state.xb[j], state.zb[j, ll], state.zb_hard[j, ll], state.vdsand[j])
                end
            end
        end
    end

    npt = fortran_npt(config, itime, state.hrms[1])
    nfr = size(state.pb, 2)
    col(M) = [sum(@view M[j, :]) for j in 1:size(M, 1)]
    pb = o.iprofl == 1 ? _smoothed(col(state.pb) ./ nfr, jdum, npt) : Float64[]
    ps = o.iprofl == 1 ? _smoothed(col(state.ps) ./ nfr, jdum, npt) : Float64[]
    vs = o.iprofl == 1 ? _smoothed(col(state.vs), jdum, npt) : Float64[]
    for j in 1:jr
        _f1500(F[:OSETUP], state.xb[j], state.h[j] + state.zb[j, l], state.h[j], state.sigma[j])
        _f1500(F[:OPARAM], state.xb[j], state.wt[j], state.qbreak[j], state.sigsta[j])
        _f1500(F[:OXMOME], state.xb[j], state.sxxsta[j], state.tbxsta[j])
        _angle_on(state, config) && _f1500(F[:OYMOME], state.xb[j], state.sxysta[j], state.tbysta[j])
        _f1500(F[:OENERG], state.xb[j], state.efsta[j] / state.wt[j], state.dbsta[j], state.dfsta[j])
        o.iperm == 0 ? _f1500(F[:OXVELO], state.xb[j], state.umean[j], state.ustd[j]) :
                       _f1500(F[:OXVELO], state.xb[j], state.umean[j], state.ustd[j], state.upmean[j])
        _angle_on(state, config) && _f1500(F[:OYVELO], state.xb[j], state.stheta[j], state.vmean[j], state.vstd[j])
        o.iroll == 1 && _f1500(F[:OROLLE], state.xb[j], state.rq[j])
        o.iprofl == 1 && _f1500(F[:OBSUSL], state.xb[j], pb[j], ps[j], vs[j])
        o.iperm == 1 && _f1500(F[:OPORUS], state.xb[j], state.upstd[j], state.dpsta[j])
    end
    if o.iover == 1
        pond = _ponding(config) && state.nopond == 0 && state.jx2 < jmax && jdry >= jr
        runnel(j) = pond && j > jr && state.jxw <= j <= state.jx2
        if jdry >= jr
            for j in (jr + 1):jdum
                _f1500(F[:OSETUP], state.xb[j], state.h[j] + (runnel(j) ? state.zw : state.zb[j, l]), state.h[j], state.sigma[j])
                o.iperm == 0 ? _f1500(F[:OXVELO], state.xb[j], state.umean[j], state.ustd[j]) :
                               _f1500(F[:OXVELO], state.xb[j], state.umean[j], state.ustd[j], state.upmean[j])
                _angle_on(state, config) && _f1500(F[:OYVELO], state.xb[j], state.stheta[j], state.vmean[j], state.vstd[j])
                o.iprofl == 1 && _f1500(F[:OBSUSL], state.xb[j], pb[j], ps[j], vs[j])
            end
        end
        for j in 1:jdum
            pw = runnel(j) ? 1.0 : state.pwet[j]
            o.iperm == 0 ? _f1500(F[:OSWASH], state.xb[j], pw) : _f1500(F[:OSWASH], state.xb[j], pw, state.qp[j])
        end
        hq, uq, qq = fo.ewd
        n = max(jdry, length(hq))
        foreach(v -> append!(v, zeros(n - length(v))), fo.ewd)
        if o.iwtran == 0 || jr < jmax
            for j in jwd:jdry
                hq[j], uq[j], qq[j] = _exceedance(state, j, awd, ewd)
            end
        end
        for j in jwd:jdry
            _f1500(F[:OSWASE], state.xb[j], hq[j], uq[j], qq[j])
        end
    end
    if o.iprofl == 1
        qbx = _smoothed(col(state.qbx), jmax, npt); qsx = _smoothed(col(state.qsx), jmax, npt)
        qby = _angle_on(state, config) ? _smoothed(col(state.qby), jmax, npt) : Float64[]
        qsy = _angle_on(state, config) ? _smoothed(col(state.qsy), jmax, npt) : Float64[]
        for j in 1:jmax
            _f1500(F[:OCROSS], state.xb[j], qbx[j], qsx[j], qbx[j] + qsx[j])
            _angle_on(state, config) && _f1500(F[:OLONGS], state.xb[j], qby[j], qsy[j], qby[j] + qsy[j])
        end
        for j in 1:jmax
            _f1500(F[:OCRVOL], state.xb[j], state.vbx[j, l], state.vsx[j, l], state.vbx[j, l] + state.vsx[j, l])
            _angle_on(state, config) && _f1500(F[:OLOVOL], state.xb[j], state.vby[j, l], state.vsy[j, l],
                                    state.vby[j, l] + state.vsy[j, l])
        end
    end
    if o.iprofl == 2 || o.iclay == 1
        for j in 1:jmax
            o.iprofl == 2 ? _f1500(F[:ODIKER], state.xb[j], state.edike[j, l], state.dsta[j], state.dsum[j]) :
                            _f1500(F[:ODIKER], state.xb[j], state.epclay[j, l], state.dsta[j])
        end
    end
    return nothing
end

"""
    _exceedance(state, j, awd, ewd) -> (hewd, uewd, qewd)

cshore.f QORATE 300: swash depth, velocity and discharge at node `j` exceeded with probability `ewd`.
"""
function _exceedance(state::CshoreState, j::Int, awd::Float64, ewd::Float64)
    pw = state.pwet[j]
    dum = max(pw / ewd, 1.1)
    hewd = (state.h[j] / pw) * log(dum)
    uewd = awd * sqrt(GRAV * hewd) + max(state.uswd[j], 0.0)
    return hewd, uewd, hewd * uewd
end

"""
    write_fortran_output!(fo, state, config, itime, l)

Write cshore.f's records for line `l`: the inputs and initial profile when
`itime == 0`, the end-of-window records otherwise. OBPROF takes every line's
profile at the last line, after the alongshore-gradient bed change (cshore.f
OUTPUT at L = ILINE).
"""
function write_fortran_output!(fo::FortranOutput, state::CshoreState, config::CshoreConfig,
                               itime::Int, l::Int)
    itime == 0 ? _write_inputs!(fo, state, config, l) : _write_window!(fo, state, config, itime, l)
    return nothing
end
