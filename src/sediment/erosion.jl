# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    gfdwd(r) -> Float64

Dike-erosion shear-stress function for the wet-dry swash zone.
"""
@inline function gfdwd(r::Float64)
    tr = 3.0 * r
    r2 = r * r
    r3 = r2 * r
    if r >= 0.0
        return 1.32934 + tr + 2.658681 * r2 + r3
    else
        return 1.32934 * (1.0 + 2.0 * r2) * (2.0 * erfcc(r) - 1.0) -
               tr - r3 + (16.0 * r3 + 9.0 * r) * exp(-r2)
    end
end

"""
    _swash_awd(config) -> Float64

Swash velocity parameter AWD: `SwashConfig.awd` when set, else cshore.f PARAM's
1.6 on a movable impermeable bed (IPROFL = 1, IPERM = 0) and 2.0 otherwise.
"""
_swash_awd(config::CshoreConfig) = config.swash.awd > 0 ? config.swash.awd :
    (((is_morphodynamic(config.user) && !is_dike_mode(config.user)) && !has_porous(config.user)) ? 1.6 : 2.0)

"""
    initialize_erosion!(state, config, l)

Set the time-invariant EROSON constants of line `l` (FBA3, GRS1..GRS5, zeroed EPCLAY/DSUM).
"""
function initialize_erosion!(state::CshoreState, config::CshoreConfig, l::Int)
    jmax = state.jmax[l]
    awd = _swash_awd(config)
    sqrg = sqrt(GRAV)
    @inbounds for j in 1:jmax
        state.fba3[j, l] = state.fb2[j, l] * sqrg * awd^3
    end

    if has_clay(config.user)
        @inbounds for j in 1:jmax
            state.epclay[j, l] = 0.0
            state.bsf[j] = 1.0
        end
    else
        @inbounds for j in 1:jmax
            grsd_j  = state.grsd[j, l]
            grsr_j  = state.grsr[j, l]
            grsrd_j = state.grsrd[j, l]
            if grsrd_j > 0.0
                state.grs3[j, l] = GRAV / grsrd_j
            end
            state.grs4[j, l] = 0.5 * grsd_j * (grsr_j - grsrd_j) / max(grsrd_j, 1e-12)
            state.grs5[j, l] = 0.5 * grsd_j * (grsr_j + grsrd_j) / GRAV
            if grsd_j <= 0.0
                state.grs1[j, l] = 0.0
                state.grs2[j, l] = 0.0
            else
                dum = grsr_j - grsrd_j
                if abs(dum) > 1e-12
                    state.grs1[j, l] = grsd_j * grsr_j / dum
                    state.grs2[j, l] = 2.0 * GRAV * dum / grsd_j / grsr_j^2
                end
            end
            state.dsum[j] = 0.0
        end
    end
    state.eroson_initialized[l] = true
    return state
end

"""
    eroson!(state, config, l; t_window_end, forcing_only) -> (iend, dt_used)

cshore.f EROSON: forcing DSTA/DFSWD, then dike erosion (IPROFL=2, sets DELT;
`iend` when it reaches the BC window end) or clay erosion (ICLAY=1, uses
`state.delt`); the eroded volume is booked as washload export. `forcing_only`
stops after the forcing.
"""
function eroson!(state::CshoreState, config::CshoreConfig, l::Int;
                 t_window_end::Float64=0.0, forcing_only::Bool=false)
    if !state.eroson_initialized[l]
        initialize_erosion!(state, config, l)
    end

    jmax = state.jmax[l]
    jr   = state.jr
    jwd  = state.jwd
    jdry = state.jdry == 0 ? jr : state.jdry
    iroll = Int(config.user.hydro.roller)

    deeb, deef = if has_clay(config.user)
        config.user.bed.clay.deeb, config.user.bed.clay.deef
    elseif is_dike_mode(config.user)
        dike(config.user).deeb, dike(config.user).deef
    else
        0.005, 0.005
    end

    if is_dike_mode(config.user)
        scp = 1.2
        dumvec = zeros(jdry)
        @inbounds for j in 1:jdry
            asb = abs(state.bslope[j, l])
            dum = asb / scp
            dumvec[j] = dum >= 0.9 ? 10.0 : 1.0 / (1.0 - dum)
        end
        bsf_slice = @view state.bsf[1:jdry]
        bsf_slice .= dumvec
        smooth_field!(bsf_slice, config, state.hrms[1]; itime = state.itime)
    end

    @inbounds for j in 1:jr
        d = if iroll == 1
            deeb * state.rbeta[j] * state.rq[j] + deef * state.dfsta[j]
        else
            deeb * state.dbsta[j] + deef * state.dfsta[j]
        end
        state.dsta[j] = d * state.bsf[j]
    end

    cwd = config.swash.cwd > 0 ? config.swash.cwd : 0.75 * sqrt(pif())
    aqwd = config.swash.aqwd > 0 ? config.swash.aqwd : cwd * _swash_awd(config)
    ed = 1.0
    @inbounds for j in jwd:jdry
        hj = max(state.h[j], 1e-12)
        pw = max(state.pwet[j], 1e-12)
        dum = aqwd * hj * sqrt(GRAV * hj / pw)
        rs = dum < 1e-6 ? 0.0 : cwd * (state.qo[l] - dum) / dum
        state.dfswd[j] = ed * state.fba3[j, l] * hj * sqrt(hj / pw) * gfdwd(rs)
        state.dfswd[j] *= state.bsf[j]
        if j == jwd && state.dfswd[j] > 1e-12
            ed = state.dsta[j] / state.dfswd[j]
            state.dfswd[j] = state.dsta[j]
        end
    end

    if jdry > jr
        tranwd!(view(state.dsta, :), jr, view(state.dfswd, :), jwd, jdry)
    else
        jdry = jr
    end
    smooth_field!(view(state.dsta, 1:jdry), config, state.hrms[1]; itime = state.itime)
    if jdry < jmax
        npe = config.user.solver.smoothing_operator === :fortran_boxcar ?
              fortran_npe(config, state.itime, state.hrms[1]) :
              1 + round(Int, state.hrms[1] / (2.0 * state.dxf[min(jdry, jmax - 1)]))
        extrapo_taper!(state.dsta, jdry + 1, jmax, npe)
    end

    iend = false
    dt_used = state.delt
    forcing_only && return iend, dt_used

    if is_dike_mode(config.user)
        delem = 0.05
        dmax = 1e-6
        @inbounds for j in 1:jmax
            dum = state.dsta[j] * state.grs3[j, l]
            if dum > dmax; dmax = dum; end
        end
        delt_local = delem / dmax
        dt_bc = state.dt_window > 0.0 ? state.dt_window : t_window_end - state.time
        if delt_local > 0.5 * dt_bc; delt_local = 0.5 * dt_bc; end
        if state.time + delt_local >= t_window_end
            delt_local = t_window_end - state.time
            iend = true
        end
        state.delt = delt_local
        dt_used = delt_local

        @inbounds for j in 1:jmax
            state.dsum[j] += delt_local * state.dsta[j]
            grsd_j = state.grsd[j, l]
            edike_j = 0.0
            if grsd_j > 0.0
                if state.dsum[j] < state.grs5[j, l]
                    disc = 1.0 - state.grs2[j, l] * state.dsum[j]
                    edike_j = state.grs1[j, l] * (1.0 - sqrt(max(disc, 0.0)))
                else
                    edike_j = state.grs3[j, l] * state.dsum[j] - state.grs4[j, l]
                end
            else
                edike_j = state.grs3[j, l] * state.dsum[j]
            end
            state.edike[j, l] = edike_j
            z_new = state.zb0[j, l] - edike_j
            state.sed_export_washload += (state.zb[j, l] - z_new) * state.dxc[j]
            state.zb[j, l] = z_new
        end
    end

    has_clay(config.user) && _clay_erode!(state, config, l)

    return iend, dt_used
end

"""
    _clay_erode!(state, config, l)

cshore.f EROSON loop 500 (ICLAY=1): where the sand cover is thinner than D50
the clay surface `zb_hard` drops by `delt·rclay·dsta` and the bed by its
sand-free part (`fclay`), booked as washload export; with the thermal model the eroded clay surface is
also the floor it thaws down to. FORTRAN mode resets EPCLAY at TIME = 0 on every call.
"""
function _clay_erode!(state::CshoreState, config::CshoreConfig, l::Int)
    d50 = sediment(config.user).d50
    reset0 = config.user.solver.exner === :fortran_change && state.time == 0.0
    @inbounds for j in 1:state.jmax[l]
        reset0 && (state.epclay[j, l] = 0.0)
        if state.hp[j, l] < d50
            dum = state.delt * state.rclay[j, l] * state.dsta[j]
            state.epclay[j, l] += dum
            state.zb_hard[j, l] = state.zp0_clay[j, l] - state.epclay[j, l]
            state.thermal === nothing || (state.thermal.zb_hard_init[j] = state.zb_hard[j, l])
            state.zp[j, l] = state.zb_hard[j, l]
            state.zb[j, l] -= dum * state.fclay[j, l]
            state.sed_export_washload += dum * state.fclay[j, l] * state.dxc[j]
        end
    end
    return nothing
end
