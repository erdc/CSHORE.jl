# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    SlopeZone

Cell class for failure and creep: submerged (`swldep > 0`), swash (`pwet >
creep.swash_pwet_min` plus `swash_buffer_cells`, only with a finite
`wet_critical_angle_deg`), dry.
"""
@enum SlopeZone ZONE_SUBMERGED ZONE_SWASH ZONE_DRY

function classify_slope_zones!(zone::Vector{SlopeZone}, state::CshoreState,
                               config::CshoreConfig, l::Int)
    jmax = state.jmax[l]
    dcfg = config.user.bed.slopes.creep
    has_swash = dcfg !== nothing && isfinite(dcfg.wet_critical_angle_deg)
    @inbounds for j in 1:jmax
        if state.swldep[j, l] > 0.0
            zone[j] = ZONE_SUBMERGED
        elseif has_swash && state.pwet[j] > dcfg.swash_pwet_min
            zone[j] = ZONE_SWASH
        else
            zone[j] = ZONE_DRY
        end
    end
    if has_swash && dcfg.swash_buffer_cells > 0
        last_wet = findlast(==(ZONE_SWASH), view(zone, 1:jmax))
        if last_wet !== nothing
            @inbounds for j in (last_wet + 1):min(jmax, last_wet + dcfg.swash_buffer_cells)
                zone[j] == ZONE_DRY && (zone[j] = ZONE_SWASH)
            end
        end
    end
    return zone
end

"""
    _slope_source_ok(state, config, j, l) -> Bool

True if cell `j` may lose slope-relaxation volume: ALT ≥ `slopes.min_thaw` (checked only with a thermal state).
"""
@inline function _slope_source_ok(state::CshoreState, config::CshoreConfig, j::Int, l::Int)
    mt = config.user.bed.slopes.min_thaw
    (mt > 0.0 && state.thermal !== nothing) || return true
    return state.thermal.ALT[j] >= mt
end

"""
    _slope_move!(state, config, l, src, rcv, drop, rise, mass_per_m)

Lower `src` by `drop`, raise `rcv` by `rise` (volume-matched by the caller) and move the donor's column mass.
"""
@inline function _slope_move!(state::CshoreState, config::CshoreConfig, l::Int,
                              src::Int, rcv::Int, drop::Float64, rise::Float64,
                              mass_per_m::Float64)
    (drop > 1e-15 || rise > 1e-15) || return
    state.zb[src, l] -= drop
    state.zb[rcv, l] += rise
    _transfer_column_mass!(state, config, src, rcv, drop * mass_per_m)
    return
end

"""
    _relax_face!(state, config, l, j, tanlim, mass_per_m, uniform) -> Bool

Relax face `j`/`j+1` toward slope `tanlim`; the higher cell drops at most to its floor. True if the face failed.
"""
@inline function _relax_face!(state::CshoreState, config::CshoreConfig, l::Int, j::Int,
                              tanlim::Float64, mass_per_m::Float64, uniform::Bool)
    jp1 = j + 1
    dxf = state.dxf; dxc = state.dxc
    max_face_dz = tanlim * dxf[j]
    dz_face = state.zb[jp1, l] - state.zb[j, l]
    abs(dz_face) > max_face_dz || return false
    target_gap = sign(dz_face) * max_face_dz
    local zb_new_j, zb_new_jp1
    if uniform
        tot = state.zb[j, l] + state.zb[jp1, l]
        zb_new_j   = 0.5 * (tot - target_gap)
        zb_new_jp1 = 0.5 * (tot + target_gap)
    else
        gap_change = target_gap - dz_face
        wsum = dxc[j] + dxc[jp1]
        zb_new_j   = state.zb[j, l]   - gap_change * dxc[jp1] / wsum
        zb_new_jp1 = state.zb[jp1, l] + gap_change * dxc[j]   / wsum
    end
    src, rcv = dz_face > 0 ? (jp1, j) : (j, jp1)
    zb_new_src = src == j ? zb_new_j : zb_new_jp1
    zb_new_rcv = src == j ? zb_new_jp1 : zb_new_j
    _slope_source_ok(state, config, src, l) || return false
    drop = state.zb[src, l] - zb_new_src
    zh = _sed_floor(state, src, l)
    if zh > -1e20
        hp = state.zb[src, l] - zh
        hp > 1e-12 || return false
        if drop > hp
            drop = hp
            zb_new_src = zh
            zb_new_rcv = state.zb[rcv, l] + drop * dxc[src] / dxc[rcv]
        end
    end
    _slope_move!(state, config, l, src, rcv, state.zb[src, l] - zb_new_src,
                 zb_new_rcv - state.zb[rcv, l], mass_per_m)
    return true
end

"""
    _runup_limit(state, config, l, jr) -> Float64 or nothing

Landward limit of the uprush from run-up node `jr` when no swash zone exists:
the first x where zb reaches the 2 % run-up level, capped at x[jr] + u0·T/4,
u0 = sqrt(2 g R). `nothing` when the waves do not run up past `jr`.
"""
function _runup_limit(state::CshoreState, config::CshoreConfig, l::Int, jr::Int)
    jm = state.jmax[l]
    (2 <= jr < jm) || return nothing
    r = _runup_stats(state, config, state.itime, l; jdry = jr)
    r === nothing && return nothing
    zR = r.r2p
    eta = state.zb[jr, l] + max(state.h[jr], 0.0)
    R = zR - eta
    (R > 0.0 && zR > state.zb[jr, l]) || return nothing
    tpv = config.user.forcing.tp
    tp = tpv[clamp(state.itime, 1, length(tpv))]
    xsat = 0.25 * sqrt(2.0 * GRAV * R) * tp
    xsat > 0.0 || return nothing
    xb = state.xb; xmax = xb[jr] + xsat
    xR = xmax
    @inbounds for j in (jr + 1):jm
        xb[j - 1] >= xmax && break
        if state.zb[j, l] >= zR
            zA = state.zb[j - 1, l]; zB = state.zb[j, l]
            xr = xb[j - 1] + (zR - zA) / max(zB - zA, 1e-12) * (xb[j] - xb[j - 1])
            xr < xmax && (xR = xr)
            break
        end
    end
    return xR
end

"""
    _wet_zone_end(state, config, l) -> Int

Last node the sea reaches: the swash limit `jdry`; with still water the
shoreline contiguous with the wave zone; without a swash zone the last node
within `_runup_limit`, at least the still-water shoreline.
"""
function _wet_zone_end(state::CshoreState, config::CshoreConfig, l::Int)
    jr = state.jr; jm = state.jmax[l]
    if state.swash_still
        j = clamp(state.jwd - 1, 1, jm)
        @inbounds while j < jm && state.hwd[j + 1] > 0.0
            j += 1
        end
        return j
    elseif state.jdry > jr && state.jwd > 0
        return state.jdry
    end
    jsea = clamp(state.jswl[l] - 1, 1, jm)
    xR = _runup_limit(state, config, l, jr)
    xR === nothing && return max(jr, jsea)
    j = jr
    @inbounds while j < jm && state.xb[j + 1] <= xR
        j += 1
    end
    return max(j, jsea)
end

"""
    _wet_face_repose(state, config, l, tanlim) -> (jwet, tan_wet)

Faces j ≤ jwet (`_wet_zone_end`) fail at `sediment.tanphi` in the dry/waterline
pass. `(0, tanlim)` unless `slopes.wet_face_repose` is on, the numerics are
Julia's and `0 < tanphi < tanlim`.
"""
function _wet_face_repose(state::CshoreState, config::CshoreConfig, l::Int, tanlim::Float64)
    u = config.user
    tanphi = sediment(u).tanphi
    (u.bed.slopes.wet_face_repose && !u.solver.fortran_numerics && u.solver.exner !== :fortran_change &&
     0.0 < tanphi < tanlim) || return (0, tanlim)
    return (_wet_zone_end(state, config, l), tanphi)
end

function _avalanche_pass!(state::CshoreState, config::CshoreConfig, l::Int,
                          tanlim::Float64, submerged_faces::Bool)
    tanlim > 0.0 || return nothing
    jmax = state.jmax[l]
    jmax >= 2 || return nothing
    jwet, tan_wet = submerged_faces ? (0, tanlim) : _wet_face_repose(state, config, l, tanlim)
    uniform = !is_telescoping(config.grid)
    mass_per_m = sediment(config.user).sg * 1000.0 * (1.0 - config.user.initial.composition.porosity)
    max_sweeps = 200
    lo, hi = 1, jmax - 1
    for _sweep in 1:max_sweeps
        any_fix = false
        clo, chi = typemax(Int), 0
        j = max(lo, 1); jend = min(hi, jmax - 1)
        @inbounds while j <= jend
            both_sub = state.swldep[j, l] > 0.0 && state.swldep[j + 1, l] > 0.0
            if both_sub == submerged_faces &&
               _relax_face!(state, config, l, j, j <= jwet ? tan_wet : tanlim, mass_per_m, uniform)
                any_fix = true
                clo = min(clo, j); chi = max(chi, j + 1)
                jend = min(max(jend, j + 1), jmax - 1)
            end
            j += 1
        end
        any_fix || break
        lo, hi = clo - 1, chi
    end
    return nothing
end

"""
    apply_underwater_avalanche!(state, config, l)

Enforce |∂zb/∂x| ≤ `sediment.tanphi` on faces with both cells below SWL. Off when `tanphi ≤ 0`.
"""
apply_underwater_avalanche!(state::CshoreState, config::CshoreConfig, l::Int) =
    _avalanche_pass!(state, config, l, sediment(config.user).tanphi, true)

"""
    apply_subaerial_avalanche!(state, config, l)

Enforce |∂zb/∂x| ≤ `slopes.tanphi_dry` on faces with at least one cell above
SWL (wave-washed faces: `_wet_face_repose`). Off when `tanphi_dry ≤ 0`.
"""
apply_subaerial_avalanche!(state::CshoreState, config::CshoreConfig, l::Int) =
    _avalanche_pass!(state, config, l, config.user.bed.slopes.tanphi_dry, false)
