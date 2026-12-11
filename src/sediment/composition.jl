# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

const MASS_DEBUG_ON = Ref(false)

mutable struct MassDebugCounters
    m_clamp_unrecovered::Float64
    m_fraction_limited::Float64
    m_thaw_fed::Float64
    m_refrozen::Float64
end
MassDebugCounters() = MassDebugCounters(0.0, 0.0, 0.0, 0.0)
const MASS_DEBUG_COUNTERS = MassDebugCounters()

"""
    enable_mass_debug!(on::Bool=true)

Turn the diagnostic counters `MASS_DEBUG_COUNTERS` on or off (`reset_mass_debug!` zeroes them).
"""
function enable_mass_debug!(on::Bool=true)
    MASS_DEBUG_ON[] = on
    return nothing
end

function reset_mass_debug!()
    c = MASS_DEBUG_COUNTERS
    c.m_clamp_unrecovered = 0.0
    c.m_fraction_limited = 0.0
    c.m_thaw_fed = 0.0
    c.m_refrozen = 0.0
    return nothing
end

"""
    _column_exchange!(state, config, pickup, jmax, nlayers, nf; zb_before)

Apply `pickup[j, k]` (kg/m², erosion positive) to each column: eroding
fractions come off the top (then the buried store), the stack re-settles from
the substrate, depositing fractions are laid on top. A fraction the substrate
cannot supply is tallied in `state.bed_supply_shortfall` (m³/m).
"""
function _column_exchange!(state::CshoreState, config::CshoreConfig,
                           pickup::AbstractMatrix{Float64}, jmax::Int,
                           nlayers::Int, nf::Int;
                           zb_before::Union{Nothing,AbstractVector{Float64}} = nothing)
    mpm = sediment(config.user).sg * 1000.0 * (1.0 - config.user.initial.composition.porosity)
    lm = mpm * config.user.initial.composition.layer_thickness
    m = state.bed_mass
    add_k = zeros(nf); bur_k = zeros(nf); newc = zeros(nlayers, nf)
    @inbounds for j in 1:jmax
        any_change = false
        for k in 1:nf
            pk = pickup[j, k]
            pk == 0.0 && continue
            any_change = true
            if pk > 0.0
                need = pk
                for il in 1:nlayers
                    need > 0 || break
                    a = max(m[j, il, k], 0.0)
                    t = min(a, need)
                    m[j, il, k] = a - t
                    need -= t
                end
                if need > 1e-12 * lm
                    b = max(state.buried_mass[j, k], 0.0); tb = min(b, need)
                    state.buried_mass[j, k] = b - tb; need -= tb
                    if need > 1e-12 * lm
                        if state.reservoir_frac[j, k] >= 1.0 - 1e-12 && _frozen_pure(state, j, k)
                            need = 0.0
                        else
                            state.bed_supply_shortfall += need * state.dxc[j] / mpm
                            MASS_DEBUG_ON[] && (MASS_DEBUG_COUNTERS.m_clamp_unrecovered += need)
                        end
                    end
                end
            end
        end
        any_change || continue
        eroded = 0.0
        for k in 1:nf
            eroded += max(pickup[j, k], 0.0)
        end
        cover0 = zb_before === nothing ? _cover_target(state, j, mpm) : _cover_target_at(state, j, zb_before[j], mpm)
        _column_resettle!(m, j, view(state.reservoir_frac, j, :), nlayers, nf, lm; newc,
                          target = cover0 - eroded, store = view(state.buried_mass, j, :),
                          frozen = view(state.frozen_mass, j, :))
        for k in 1:nf
            add_k[k] = max(-pickup[j, k], 0.0)
        end
        _column_add!(m, j, add_k, nlayers, nf, lm, bur_k; newc)
        _bury_into_substrate!(state, j, bur_k)
    end
    return nothing
end

"""
    _bury_into_substrate!(state, j, bur_k)

Add mass pushed below the tracked window to cell `j`'s buried store, drawn before the reservoir.
"""
function _bury_into_substrate!(state::CshoreState, j::Int, bur_k::AbstractVector{Float64})
    @inbounds for k in eachindex(bur_k)
        state.buried_mass[j, k] += max(bur_k[k], 0.0)
    end
    return nothing
end

"""
    _column_remove!(bm, j, M, res, nlayers, nf, out_k, layer_mass; ...)

Remove `M` kg/m² from the top of cell `j`'s column (the balance from the
substrate `res`), return the per-fraction masses in `out_k` and re-settle.
"""
function _column_remove!(bm::AbstractArray{Float64,3}, j::Int, M::Float64,
                         res::AbstractVector{Float64}, nlayers::Int, nf::Int,
                         out_k::AbstractVector{Float64}, layer_mass::Float64;
                         target::Float64 = Inf, store = nothing, frozen = nothing,
                         newc::AbstractMatrix{Float64} = zeros(nlayers, nf),
                         tk::AbstractVector{Float64} = zeros(nf))
    fill!(out_k, 0.0)
    M > 0 || return out_k
    need = M
    @inbounds for il in 1:nlayers
        need > 0 || break
        tot = 0.0
        for k in 1:nf
            tot += max(bm[j, il, k], 0.0)
        end
        tot > 0 || continue
        take = min(tot, need)
        f = take / tot
        for k in 1:nf
            mk = max(bm[j, il, k], 0.0) * f
            out_k[k] += mk
            bm[j, il, k] = max(bm[j, il, k], 0.0) - mk
        end
        need -= take
    end
    need > 0 && _substrate_take!(out_k, need, res, store, frozen)
    _column_resettle!(bm, j, res, nlayers, nf, layer_mass; target, store, frozen, newc, tk)
    return out_k
end

@inline function _substrate_take!(out_k::AbstractVector{Float64}, amount::Float64,
                                  res::AbstractVector{Float64}, store, frozen = nothing)
    amount > 0 || return out_k
    for st in (store, frozen)
        (st === nothing || amount <= 0) && continue
        B = 0.0
        @inbounds for k in eachindex(st); B += max(st[k], 0.0); end
        if B > 0
            t = min(B, amount); f = t / B
            @inbounds for k in eachindex(st)
                mk = max(st[k], 0.0) * f
                out_k[k] += mk; st[k] = max(st[k], 0.0) - mk
            end
            amount -= t
        end
    end
    amount > 0 || return out_k
    @inbounds for k in eachindex(res); out_k[k] += amount * res[k]; end
    return out_k
end

"""
    _column_add!(bm, j, add_k, nlayers, nf, layer_mass, buried_k; newc)

Deposit `add_k` (kg/m²) on top of cell `j`'s column; what is pushed below the window is returned in `buried_k`.
"""
function _column_add!(bm::AbstractArray{Float64,3}, j::Int,
                      add_k::AbstractVector{Float64}, nlayers::Int, nf::Int,
                      layer_mass::Float64, buried_k::AbstractVector{Float64};
                      newc::AbstractMatrix{Float64} = zeros(nlayers, nf))
    fill!(buried_k, 0.0)
    A = 0.0
    @inbounds for k in 1:nf
        A += max(add_k[k], 0.0)
    end
    A > 0 || return buried_k
    fill!(newc, 0.0)
    il_new = 1; room = layer_mass
    @inbounds for src in 0:nlayers
        tot = 0.0
        for k in 1:nf
            tot += src == 0 ? max(add_k[k], 0.0) : max(bm[j, src, k], 0.0)
        end
        tot > 0 || continue
        rem = tot
        while rem > 1e-300
            t = il_new > nlayers ? rem : min(rem, room)
            f = t / tot
            for k in 1:nf
                mk = (src == 0 ? max(add_k[k], 0.0) : max(bm[j, src, k], 0.0)) * f
                if il_new > nlayers
                    buried_k[k] += mk
                else
                    newc[il_new, k] += mk
                end
            end
            rem -= t
            if il_new <= nlayers
                room -= t
                if room <= 1e-12 * layer_mass
                    il_new += 1; room = layer_mass
                end
            end
        end
    end
    @inbounds for il in 1:nlayers, k in 1:nf
        bm[j, il, k] = newc[il, k]
    end
    return buried_k
end

function _column_resettle!(bm::AbstractArray{Float64,3}, j::Int,
                           res::AbstractVector{Float64}, nlayers::Int, nf::Int,
                           layer_mass::Float64;
                           newc::AbstractMatrix{Float64} = zeros(nlayers, nf),
                           target::Float64 = Inf, store = nothing, frozen = nothing,
                           tk::AbstractVector{Float64} = zeros(nf))
    fill!(newc, 0.0)
    il_new = 1; room = layer_mass
    @inbounds for il in 1:nlayers
        tot = 0.0
        for k in 1:nf
            tot += max(bm[j, il, k], 0.0)
        end
        rem = tot
        while rem > 1e-300 && il_new <= nlayers
            t = min(rem, room); f = t / tot
            for k in 1:nf
                newc[il_new, k] += max(bm[j, il, k], 0.0) * f
            end
            rem -= t; room -= t
            if room <= 1e-12 * layer_mass
                il_new += 1; room = layer_mass
            end
        end
    end
    have = 0.0
    @inbounds for il in 1:nlayers, k in 1:nf
        have += newc[il, k]
    end
    topup = min(nlayers * layer_mass, target) - have
    T = topup > 1e-12 * layer_mass ? topup : 0.0
    fill!(tk, 0.0)
    T > 0 && _substrate_take!(tk, T, res, store, frozen)
    @inbounds while il_new <= nlayers && topup > 1e-12 * layer_mass
        t = min(room, topup)
        for k in 1:nf
            newc[il_new, k] += t * tk[k] / T
        end
        topup -= t; room -= t
        if room <= 1e-12 * layer_mass
            il_new += 1; room = layer_mass
        end
    end
    @inbounds for il in 1:nlayers, k in 1:nf
        bm[j, il, k] = newc[il, k]
    end
    return nothing
end

@inline _sed_floor(state::CshoreState, j::Int, l::Int) = max(state.zb_hard[j, l], state.zmesh[j])
@inline _sed_cover(state::CshoreState, j::Int, l::Int) =
    state.zmesh[j] > -Inf ? min(state.hp[j, l], max(state.zb[j, l] - state.zmesh[j], 0.0)) : state.hp[j, l]

"""
    _cover_target(state, j, mpm) -> Float64

Column mass (kg/m²) of cell `j`'s cover above the floor; `Inf` without a floor.
"""
@inline function _cover_target(state::CshoreState, j::Int, mpm::Float64)
    l = state.cur_line
    zh = _sed_floor(state, j, l)
    zh > -1e29 || return Inf
    return max(0.0, state.zb[j, l] - zh) * mpm
end
@inline function _cover_target_at(state::CshoreState, j::Int, z::Float64, mpm::Float64)
    zh = _sed_floor(state, j, state.cur_line)
    zh > -1e29 || return Inf
    return max(0.0, z - zh) * mpm
end

@inline function _frozen_pure(state::CshoreState, j::Int, k::Int)
    @inbounds for kk in 1:size(state.frozen_mass, 2)
        kk == k && continue
        state.frozen_mass[j, kk] > 0.0 && return false
    end
    return true
end

"""
    _column_sync_cover!(state, config, l)

Make each column hold exactly its cover above the floor (capped at the window).
A risen floor freezes the column bottom and the buried store into
`state.frozen_mass`; a dropped floor returns that first, then the substrate.
One-fraction runs keep no frozen store.
"""
function _column_sync_cover!(state::CshoreState, config::CshoreConfig, l::Int)
    m = state.bed_mass; nl = size(m, 2); nf = size(m, 3)
    keep = nf > 1 && state.thermal !== nothing
    mpm = sediment(config.user).sg * 1000.0 * (1.0 - config.user.initial.composition.porosity)
    lm = mpm * config.user.initial.composition.layer_thickness
    newc = zeros(nl, nf)
    @inbounds for j in 1:state.jmax[l]
        target = min(nl * lm, _cover_target(state, j, mpm))
        have = 0.0
        for il in 1:nl, k in 1:nf
            have += max(m[j, il, k], 0.0)
        end
        if have < target - 1e-9 * lm
            _column_resettle!(m, j, view(state.reservoir_frac, j, :), nl, nf, lm; newc, target,
                              store = view(state.buried_mass, j, :), frozen = view(state.frozen_mass, j, :))
            MASS_DEBUG_ON[] && (MASS_DEBUG_COUNTERS.m_thaw_fed += target - have)
        elseif have > target + 1e-9 * lm
            excess = have - target
            for il in nl:-1:1
                excess > 0 || break
                tot = 0.0
                for k in 1:nf; tot += max(m[j, il, k], 0.0); end
                tot > 0 || continue
                take = min(tot, excess); f = 1.0 - take / tot
                for k in 1:nf
                    mk = max(m[j, il, k], 0.0)
                    keep && (state.frozen_mass[j, k] += mk - mk * f)
                    m[j, il, k] = mk * f
                end
                excess -= take
            end
            MASS_DEBUG_ON[] && (MASS_DEBUG_COUNTERS.m_refrozen += have - target)
        end
        cover = _cover_target(state, j, mpm)
        if isfinite(cover)
            col = 0.0; B = 0.0
            for il in 1:nl, k in 1:nf; col += max(m[j, il, k], 0.0); end
            for k in 1:nf; B += max(state.buried_mass[j, k], 0.0); end
            room = max(cover - col, 0.0)
            if B > room
                f = room / B
                for k in 1:nf
                    bk = max(state.buried_mass[j, k], 0.0)
                    keep && (state.frozen_mass[j, k] += bk - bk * f)
                    state.buried_mass[j, k] = bk * f
                end
            end
        end
    end
    return nothing
end

"""
    _transfer_column_mass!(state, config, d, r, M; pickup = nothing)

Move `M` kg/m² (of donor-cell area) from the top of cell `d`'s column onto cell `r` (slope failure, creep);
the per-fraction masses moved are added to `pickup` (kg/m², erosion positive) when given.
"""
function _transfer_column_mass!(state::CshoreState, config::CshoreConfig,
                                d::Int, r::Int, M::Float64;
                                pickup::Union{Nothing,AbstractMatrix{Float64}} = nothing)
    M > 0 || return nothing
    nl = size(state.bed_mass, 2); nf = size(state.bed_mass, 3)
    lm = sediment(config.user).sg * 1000.0 * (1.0 - config.user.initial.composition.porosity) *
         config.user.initial.composition.layer_thickness
    ws = state.exner_ws
    out_k = ws.col_out; bur_k = ws.col_bur; newc = ws.col_newc
    mpm = lm / config.user.initial.composition.layer_thickness
    _column_remove!(state.bed_mass, d, M, view(state.reservoir_frac, d, :), nl, nf, out_k, lm;
                    target = _cover_target(state, d, mpm), store = view(state.buried_mass, d, :),
                    frozen = view(state.frozen_mass, d, :), newc, tk = ws.col_tk)
    sc = state.dxc[d] / state.dxc[r]
    @inbounds for k in 1:nf
        pickup === nothing || (pickup[d, k] += out_k[k])
        out_k[k] *= sc
        pickup === nothing || (pickup[r, k] -= out_k[k])
    end
    _column_add!(state.bed_mass, r, out_k, nl, nf, lm, bur_k; newc)
    _bury_into_substrate!(state, r, bur_k)
    return nothing
end

"""
    apply_bed_exchange!(state, config, l, pickup; zb_before = nothing)

Column update for a process that has already set `zb` (aeolian): `pickup[j, k]`
in kg/m², erosion positive; `zb_before` is the bed before that process.
"""
function apply_bed_exchange!(state::CshoreState, config::CshoreConfig, l::Int,
                             pickup::Matrix{Float64};
                             zb_before::Union{Nothing,AbstractVector{Float64}} = nothing)
    jmax = size(pickup, 1); nf = size(pickup, 2); nlayers = size(state.bed_mass, 2)
    any(!iszero, pickup) || return nothing
    _column_exchange!(state, config, pickup, jmax, nlayers, nf; zb_before = zb_before)
    return nothing
end

"""
    update_bed_composition!(state, config, l, dt)

Per-sub-step bed update from `state.pickup_fractions` (kg/m², erosion
positive): per-fraction column update, then `zb += dm / (ρ_s·(1-n))` through
the per-step cap with carried debt, stopping at the floor.
"""
function update_bed_composition!(state::CshoreState, config::CshoreConfig,
                                   l::Int, dt::Float64)
    jmax_l = state.jmax[l]
    nf = size(state.bed_mass, 3)
    nlayers = size(state.bed_mass, 2)

    pickup = Matrix{Float64}(undef, jmax_l, nf)
    @inbounds for k in 1:nf, j in 1:jmax_l
        pickup[j, k] = state.pickup_fractions[j, k]
    end

    dm = Vector{Float64}(undef, jmax_l)
    @inbounds for j in 1:jmax_l
        s = 0.0
        for k in 1:nf
            s += pickup[j, k]
        end
        dm[j] = -s
    end
    if _ledger_on()
        mpm0 = sediment(config.user).sg * 1000.0 * (1.0 - config.user.initial.composition.porosity)
        s0 = 0.0
        @inbounds for j in 1:jmax_l; s0 += dm[j] * state.dxc[j]; end
        _ledger_add!("bed_dm_entry", s0 / mpm0)
    end

    _column_exchange!(state, config, pickup, jmax_l, nlayers, nf)

    ρs = sediment(config.user).sg * 1000.0
    one_minus_n = 1.0 - config.user.initial.composition.porosity
    mass_per_m = ρs * one_minus_n
    max_dz = config.user.numerics.max_dzb_per_step
    dqs = state.exner_ws.dq_slope; nfc = length(dqs)
    @inbounds for j in 1:jmax_l
        dm_j_eff = dm[j]
        dz_want = dm_j_eff / mass_per_m + state.dzb_debt[j, l]
        dz = dz_want
        dz_slope = -dt * ((j <= nfc ? dqs[j] : 0.0) - (j >= 2 ? dqs[j - 1] : 0.0)) / state.dxc[j]
        cap_j = max_dz + abs(dz_slope)
        if isfinite(max_dz) && max_dz > 0.0 && abs(dz_want) > cap_j
            dz = sign(dz_want) * cap_j
        end
        floor_dz = _sed_floor(state, j, l) - state.zb[j, l]
        if dz < floor_dz
            dz = floor_dz
        end
        _ledger_on() && _ledger_add!("bed_dz_vs_dm",
            (dz - dm_j_eff / mass_per_m) * state.dxc[j])
        state.dzb_debt[j, l] = dz_want - dz
        state.delzb[j, l] = dz
        state.zb[j, l] += dz
    end

    _accumulate_volumes!(state, config, l, jmax_l, dt)

    return nothing
end

"""
    active_layer_fractions!(state, config, l)

Fill `state.active_frac[j, k]`: the composition of the top
DOD = facDOD × Hrms (capped at the cover above the floor) of the column,
layer 1 where DOD ≤ 0. `bed_mass` is untouched.
"""
function active_layer_fractions!(state::CshoreState, config::CshoreConfig, l::Int)
    mf = multifraction(config.user)
    nf = size(state.bed_mass, 3)
    nlayers = size(state.bed_mass, 2)
    jmax_l = state.jmax[l]
    layer_h = mf.layer_thickness
    facDOD = mf.facDOD

    if nf ≤ 1
        @inbounds for j in 1:jmax_l
            state.active_frac[j, 1] = 1.0
        end
        return nothing
    end

    @inbounds for j in 1:jmax_l
        DOD = facDOD * state.hrms[j]
        DOD = min(DOD, _sed_cover(state, j, l))
        if DOD ≤ 0.0
            s = 0.0
            for k in 1:nf
                s += state.bed_mass[j, 1, k]
            end
            if s > 0
                for k in 1:nf
                    state.active_frac[j, k] = state.bed_mass[j, 1, k] / s
                end
            else
                for k in 1:nf
                    state.active_frac[j, k] = mf.initial_fractions[k]
                end
            end
            continue
        end

        n_full = isfinite(DOD) ? floor(Int, DOD / layer_h) : 0
        frac = (DOD - n_full * layer_h) / layer_h
        if n_full ≥ nlayers
            n_full = nlayers
            frac = 0.0
        end

        total_mass = 0.0
        for il in 1:n_full
            for k in 1:nf
                total_mass += state.bed_mass[j, il, k]
            end
        end
        if frac > 0 && (n_full + 1) ≤ nlayers
            for k in 1:nf
                total_mass += frac * state.bed_mass[j, n_full + 1, k]
            end
        end

        if total_mass > 0
            for k in 1:nf
                s = 0.0
                for il in 1:n_full
                    s += state.bed_mass[j, il, k]
                end
                if frac > 0 && (n_full + 1) ≤ nlayers
                    s += frac * state.bed_mass[j, n_full + 1, k]
                end
                state.active_frac[j, k] = s / total_mass
            end
        else
            for k in 1:nf
                state.active_frac[j, k] = mf.initial_fractions[k]
            end
        end
    end
    return nothing
end

"""
    smooth_active_composition!(state, config, l)

1-2-1 smooth of `state.active_frac` along x, per fraction, then renormalise each cell to sum 1.
"""
function smooth_active_composition!(state::CshoreState, config::CshoreConfig, l::Int)
    nf = size(state.active_frac, 2)
    nf ≤ 1 && return nothing
    jmax_l = state.jmax[l]
    jmax_l ≥ 3 || return nothing
    dx_ref = sum(view(state.dxf, 1:(jmax_l - 1))) / (jmax_l - 1)
    n_passes = smoothing_passes(config.user.numerics.composition_smoothing_length,
                                dx_ref, config.user.numerics.n_composition_smooth)
    n_passes ≤ 0 && return nothing

    @inbounds for k in 1:nf
        for _ in 1:n_passes
            smooth_tridiagonal!(view(state.active_frac, 1:jmax_l, k))
        end
    end

    @inbounds for j in 1:jmax_l
        s = 0.0
        for k in 1:nf
            v = state.active_frac[j, k]
            if v < 0.0
                state.active_frac[j, k] = 0.0
            else
                s += v
            end
        end
        if s > 0
            inv_s = 1.0 / s
            for k in 1:nf
                state.active_frac[j, k] *= inv_s
            end
        end
    end
    return nothing
end

"""
    _accumulate_volumes!(state, config, l, jmax, dt)

Cumulative transport volumes `vbx`, `vsx` (and `vby`, `vsy`, `vy` for oblique waves), cshore.f main 1174-1186. Output only.
"""
function _accumulate_volumes!(state::CshoreState, config::CshoreConfig, l::Int,
                              jmax::Int, dt::Float64)
    nf = size(state.qbx, 2)
    oblique = _angle_on(state, config)
    @inbounds for j in 1:jmax
        for k in 1:nf
            state.vbx[j, l] += dt * state.qbx[j, k]
            state.vsx[j, l] += dt * state.qsx[j, k]
            if oblique
                state.vby[j, l] += dt * state.qby[j, k]
                state.vsy[j, l] += dt * state.qsy[j, k]
                state.vy[j, l]  += dt * (state.qby[j, k] + state.qsy[j, k])
            end
        end
    end
    return nothing
end
