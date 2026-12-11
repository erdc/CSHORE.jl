# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

abstract type TransportMethod end

"""
    OriginalCshoreTransport

cshore.f SEDTRA: `QBX = bld·pb·gslope·ustd³` with erfc-based probabilities.
"""
struct OriginalCshoreTransport <: TransportMethod end

"""
    SvrTransport

Soulsby-Van Rijn (1997) bedload + suspended load formula.
"""
struct SvrTransport <: TransportMethod end

"""
    SizeAdaptiveTransport(gravel_threshold = GRAVEL_D)

Original CSHORE formula for d < threshold (Soulsby-van Rijn under
`v_transport`); cshore.f's stone/gravel branch (`_stone_ucb`; Kobayashi et al.
2010, Hicks 2010) for d ≥ threshold (default 2 mm).
"""
struct SizeAdaptiveTransport <: TransportMethod
    gravel_threshold::Float64
end
SizeAdaptiveTransport() = SizeAdaptiveTransport(GRAVEL_D)

_kobayashi_gravel(config::CshoreConfig) = config.user.bed.transport.formula === :size_adaptive

"""Watanabe (2008) parametric formula (ised=0) — not yet implemented."""
struct WatanabeTransport <: TransportMethod end

function _select_transport(formula::Symbol)
    if formula == :original
        return OriginalCshoreTransport()
    elseif formula == :size_adaptive
        return SizeAdaptiveTransport()
    elseif formula == :soulsby_vanrijn
        return SvrTransport()
    else
        error("Unknown transport_formula: $formula. Use :original, :size_adaptive, or :soulsby_vanrijn")
    end
end

default_transport(nf::Int) = OriginalCshoreTransport()

@inline function _extrapo_ramp!(F::AbstractMatrix{Float64},
                                 j_start::Int, j_end::Int,
                                 n_extrap::Int, nf::Int)
    j_start < j_end || return
    j_ramp_end = min(j_start + n_extrap, j_end)
    n_ramp = j_ramp_end - j_start
    @inbounds for k in 1:nf
        y = F[j_start, k]
        dely = y / (n_extrap + 1)
        for j in 1:n_ramp
            F[j_start + j, k] = y - dely * j
        end
        for j in (j_ramp_end + 1):j_end
            F[j, k] = 0.0
        end
    end
    return
end

"""
    _porous_gravel_ucb(config, d) -> Float64

Critical velocity √((s-1)·g·d·CSTABN) of cshore.f's stone/gravel transport on
a porous movable bed (IPERM=1, finite `PorousInput.cstabn`). NaN otherwise.
"""
@inline function _porous_gravel_ucb(config::CshoreConfig, d::Float64)
    st = config.user.structures
    (st === nothing || st.porous === nothing) && return NaN
    c = st.porous.cstabn
    isfinite(c) || return NaN
    return sqrt((sediment(config.user).sg - 1.0) * GRAV * d * c)
end

"""
    _stone_ucb(config, d) -> Float64

Critical velocity of class `d` in cshore.f's stone/gravel branch (RB =
GSD50S/USTD, BQ = BLD): every class on a porous movable bed
(`_porous_gravel_ucb`), else the gravel classes (d ≥ `GRAVEL_D`) of
`formula = :size_adaptive` with Nc = `GRAVEL_CSTABN` (Hicks 2010 eq. 4.26).
NaN where the class takes the sand branch. Callers multiply by √(hiding).
"""
@inline function _stone_ucb(config::CshoreConfig, d::Float64)
    u = _porous_gravel_ucb(config, d)
    isfinite(u) && return u
    (d >= GRAVEL_D && _kobayashi_gravel(config)) || return NaN
    return sqrt((sediment(config.user).sg - 1.0) * GRAV * d * GRAVEL_CSTABN)
end

@inline _stone_magnitude(config::CshoreConfig, ucb_g::Float64) = isfinite(ucb_g)

_qraw_sporo1(config::CshoreConfig) = isfinite(_porous_gravel_ucb(config, 1.0)) ?
    1.0 - config.user.structures.porous.snp : sediment(config.user).sporo1

@inline function _bedload_bq(state::CshoreState, config::CshoreConfig, bld::Float64, j::Int, gravel::Bool)
    state.igmild_now && return bld * (1.0 + 8.0 * state.qbreak[j])
    return gravel ? bld : bld * (0.5 + state.qbreak[j])
end

_stone_on_sand(config::CshoreConfig) =
    config.user.structures !== nothing && config.user.structures.stone_on_sand

"""
    _floor_through_flow(state, config, j, l) -> Bool

True where sediment passes over the non-erodible floor at node `j` as over an
alluvial bed: BRF = 1 and the Exner limiter bounds the net removal per
fraction. False in FORTRAN mode, for stone on sand, the wire mesh, porous
layers and thaw-front floors.
"""
@inline function _floor_through_flow(state::CshoreState, config::CshoreConfig, j::Int, l::Int)
    s = config.user.solver
    (s.exner === :fortran_change || s.fortran_numerics) && return false
    (_stone_on_sand(config) || has_porous(config.user)) && return false
    enforces_floor(config.user) || return false
    state.zmesh[j] > -Inf && return false
    return !_floor_is_thermal(state, j, l)
end

"""
    _floor_is_thermal(state, j, l) -> Bool

True when the floor at node `j` is the thaw front (above the initial user floor).
"""
@inline _floor_is_thermal(state::CshoreState, j::Int, l::Int) =
    state.thermal !== nothing && state.zb_hard[j, l] > state.thermal.zb_hard_init[j]

"""
    _transport_slope(state, config, j, l, n) -> Float64

Bed slope for every slope-dependent transport term: `bslope`, except at a node
at the foot of an exposed through-flow floor rising above it, where the slope
is one-sided on the sand side (as cshore.f next to an exposed wall, IVWALL = 2).
"""
@inline function _transport_slope(state::CshoreState, config::CshoreConfig, j::Int, l::Int, n::Int)
    @inbounds begin
        bs = state.bslope[j, l]
        (2 <= j <= n - 1) || return bs
        _exposed_floor(state, config, j, l) && return bs
        zj = state.zb[j, l]
        up = state.zb[j + 1, l] > zj && _exposed_floor(state, config, j + 1, l)
        dn = state.zb[j - 1, l] > zj && _exposed_floor(state, config, j - 1, l)
        up && dn && return 0.0
        up && return (zj - state.zb[j - 1, l]) / state.dxf[j - 1]
        dn && return (state.zb[j + 1, l] - zj) / state.dxf[j]
        return bs
    end
end
@inline _exposed_floor(state::CshoreState, config::CshoreConfig, j::Int, l::Int) =
    _sed_cover(state, j, l) < 0.01 && _floor_through_flow(state, config, j, l)

"""
    _supply_brf(state, config, j, l, d, bedlm) -> Float64

cshore.f's supply factor BRF (SEDTRA 4398-4415): `exp(-CPSTON·hp/d)` for stone
on sand (ISTSAN = 1), else `(cover/d)^bedlm` below one grain diameter, the cover
above the hard bottom or the wire mesh (ISEDAV = 2).
"""
@inline function _supply_brf(state::CshoreState, config::CshoreConfig, j::Int, l::Int,
                             d::Float64, bedlm::Float64)
    _floor_through_flow(state, config, j, l) && return 1.0
    if _stone_on_sand(config)
        return exp(-config.user.structures.cpston * state.hp[j, l] / d)
    end
    dum = state.hp[j, l]
    zm = state.zmesh[j]
    zm > -Inf && (dum = max(state.zb[j, l] - zm, 0.0))
    return dum ≥ d ? 1.0 : (max(dum, 0.0) / d)^bedlm
end

"""
    _decay_index(state, config, l, jmax_l) -> Int

Landward end of the seaward decay padding: cshore.f JDECAY = NINT(DECAYL/DX) with
DECAYL = min(XB(JSWL)/4, 2·TP·CP(1)), at least 2 (SEDTRA sets node 1 to node 2).
"""
function _decay_index(state::CshoreState, config::CshoreConfig, l::Int, jmax_l::Int)
    return max(2, _decay_node(state, config, l, jmax_l))
end
function _decay_node(state::CshoreState, config::CshoreConfig, l::Int, jmax_l::Int)
    decayl = min(state.xb[state.jswl[l]] / 4.0, 2.0 * state.wt[1] * state.cp[1])
    dl = isfinite(decayl) ? decayl : 2.0
    return is_telescoping(config.grid) ? searchsortedlast(view(state.xb, 1:jmax_l), state.xb[1] + dl) :
                                         _nint(dl / config.grid.dx)
end

@inline _per_share(q::Float64, f::Float64) = f > 0.0 ? q / f : 0.0

"""
    _unit_share_flux(method, state, config, mf, nf, j, l, k, iangle, iv_transport, bld, effb, efff, bedlm, isedav)

Bedload `qbx` and suspended volume `vs` of class `k` at wet-zone node `j` per unit surface
share (the kernels are linear in the share); from the kernel itself where the share is zero.
"""
function _unit_share_flux(method::TransportMethod, state::CshoreState, config::CshoreConfig, mf, nf::Int,
                          j::Int, l::Int, k::Int, iangle::Int, iv_transport::Int, bld::Float64,
                          effb::Float64, efff::Float64, bedlm::Float64, isedav::Int)
    nf == 1 && return state.qbx[j, k], state.vs[j, k]
    f = _availability(state, mf, j, k)
    f > 0.0 && return state.qbx[j, k] / f, state.vs[j, k] / f
    v_j = iv_transport == 1 ? state.vmean[j] : 0.0
    (j > state.jr || (state.ustd[j] ≤ 1e-10 && abs(v_j) ≤ 1e-3)) && return 0.0, 0.0
    m = state.qb_mag[j, k]
    r = (iangle == 0 || iv_transport == 1) ?
        _transport_kernel(method, state, config, j, l, k, 1.0, bld, effb, efff, bedlm, isedav) :
        _transport_kernel_oblique(state, config, j, l, k, 1.0, bld, effb, efff, bedlm, isedav)
    state.qb_mag[j, k] = m
    return r[1], r[end]
end

"""
    sedtra!(state, config, l; method)

Per-fraction transport rates on line `l` (cshore.f SEDTRA): fills `gslope`,
`aslope`, `pb`, `ps`, `vs`, `qbx`, `qsx` (m²/s), `q = (qbx + qsx)/sporo1` and
the smoothed `q_total`.
"""
function sedtra!(state::CshoreState, config::CshoreConfig, l::Int;
                 method::TransportMethod=_select_transport(config.user.bed.transport.formula))
    iangle = Int(_angle_on(state, config))
    iroll = Int(config.user.hydro.roller)

    jmax_l = state.jmax[l]
    jr     = state.jr
    sed    = sediment(config.user)
    tanphi = sed.tanphi
    sporo1 = _qraw_sporo1(config)
    effb   = sed.effb
    efff   = sed.efff
    bld    = sed.bld
    slp    = sed.slp
    bedlm  = sed.bedlm
    isedav = enforces_floor(config.user) ? 1 : 0

    mf    = multifraction(config.user)
    nf    = nfractions(mf)
    nlayers = mf.nlayers

    gslmax = 10.0
    bslop1 = -tanphi * (gslmax - 1.0) / gslmax
    bslop2 =  tanphi * (gslmax + 1.0) / (gslmax + 2.0)

    let mode = config.user.bed.transport.igmild, js = state.jswl[l]
        state.igmild_now = mode !== :off && has_porous(config.user) &&
            (mode === :on || state.time == first(config.user.forcing.time)) && js < jmax_l &&
            state.bslope[js, l] < 0.5 * tanphi && !config.user.hydro.transmission &&
            _hp_por(state, js, l) != 0.0
    end
    if state.wall_exposed && jmax_l >= 3
        state.bslope[jmax_l, l] = 0.0
        state.bslope[jmax_l - 1, l] = (state.zb[jmax_l - 1, l] - state.zb[jmax_l - 2, l]) / state.dxf[jmax_l - 2]
    end
    fill!(state.qb_mag, 0.0)
    gslraw = Vector{Float64}(undef, jmax_l)
    aslraw = Vector{Float64}(undef, jmax_l)
    ts = state.exner_ws.tslope
    @inbounds for j in 1:jmax_l
        ts[j] = _transport_slope(state, config, j, l, jmax_l)
    end
    @inbounds for j in 1:jmax_l
        bs = ts[j]
        if bs < 0.0
            gslraw[j] = bs > bslop1 ? tanphi / (tanphi + bs) : gslmax
        else
            gslraw[j] = bs < bslop2 ? (tanphi - 2 * bs) / (tanphi - bs) : -gslmax
            state.igmild_now && gslraw[j] < 0.0 && (gslraw[j] = 0.0)
        end
        a = slp
        if bs > 0.0
            a += sqrt(bs / tanphi)
        end
        aslraw[j] = a
    end
    state.gslope[1:jmax_l] .= gslraw
    state.aslope[1:jmax_l] .= aslraw
    smooth_field!(view(state.gslope, 1:jmax_l), config, state.hrms[1]; itime = state.itime)
    smooth_field!(view(state.aslope, 1:jmax_l), config, state.hrms[1]; itime = state.itime)

    if config.user.bed.transport.hiding_exposure && nf > 1
        update_hiding!(state, config, jmax_l)
    end
    jdecay = _decay_index(state, config, l, jmax_l)
    fortran = config.user.solver.fortran_numerics
    jpad = fortran ? _decay_node(state, config, l, jmax_l) : jdecay
    stale = fortran && config.user.solver.seaward_decay_padding && jpad > jr ?
            (state.qbx[jpad, 1:nf], state.qsx[jpad, 1:nf], state.q[jpad, 1:nf]) : nothing

    fill!(view(state.qbx, 1:jmax_l, :), 0.0)
    fill!(view(state.qsx, 1:jmax_l, :), 0.0)
    fill!(view(state.qby, 1:jmax_l, :), 0.0)
    fill!(view(state.qsy, 1:jmax_l, :), 0.0)
    fill!(view(state.pb,  1:jmax_l, :), 0.0)
    fill!(view(state.ps,  1:jmax_l, :), 0.0)
    fill!(view(state.vs,  1:jmax_l, :), 0.0)
    fill!(view(state.q,   1:jmax_l, :), 0.0)
    fill!(view(state.pickup_fractions, 1:jmax_l, :), 0.0)
    fill!(view(state.q_total, 1:jmax_l), 0.0)
    qraw_total = zeros(Float64, jmax_l)

    iv_transport = Int(config.user.hydro.v_transport)
    hmin_ot = fortran ? swash_hwdmin_floor(config) : 0.001
    @inbounds for j in 1:jr
        ustd_j = state.ustd[j]
        v_j    = iv_transport == 1 ? state.vmean[j] : 0.0
        if ustd_j ≤ 1e-10 && abs(v_j) ≤ 1e-3
            continue
        end

        qraw_acc = 0.0
        for k in 1:nf
            comp_k = state.active_frac[j, k]
            if comp_k ≤ 0 && sum(view(state.active_frac, j, :)) ≤ 0
                comp_k = mf.initial_fractions[k]
            end
            if iangle == 0 || iv_transport == 1
                qb_k, qs_k, pb_k, ps_k, vs_k = _transport_kernel(
                    method, state, config, j, l, k, comp_k, bld, effb, efff, bedlm, isedav,
                )
                state.qby[j, k] = 0.0
                state.qsy[j, k] = 0.0
            else
                qb_k, qs_k, qby_k, qsy_k, pb_k, ps_k, vs_k = _transport_kernel_oblique(
                    state, config, j, l, k, comp_k, bld, effb, efff, bedlm, isedav,
                )
                state.qby[j, k] = qby_k
                state.qsy[j, k] = qsy_k
            end
            state.pb[j, k]  = pb_k
            state.ps[j, k]  = ps_k
            state.vs[j, k]  = vs_k
            state.qbx[j, k] = qb_k

            if state.slpot > 0.0 && state.qo[l] != 0.0
                qs_k += state.slpot * vs_k * state.qo[l] / max(state.h[j], hmin_ot)
            end

            state.qsx[j, k] = qs_k
            qraw_k = (qb_k + qs_k) / sporo1
            state.q[j, k] = qraw_k
            qraw_acc += qraw_k
        end
        qraw_total[j] = qraw_acc
    end

    if config.user.solver.seaward_decay_padding && jdecay ≤ jr
        @inbounds for k in 1:nf
            qb_d = state.qbx[jdecay, k]
            qs_d = state.qsx[jdecay, k]
            q_d  = state.q[jdecay, k]
            for j in 1:(jdecay - 1)
                state.qbx[j, k] = qb_d
                state.qsx[j, k] = qs_d
                state.q[j, k]   = q_d
            end
            if iangle == 1
                state.qby[1, k] = state.qby[2, k]
                state.qsy[1, k] = state.qsy[2, k]
            end
        end
        q_d_total = qraw_total[jdecay]
        qmax = 0.0
        @inbounds for j in jdecay:jr; qmax = max(qmax, abs(qraw_total[j])); end
        if qmax > 0.0 && abs(q_d_total) > 0.25 * qmax
            @warn "transport is still active at the seaward end of the decay padding (x = $(round(state.xb[jdecay]; digits = 1)) m: " *
                  "|q| there is $(round(Int, 100 * abs(q_d_total) / qmax)) % of the profile maximum). The seaward boundary is too " *
                  "shallow for this forcing and sediment will pile up at that point; extend the profile offshore." maxlog = 1
        end
        @inbounds for j in 1:(jdecay - 1)
            qraw_total[j] = q_d_total
        end
    elseif stale !== nothing
        qb_s, qs_s, q_s = stale
        @inbounds for k in 1:nf, j in 1:jpad
            state.qbx[j, k] = qb_s[k]
            state.qsx[j, k] = qs_s[k]
            state.q[j, k]   = q_s[k]
        end
        q_s_total = sum(q_s)
        @inbounds for j in 1:jpad
            qraw_total[j] = q_s_total
        end
    end

    jwd   = state.jwd
    jdry  = state.jdry
    swash_active = (jdry > jr) && (jwd > 0)

    if swash_active
        _awd = _swash_awd(config)
        agwd_val = _awd^2
        uswd_fortran = config.user.solver.smoothing_operator === :fortran_boxcar
        aqwd_val = 0.75 * sqrt(pif()) * _awd
        pond_on = _ponding(config) && state.nopond == 0
        pond_qwx(j) = !pond_on ? state.qo[l] :
            j >= state.jx2 ? state.qm :
            (j > state.jxw ? state.qo[l] - (state.qo[l] - state.qm) * (state.xb[j] - state.xb[state.jxw]) /
                                            (state.xb[state.jx2] - state.xb[state.jxw]) : state.qo[l])
        if uswd_fortran
            @inbounds for j in jwd:min(jdry, jmax_l)
                (state.h[j] > 0.0 && state.pwet[j] > 0.0) || continue
                qwx_j = pond_qwx(j)
                (has_porous(config.user) || has_infiltration(config.user)) && (qwx_j = state.qo[l] - state.qp[j])
                state.uswd[j] = qwx_j / state.h[j] - aqwd_val * sqrt(GRAV * state.h[j] / state.pwet[j])
            end
        end
        slpot_val = state.slpot
        qo_l = state.qo[l]
        hwdmin = swash_hwdmin_floor(config)

        hdip = Vector{Float64}(undef, jmax_l)
        @inbounds for j in 1:jmax_l; hdip[j] = max(state.h[j], hwdmin); end
        jcr = state.jcrest[l]
        wall = config.user.structures !== nothing && config.user.structures.wall
        zbpeak = state.zb[jwd, l]
        @inbounds for j in (jwd + 1):(wall ? jwd : min(jcr, jdry - 1))
            if state.zb[j - 1, l] < state.zb[j, l] && state.zb[j, l] >= state.zb[min(j + 1, jmax_l), l]
                zbpeak = state.zb[j, l]
            end
            dum = zbpeak - state.zb[j, l]
            hdip[j] = max(dum, state.h[j])
        end
        if (config.user.hydro.transmission || _ponding(config)) && jwd >= jcr && jwd + 1 < jdry
            j = jwd + 1
            if state.zb[j - 1, l] < state.zb[j, l] && state.zb[j, l] >= state.zb[min(j + 1, jmax_l), l]
                zbpeak = state.zb[j, l]
            end
            hdip[j] = max(zbpeak - state.zb[j, l], state.h[j])
        end
        if !wall && jdry <= jmax_l && jcr < jdry
            zbpeak = state.zb[min(jdry, jmax_l), l]
            @inbounds for j in (min(jdry, jmax_l) - 1):-1:(jcr + 1)
                if j >= 2 && state.zb[j - 1, l] < state.zb[j, l] &&
                   state.zb[j, l] >= state.zb[min(j + 1, jmax_l), l]
                    zbpeak = state.zb[j, l]
                end
                dum = zbpeak - state.zb[j, l]
                hdip[j] = max(dum, state.h[j])
            end
        end

        jext = jwd + _nint(4.2 * state.hrms[1] / config.grid.dx)

        @inbounds for k in 1:nf
            d_k      = mf.grain_sizes[k]
            ws_k     = state.ws_fractions[k]
            gsd50s_k = state.gsd50s_fractions[k]

            csedia_k = 2.0 * d_k
            pbwd = Vector{Float64}(undef, jmax_l)
            pswd = Vector{Float64}(undef, jmax_l)
            vswd = Vector{Float64}(undef, jmax_l)
            qbxwd = Vector{Float64}(undef, jmax_l)
            qsxwd = Vector{Float64}(undef, jmax_l)
            qbywd = iangle == 1 ? Vector{Float64}(undef, jmax_l) : qbxwd
            qsywd = iangle == 1 ? Vector{Float64}(undef, jmax_l) : qsxwd

            vbf  = 1.0
            blds_k = 1.0
            qb_u, vs_u = _unit_share_flux(method, state, config, mf, nf, jwd, l, k, iangle, iv_transport,
                                          bld, effb, efff, bedlm, isedav)
            stone_k = _stone_magnitude(config, _stone_ucb(config, d_k))
            kmag = stone_k ? zeros(Float64, jmax_l) : qbxwd
            qbx_q = state.igmild_now ? state.qbx[:, k] : nothing

            for j in jwd:min(jdry, jmax_l)
                hj = uswd_fortran && state.h[j] > 0.0 ? state.h[j] : max(state.h[j], hwdmin)
                pw_j = state.pwet[j]
                pw_j = max(pw_j, 1e-10)

                fb2_j = max(state.fb2[j, l], 1e-10)
                ucb_g = _stone_ucb(config, d_k)
                gsd50s_jk = gsd50s_k * state.hiding[j, k]
                ucb = isfinite(ucb_g) ? ucb_g * sqrt(state.hiding[j, k]) : (d_k < csedia_k ? sqrt(gsd50s_jk / fb2_j) : gsd50s_jk)
                ucs = ws_k / fb2_j^0.333333

                pwagh = pw_j / max(agwd_val * GRAV * hj, 1e-20)
                pbwd[j] = probwd(pw_j, pwagh, state.uswd[j], ucb)
                pswd[j] = probwd(pw_j, pwagh, state.uswd[j], ucs)
                pswd[j] = min(pswd[j], pbwd[j])

                slope_fac = sqrt(1.0 + state.bslope[j, l]^2)
                fj = (nf == 1 || j == jwd) ? 1.0 : _availability(state, mf, j, k)
                vswd[j] = vbf * fj * pswd[j] * slope_fac

                ustd_swash_j = state.ustd[j]
                qbxwd[j] = blds_k * fj * pbwd[j] * state.gslope[j] * ustd_swash_j^3
                stone_k && (kmag[j] = j == jwd ? state.qb_mag[j, k] : abs(blds_k) * fj * pbwd[j] * ustd_swash_j^3)

                if j == jwd
                    if vswd[j] > 1e-20
                        vbf = vs_u / vswd[j]
                    else
                        vbf = 0.0
                    end
                    vswd[j] = state.vs[j, k]
                    if abs(qbxwd[j]) > 1e-20
                        blds_k = qb_u / qbxwd[j]
                    else
                        blds_k = bld
                    end
                    qbxwd[j] = state.qbx[j, k]
                end

                if abs(isedav) >= 1 || _stone_on_sand(config)
                    brf = _supply_brf(state, config, j, l, d_k, bedlm)
                    wall || (vswd[j] *= brf)
                    qbxwd[j] *= brf
                    (stone_k && j > jwd) && (kmag[j] *= brf)
                end

                qsxwd[j] = state.aslope[j] * state.umean[j] * vswd[j]

                if slpot_val > 0.0
                    hdip_j = max(hdip[j], hwdmin)
                    dumq = qo_l
                    if pond_on
                        (j >= jcr && j < state.jx2) && (dumq = state.qd)
                        j >= state.jx2 && (dumq = state.qm)
                    end
                    qsxwd[j] += slpot_val * vswd[j] * dumq / hdip_j
                end

                if j > jcr
                    qsxwd[j] *= state.gslope[j]
                end

                if state.igmild_now
                    j <= jext && (qbxwd[j] = qbxwd[jwd]; stone_k && (kmag[j] = kmag[jwd]))
                    if j == jwd
                        for jj in (jwd + 1):jr
                            state.qbx[jj, k] = state.qbx[jwd, k]
                        end
                    end
                end
                if iangle == 1
                    ustd_j = state.ustd[j]
                    if ustd_j > 0.0
                        us = state.umean[j] / ustd_j
                        dumy = (1.0 + us * us) * state.vmean[j] / ustd_j + 2.0 * us * state.stheta[j]
                        qbywd[j] = qbxwd[j] * dumy / state.gslope[j]
                    else
                        qbywd[j] = 0.0
                    end
                    qsywd[j] = state.vmean[j] * vswd[j]
                end
            end

            if pond_on && min(jdry, jmax_l) > state.jxw
                dlen = (state.xb[state.jx2] - state.xb[state.jxw]) / slpot_val
                for j in (state.jxw + 1):min(jdry, jmax_l)
                    att = exp(-(state.xb[j] - state.xb[state.jxw]) / dlen)
                    pbwd[j] *= att; vswd[j] *= att; pswd[j] *= att
                    qbxwd[j] *= att; qsxwd[j] *= att
                    stone_k && (kmag[j] *= att)
                    iangle == 1 && (qbywd[j] *= att; qsywd[j] *= att)
                end
            end

            jd = min(jdry, jmax_l)
            if jd > jr
                tranwd!(view(state.pb,  :, k), jr, view(pbwd,  :), jwd, jd)
                tranwd!(view(state.ps,  :, k), jr, view(pswd,  :), jwd, jd)
                tranwd!(view(state.vs,  :, k), jr, view(vswd,  :), jwd, jd)
                tranwd!(view(state.qbx, :, k), jr, view(qbxwd, :), jwd, jd)
                stone_k && tranwd!(view(state.qb_mag, :, k), jr, view(kmag, :), jwd, jd)
                tranwd!(view(state.qsx, :, k), jr, view(qsxwd, :), jwd, jd)
                qbx_q === nothing || tranwd!(qbx_q, jr, view(qbxwd, :), jwd, jd)
                if iangle == 1
                    tranwd!(view(state.qsy, :, k), jr, view(qsywd, :), jwd, jd)
                    tranwd!(view(state.qby, :, k), jr, view(qbywd, :), jwd, jd)
                end
            end

            for j in jwd:jd
                qraw_k = ((qbx_q === nothing ? state.qbx[j, k] : qbx_q[j]) + state.qsx[j, k]) / sporo1
                state.q[j, k] = qraw_k
                qraw_total[j] += qraw_k
            end
        end

        jd = min(jdry, jmax_l)
        config.user.hydro.submerged_transmission && (jd = min(max(jdry, jr), jmax_l))
        if config.user.hydro.transmission && jdry == state.jsl1
            jsl = state.jsl; jsl1 = state.jsl1
            if jsl < jmax_l
                @inbounds for k in 1:nf
                    gsd50s_k = state.gsd50s_fractions[k]; ws_k = state.ws_fractions[k]; d_k = mf.grain_sizes[k]
                    ucb_g = _stone_ucb(config, d_k)
                    smag = _stone_magnitude(config, ucb_g)
                    bq = 1.0; vbf = 1.0
                    fr = nf == 1 ? 1.0 : _availability(state, mf, jsl1, k)
                    for j in jsl:jmax_l
                        fj = nf == 1 ? 1.0 : _availability(state, mf, j, k)
                        fx = j == jsl ? 1.0 : fj
                        ustd_j = state.ustd[j]
                        rb = isfinite(ucb_g) ? ucb_g * sqrt(state.hiding[j, k]) / ustd_j :
                                               sqrt(gsd50s_k * state.hiding[j, k] / state.fb2[j, l]) / ustd_j
                        rs = ws_k / ustd_j / state.fb2[j, l]^0.3333
                        us = state.umean[j] / ustd_j
                        state.pb[j, k] = 0.5 * (erfcc((rb + us) / SQR2) + erfcc((rb - us) / SQR2))
                        state.ps[j, k] = 0.5 * (erfcc((rs + us) / SQR2) + erfcc((rs - us) / SQR2))
                        state.ps[j, k] > state.pb[j, k] && (state.ps[j, k] = state.pb[j, k])
                        state.vs[j, k] = state.ps[j, k] * vbf * fx * sqrt(1.0 + state.bslope[j, l]^2)
                        state.qbx[j, k] = bq * fx * state.pb[j, k] * state.gslope[j] * ustd_j^3
                        if j == jsl
                            vs_u = _per_share(state.vs[jsl1, k], fr); qb_u = _per_share(state.qbx[jsl1, k], fr)
                            vbf = state.vs[j, k] > 1e-20 ? vs_u / state.vs[j, k] : 0.0
                            state.vs[j, k] = vs_u * fj
                            bq = abs(state.qbx[j, k]) > 1e-20 ? qb_u / state.qbx[j, k] : bld
                            state.qbx[j, k] = qb_u * fj
                        end
                        smag && (state.qb_mag[j, k] = j == jsl ? _per_share(state.qb_mag[jsl1, k], fr) * fj :
                                                                 abs(bq) * fx * state.pb[j, k] * ustd_j^3)
                        if abs(isedav) >= 1 || _stone_on_sand(config)
                            brf = _supply_brf(state, config, j, l, d_k, bedlm)
                            state.vs[j, k] *= brf
                            state.qbx[j, k] *= brf
                            smag && (state.qb_mag[j, k] *= brf)
                        end
                        state.qsx[j, k] = state.aslope[j] * state.umean[j] * state.vs[j, k]
                        state.q[j, k] = (state.qbx[j, k] + state.qsx[j, k]) / sporo1
                        if iangle == 1
                            state.qby[j, k] = 0.0; state.qsy[j, k] = 0.0
                        end
                    end
                end
                @inbounds for j in jsl:jmax_l
                    acc = 0.0
                    for k in 1:nf; acc += state.q[j, k]; end
                    qraw_total[j] = acc
                end
            end
        elseif jd < jmax_l
            hrms_max = maximum(config.user.forcing.hrms)
            n_extrap = 1 + round(Int, hrms_max / (2.0 * state.dxf[jd]))
            (config.user.solver.exner === :fortran_change || config.user.solver.fv_landward_tail) &&
                (n_extrap = 1 + round(Int, state.hrms[1] / (2.0 * state.dxf[min(jd, jmax_l - 1)])))
            if uswd_fortran
                npe = fortran_npe(config, state.itime, state.hrms[1])
                for k in 1:nf
                    extrapo_taper!(view(state.qbx, :, k), jd + 1, jmax_l, npe)
                    extrapo_taper!(view(state.qsx, :, k), jd + 1, jmax_l, npe)
                    extrapo_taper!(view(state.pb,  :, k), jd + 1, jmax_l, npe)
                    extrapo_taper!(view(state.ps,  :, k), jd + 1, jmax_l, npe)
                    extrapo_taper!(view(state.vs,  :, k), jd + 1, jmax_l, npe)
                    if iangle == 1
                        extrapo_taper!(view(state.qby, :, k), jd + 1, jmax_l, npe)
                        extrapo_taper!(view(state.qsy, :, k), jd + 1, jmax_l, npe)
                    end
                end
            else
                _extrapo_ramp!(view(state.qbx, :, :), jd, jmax_l, n_extrap, nf)
                _extrapo_ramp!(view(state.qsx, :, :), jd, jmax_l, n_extrap, nf)
                if iangle == 1
                    _extrapo_ramp!(view(state.qby, :, :), jd, jmax_l, n_extrap, nf)
                    _extrapo_ramp!(view(state.qsy, :, :), jd, jmax_l, n_extrap, nf)
                end
            end
            @inbounds for j in (jd + 1):jmax_l
                acc = 0.0
                for k in 1:nf
                    qk = (state.qbx[j, k] + state.qsx[j, k]) / sporo1
                    state.q[j, k] = qk
                    acc += qk
                end
                qraw_total[j] = acc
            end
        end

        @inbounds for j in jwd:min(jdry, jmax_l)
            acc = 0.0
            for k in 1:nf; acc += state.q[j, k]; end
            qraw_total[j] = acc
        end

    elseif (config.user.solver.exner === :fortran_change || config.user.solver.fv_landward_tail) && jr < jmax_l
        npe = config.user.solver.smoothing_operator === :fortran_boxcar ?
              fortran_npe(config, state.itime, state.hrms[1]) :
              1 + round(Int, state.hrms[1] / (2.0 * state.dxf[min(jr, jmax_l - 1)]))
        jr1 = jr + 1
        je = jr1
        if qraw_total[jr] < 0.0
            tanphi = sediment(config.user).tanphi
            while state.bslope[je, l] > tanphi
                je += 1
                je >= jmax_l && break
            end
        end
        jd = je - jr
        if jd >= 2
            @inbounds for j in jr1:(je - 1)
                qraw_total[j] = (je - j) / jd * qraw_total[jr]
            end
        end
        @inbounds for k in 1:nf
            extrapo_taper!(view(state.qbx, :, k), jr1, jmax_l, npe)
            extrapo_taper!(view(state.qsx, :, k), jr1, jmax_l, npe)
            extrapo_taper!(view(state.pb, :, k),  jr1, jmax_l, npe)
            extrapo_taper!(view(state.ps, :, k),  jr1, jmax_l, npe)
            extrapo_taper!(view(state.vs, :, k),  jr1, jmax_l, npe)
            if iangle == 1
                extrapo_taper!(view(state.qby, :, k), jr1, jmax_l, npe)
                extrapo_taper!(view(state.qsy, :, k), jr1, jmax_l, npe)
            end
            for j in jr1:jmax_l
                state.q[j, k] = (state.qbx[j, k] + state.qsx[j, k]) / sporo1
            end
            if jd >= 2
                for j in jr1:(je - 1)
                    state.q[j, k] = (je - j) / jd * state.q[jr, k]
                end
            end
            extrapo_taper!(view(state.q, :, k), je, jmax_l, npe)
        end
        extrapo_taper!(qraw_total, je, jmax_l, npe)
    else
        if jr < jmax_l
            hrms_max = maximum(config.user.forcing.hrms)
            n_extrap = 1 + round(Int, hrms_max / (2.0 * state.dxf[jr]))
            _extrapo_ramp!(view(state.qbx, :, :), jr, jmax_l, n_extrap, nf)
            _extrapo_ramp!(view(state.qsx, :, :), jr, jmax_l, n_extrap, nf)
            if iangle == 1
                _extrapo_ramp!(view(state.qby, :, :), jr, jmax_l, n_extrap, nf)
                _extrapo_ramp!(view(state.qsy, :, :), jr, jmax_l, n_extrap, nf)
            end
            @inbounds for j in (jr + 1):jmax_l
                acc = 0.0
                for k in 1:nf
                    qk = (state.qbx[j, k] + state.qsx[j, k]) / sporo1
                    state.q[j, k] = qk
                    acc += qk
                end
                qraw_total[j] = acc
            end
        end
    end

    if fortran && jmax_l ≥ 2
        @inbounds for k in 1:nf
            state.qbx[1, k] = state.qbx[2, k]
            state.qsx[1, k] = state.qsx[2, k]
            state.q[1, k]   = state.q[2, k]
            if iangle == 1
                state.qby[1, k] = state.qby[2, k]
                state.qsy[1, k] = state.qsy[2, k]
            end
        end
        qraw_total[1] = qraw_total[2]
    end
    if jmax_l ≥ 2
        @inbounds for k in 1:nf
            state.qbx[jmax_l, k] = state.qbx[jmax_l - 1, k]
            state.qsx[jmax_l, k] = state.qsx[jmax_l - 1, k]
            state.q[jmax_l, k]   = state.q[jmax_l - 1, k]
            if iangle == 1 && !config.user.solver.fortran_numerics
                state.qby[jmax_l, k] = state.qby[jmax_l - 1, k]
                state.qsy[jmax_l, k] = state.qsy[jmax_l - 1, k]
            end
        end
        qraw_total[jmax_l] = qraw_total[jmax_l - 1]
    end

    if config.user.bed.floor_transport_limit && jmax_l ≥ 2
        numx = 3; hmin = 0.01
        hpv(i) = 1 ≤ i ≤ jmax_l ? state.hp[i, l] : 10.0
        qbxeq = zeros(jmax_l); qsxeq = zeros(jmax_l)
        @inbounds for k in 1:nf
            for j in 1:jmax_l
                qbxeq[j] = state.qbx[j, k]; qsxeq[j] = state.qsx[j, k]
            end
            smag = _stone_magnitude(config, _stone_ucb(config, mf.grain_sizes[k]))
            for j in 2:jmax_l
                min(hpv(j + numx), state.hp[j, l], hpv(j - numx)) > hmin && continue
                state.qbx[j, k] = min(state.qbx[j - 1, k], qbxeq[j])
                smag && (state.qb_mag[j, k] = qbxeq[j] != 0.0 ?
                         state.qb_mag[j, k] * min(1.0, abs(state.qbx[j, k] / qbxeq[j])) : 0.0)
            end
            for j in (jmax_l - 1):-1:1
                if min(hpv(j + numx), state.hp[j, l], hpv(j - numx)) ≤ hmin
                    state.qsx[j, k] = max(state.qsx[j + 1, k], qsxeq[j])
                end
                den = state.aslope[j] * state.umean[j]
                den != 0.0 && (state.vs[j, k] = state.qsx[j, k] / den)
                state.q[j, k] = (state.qbx[j, k] + state.qsx[j, k]) / sporo1
            end
        end
        @inbounds for j in 1:(jmax_l - 1)
            acc = 0.0
            for k in 1:nf
                acc += state.q[j, k]
            end
            qraw_total[j] = acc
        end
    end

    state.q_total[1:jmax_l] .= qraw_total
    smooth_field!(view(state.q_total, 1:jmax_l), config, state.hrms[1]; itime = state.itime)

    if veg_drag(config.user) !== nothing && config.user.vegetation.root_binding &&
       size(state.uproot, 1) >= jmax_l
        veg = veg_drag(config.user)
        if size(veg.vegrd, 1) >= jmax_l
            root_ref = 500.0
            max_reduction = 0.30
            @inbounds for j in 1:jmax_l
                rd = veg.vegrd[j, l]
                nn_veg = veg.vegn[j, l]
                (rd > 0.0 && nn_veg > 0.0 && state.uproot[j, l] == 1.0) || continue
                zb0 = state.vegzr[j, l] + veg.vegrh[j, l]
                (state.vegzr[j, l] < state.zb[j, l] <= zb0 + 0.01) || continue
                rf = clamp(nn_veg * rd / root_ref, 0.0, max_reduction)
                scale = 1.0 - rf
                state.q_total[j] *= scale
                for k in 1:nf
                    state.qbx[j, k] *= scale
                    state.qsx[j, k] *= scale
                    state.q[j, k]   *= scale
                end
            end
        end
    end

    return state
end

@inline function _skew_coupling(config::CshoreConfig)
    nl = nonlinearity(config)
    return nl.skewness, nl.asymmetry
end

@inline function _xbeach_slope_suspended(config::CshoreConfig, state::CshoreState, j::Int, l::Int, vs::Float64, u_adv::Float64)
    f = config.user.bed.transport.xbeach_facsl
    f > 0.0 || return 0.0
    return -f * vs * abs(u_adv) * state.exner_ws.tslope[j]
end
@inline function _xbeach_slope_bedload(config::CshoreConfig, state::CshoreState, j::Int, l::Int, qb::Float64)
    f = config.user.bed.transport.xbeach_facsl
    f > 0.0 || return qb
    return qb - f * abs(qb) * state.exner_ws.tslope[j]
end

@inline _umean_tr(config::CshoreConfig, state::CshoreState, j::Int) =
    config.user.bed.transport.swash_transport_unblended ? state.umean_wave[j] : state.umean[j]
@inline _ustd_tr(config::CshoreConfig, state::CshoreState, j::Int) =
    config.user.bed.transport.swash_transport_unblended ? state.ustd_wave[j] : state.ustd[j]

"""
    _transport_kernel(::OriginalCshoreTransport, ...)

cshore.f SEDTRA bedload and suspended load, weighted by the availability `comp_k`.
"""
@inline function _transport_kernel(::OriginalCshoreTransport,
                                   state::CshoreState, config::CshoreConfig,
                                   j::Int, l::Int, k::Int, comp_k::Float64,
                                   bld::Float64, effb::Float64, efff::Float64,
                                   bedlm::Float64, isedav::Int)
    mf  = multifraction(config.user)
    sed = sediment(config.user)
    ustd_j = _ustd_tr(config, state, j)
    us     = state.usta[j]

    d_k      = mf.grain_sizes[k]
    ws_k     = state.ws_fractions[k]
    gsd50s_k = state.gsd50s_fractions[k]
    wfsgm1_k = ws_k * (sed.sg - 1.0)

    v_j = config.user.hydro.v_transport ? state.vmean[j] : 0.0
    ustd_eff = sqrt(ustd_j * ustd_j + v_j * v_j)
    ustd_eff = max(ustd_eff, 1e-10)

    ucb_g = _stone_ucb(config, d_k)
    rb = isfinite(ucb_g) ? ucb_g * sqrt(state.hiding[j, k]) / ustd_eff :
                           sqrt(max(gsd50s_k * state.hiding[j, k] / state.fb2[j, l], 0.0)) / ustd_eff
    rs = ws_k / ustd_eff / state.fb2[j, l]^0.3333

    pb_k = 0.5 * (erfcc((rb + us) / SQR2) + erfcc((rb - us) / SQR2))
    ps_k = 0.5 * (erfcc((rs + us) / SQR2) + erfcc((rs - us) / SQR2))
    ps_k = min(ps_k, pb_k)

    slope_fac = sqrt(1.0 + state.bslope[j, l]^2)
    db_eff = config.user.hydro.roller ? state.rbeta[j] * state.rq[j] : state.dbsta[j]
    vs_k = ps_k * (efff * state.dfsta[j] + effb * db_eff) / wfsgm1_k
    vs_k *= slope_fac

    bq = _bedload_bq(state, config, bld, j, isfinite(ucb_g))
    qbx_k = bq * pb_k * state.gslope[j] * ustd_eff^3
    smag = _stone_magnitude(config, ucb_g)
    mag_k = smag ? bq * pb_k * ustd_eff^3 : 0.0

    if nonlinearity(config).enabled
        fsk_j, fas_j = _skew_coupling(config)
        qbx_k += bq * pb_k * state.gslope[j] * ustd_eff^3 *
                 (fsk_j * state.skewness[j] - fas_j * state.asymmetry[j])
        mag_k *= abs(1.0 + fsk_j * state.skewness[j] - fas_j * state.asymmetry[j])
    end

    if abs(isedav) ≥ 1 || _stone_on_sand(config)
        brf = _supply_brf(state, config, j, l, d_k, bedlm)
        qbx_k *= brf
        vs_k  *= brf
        mag_k *= brf
    end
    smag && (state.qb_mag[j, k] = mag_k * comp_k)

    U_bed = _umean_tr(config, state, j)
    qbx_k = _xbeach_slope_bedload(config, state, j, l, qbx_k)
    qsx_k = state.aslope[j] * U_bed * vs_k +
            _xbeach_slope_suspended(config, state, j, l, vs_k, U_bed)

    qbx_k *= comp_k
    qsx_k *= comp_k
    vs_k  *= comp_k

    return qbx_k, qsx_k, pb_k, ps_k, vs_k
end

"""
    _transport_kernel(::SvrTransport, ...) -> (qbx_k, qsx_k, pb_k, ps_k, vs_k)

Soulsby-Van Rijn formula (Soulsby 1997, "Dynamics of Marine Sands"):
qt = (Asb + Ass)·Ū·[sqrt(Ū² + 0.018/Cd·Urms²) − Ucr]^2.4, Asb, Ass ∝ [(s−1)g d]^−1.2 (eq. 136).
"""
@inline function _transport_kernel(::SvrTransport,
                                   state::CshoreState, config::CshoreConfig,
                                   j::Int, l::Int, k::Int, comp_k::Float64,
                                   bld::Float64, effb::Float64, efff::Float64,
                                   bedlm::Float64, isedav::Int)
    mf  = multifraction(config.user)
    sed = sediment(config.user)
    s   = sed.sg
    d_k = mf.grain_sizes[k]
    h_j = state.h[j]
    h_j = max(h_j, 0.01)

    ν = 1.0e-6
    sgm1 = s - 1.0
    dstar = d_k * (sgm1 * GRAV / ν^2)^(1.0/3.0)

    Ucr_d = if d_k ≤ 0.5e-3
        0.19 * d_k^0.1 * log10(4.0 * h_j / max(d_k, 1e-8))
    else
        8.5 * d_k^0.6 * log10(4.0 * h_j / max(d_k, 1e-8))
    end
    Ucr = max(Ucr_d, 0.01) * sqrt(state.hiding[j, k])

    Cd = (0.40 / max(log(h_j / 0.006) - 1.0, 1.0))^2

    U_x  = _umean_tr(config, state, j)
    V_y  = config.user.hydro.v_transport ? state.vmean[j] : 0.0
    Umag = sqrt(U_x * U_x + V_y * V_y)
    Urms = state.ustd[j]
    wave_sc = config.user.bed.transport.svr_wave_scale
    curr_sc = config.user.bed.transport.svr_current_scale
    Ueff = sqrt(curr_sc * Umag * Umag + wave_sc * 0.018 / Cd * Urms^2)

    if Ueff ≤ Ucr
        return 0.0, 0.0, 0.0, 0.0, 0.0
    end

    denom = (sgm1 * GRAV * d_k)^1.2
    Asb = 0.005 * h_j * (d_k / h_j)^1.2 / max(denom, 1e-12)
    Ass = 0.012 * d_k * max(dstar, 0.1)^(-0.6) / max(denom, 1e-12)

    excess = (Ueff - Ucr)^2.4
    svr_scale = config.user.bed.transport.svr_scale
    qb_mag = svr_scale * Asb * Umag * excess
    qs_mag = svr_scale * Ass * Umag * excess

    sign_u = U_x ≥ 0 ? 1.0 : -1.0

    cross_factor_bed = state.gslope[j]

    if config.user.hydro.v_transport && abs(V_y) > 1e-6
        wave_drive = abs(U_x) + Urms * sqrt(0.018 / Cd)
        w = abs(V_y) / (wave_drive + abs(V_y) + 1e-6)
        bs = state.exner_ws.tslope[j]
        if abs(bs) > 1e-6
            sign_down = -sign(bs)
            bs_factor = min(abs(bs) / sed.tanphi, 1.0)
            cross_factor_bed = (1.0 - w) * state.gslope[j] +
                                      w  * sign_down * bs_factor
        end
    end

    qbx_k = qb_mag * cross_factor_bed

    asuspended = state.aslope[j]
    if config.user.hydro.v_transport && abs(V_y) > 1e-6
        wave_drive = abs(U_x) + Urms * sqrt(0.018 / Cd)
        w = abs(V_y) / (wave_drive + abs(V_y) + 1e-6)
        bs = state.exner_ws.tslope[j]
        if abs(bs) > 1e-6
            sign_down = -sign(bs)
            bs_factor = min(abs(bs) / sed.tanphi, 1.0)
            qsx_k = (1.0 - w) * sign_u * qs_mag * asuspended +
                           w  * sign_down * qs_mag * bs_factor
        else
            qsx_k = (1.0 - w) * sign_u * qs_mag * asuspended
        end
    else
        qsx_k = sign_u * qs_mag * asuspended
    end

    if nonlinearity(config).enabled
        fsk_j, fas_j = _skew_coupling(config)
        qbx_k += qb_mag * state.gslope[j] *
                 (fsk_j * state.skewness[j] - fas_j * state.asymmetry[j])
    end

    if abs(isedav) ≥ 1 || _stone_on_sand(config)
        brf = _supply_brf(state, config, j, l, d_k, bedlm)
        qbx_k *= brf
        qsx_k *= brf
    end

    qbx_k *= comp_k
    qsx_k *= comp_k

    pb_k = Ueff > Ucr ? 1.0 : 0.0
    ps_k = pb_k
    vs_k = abs(qsx_k) / max(abs(state.umean[j]), 1e-10)

    return qbx_k, qsx_k, pb_k, ps_k, vs_k
end

"""
    _transport_kernel_oblique(state, config, j, l, k, comp_k, bld, effb, efff, bedlm, isedav)

Oblique-incidence transport kernel (IANGLE=1). Returns `(qbx_k, qsx_k, qby_k, qsy_k, pb_k, ps_k, vs_k)`.
"""
@inline function _transport_kernel_oblique(
    state::CshoreState, config::CshoreConfig,
    j::Int, l::Int, k::Int, comp_k::Float64,
    bld::Float64, effb::Float64, efff::Float64,
    bedlm::Float64, isedav::Int,
)
    mf  = multifraction(config.user)
    sed = sediment(config.user)

    d_k      = mf.grain_sizes[k]
    ws_k     = state.ws_fractions[k]
    gsd50s_k = state.gsd50s_fractions[k]
    wfsgm1_k = ws_k * (sed.sg - 1.0)

    ustd_j = _ustd_tr(config, state, j)
    cth    = state.ctheta[j]
    sth    = state.stheta[j]

    us_j   = state.usta[j]
    vs_j   = state.vsta[j]
    wsta   = us_j * cth + vs_j * sth
    vcus   = vs_j * cth - us_j * sth
    vcus2  = vcus * vcus

    sigt = ustd_j / max(abs(cth), 1e-10)

    ucb_g = _stone_ucb(config, d_k)
    rb = isfinite(ucb_g) ? ucb_g * sqrt(state.hiding[j, k]) / sigt : sqrt(gsd50s_k * state.hiding[j, k] / state.fb2[j, l]) / sigt
    rs = ws_k / sigt / state.fb2[j, l]^0.3333

    fs = rs * rs - vcus2
    if fs < 0.0
        ps_k = 1.0
    else
        fs = sqrt(fs)
        ps_k = 0.5 * (erfcc((fs + wsta) / SQR2) + erfcc((fs - wsta) / SQR2))
    end

    fb = rb * rb - vcus2
    if fb < 0.0
        pb_k = 1.0
    else
        fb = sqrt(fb)
        pb_k = 0.5 * (erfcc((fb + wsta) / SQR2) + erfcc((fb - wsta) / SQR2))
    end
    ps_k = min(ps_k, pb_k)

    slope_fac = sqrt(1.0 + state.bslope[j, l]^2)
    db_eff = config.user.hydro.roller ? state.rbeta[j] * state.rq[j] : state.dbsta[j]
    vs_k = ps_k * (efff * state.dfsta[j] + effb * db_eff) / wfsgm1_k
    vs_k *= slope_fac

    bq = _bedload_bq(state, config, bld, j, isfinite(ucb_g))
    vsta2 = vs_j * vs_j
    twos  = 2.0 * sth
    dum   = bq * pb_k * (ustd_j^2 + state.vstd[j]^2)^1.5

    qbx_k = dum * state.gslope[j] * (1.0 + us_j * vsta2 + twos * vcus)
    qby_k = dum * (vs_j * (1.0 + us_j^2 + vsta2) + twos * wsta)
    smag = _stone_magnitude(config, ucb_g)
    mag_k = smag ? dum * abs(1.0 + us_j * vsta2 + twos * vcus) : 0.0

    if nonlinearity(config).enabled
        fsk_j, fas_j = _skew_coupling(config)
        qbx_k += dum * state.gslope[j] *
                 (fsk_j * state.skewness[j] - fas_j * state.asymmetry[j])
        mag_k = smag ? dum * abs(1.0 + us_j * vsta2 + twos * vcus + fsk_j * state.skewness[j] - fas_j * state.asymmetry[j]) : 0.0
    end

    if abs(isedav) ≥ 1 || _stone_on_sand(config)
        brf = _supply_brf(state, config, j, l, d_k, bedlm)
        vs_k  *= brf
        qbx_k *= brf
        qby_k *= brf
        mag_k *= brf
    end
    smag && (state.qb_mag[j, k] = mag_k * comp_k)

    U_bed = _umean_tr(config, state, j)
    qbx_k = _xbeach_slope_bedload(config, state, j, l, qbx_k)
    qsx_k = state.aslope[j] * U_bed * vs_k +
            _xbeach_slope_suspended(config, state, j, l, vs_k, U_bed)
    qsy_k = state.vmean[j] * vs_k

    qbx_k *= comp_k
    qsx_k *= comp_k
    qby_k *= comp_k
    qsy_k *= comp_k
    vs_k  *= comp_k

    return qbx_k, qsx_k, qby_k, qsy_k, pb_k, ps_k, vs_k
end

"""
    _transport_kernel(::SizeAdaptiveTransport, ...) -> 5-tuple

d < threshold: original CSHORE kernel (Soulsby-Van Rijn with `v_transport`);
d ≥ threshold: original kernel with the stone/gravel branch (`_stone_ucb`).
"""
@inline function _transport_kernel(m::SizeAdaptiveTransport,
                                   state::CshoreState, config::CshoreConfig,
                                   j::Int, l::Int, k::Int, comp_k::Float64,
                                   bld::Float64, effb::Float64, efff::Float64,
                                   bedlm::Float64, isedav::Int)
    d_k = config.user.initial.composition.grain_sizes[k]
    if d_k < m.gravel_threshold
        if config.user.hydro.v_transport
            return _transport_kernel(SvrTransport(),
                state, config, j, l, k, comp_k, bld, effb, efff, bedlm, isedav)
        else
            return _transport_kernel(OriginalCshoreTransport(),
                state, config, j, l, k, comp_k, bld, effb, efff, bedlm, isedav)
        end
    else
        return _transport_kernel(OriginalCshoreTransport(),
            state, config, j, l, k, comp_k, bld, effb, efff, bedlm, isedav)
    end
end
