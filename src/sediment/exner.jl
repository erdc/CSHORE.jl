# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    ExnerStepResult(delt, iend)

Sub-step chosen by `compute_timestep!` and whether it ends the BC window.
"""
Base.@kwdef struct ExnerStepResult
    delt::Float64
    iend::Bool
end

"""
    _scale_cell_outflow_faces!(q_face, j, k, n_faces, scale)

Scale cell `j`'s outflowing faces of fraction `k`: face `j` when `q > 0`, face `j-1` when `q < 0`.
"""
@inline function _scale_cell_outflow_faces!(q_face, j::Int, k::Int,
                                            n_faces::Int, scale::Float64)
    @inbounds begin
        if j <= n_faces && q_face[j, k] > 0
            q_face[j, k] *= scale
        end
        if j >= 2 && q_face[j - 1, k] < 0
            q_face[j - 1, k] *= scale
        end
    end
    return nothing
end

"""
    _cell_inflow_total(q_face, j, k, n_faces) -> Float64

Total inflow of fraction `k` into cell `j` (positive).
"""
@inline function _cell_inflow_total(q_face, j::Int, k::Int, n_faces::Int)
    inflow = 0.0
    @inbounds begin
        if j <= n_faces && q_face[j, k] < 0
            inflow += -q_face[j, k]
        end
        if j >= 2 && q_face[j - 1, k] > 0
            inflow += q_face[j - 1, k]
        end
    end
    return inflow
end

"""
    _cell_outflow_total(q_face, j, k, n_faces) -> Float64

Total outflow of fraction `k` from cell `j` across both its faces (m²/s).
"""
@inline function _cell_outflow_total(q_face, j::Int, k::Int, n_faces::Int)
    out = 0.0
    @inbounds begin
        if j <= n_faces && q_face[j, k] > 0
            out += q_face[j, k]
        end
        if j >= 2 && q_face[j - 1, k] < 0
            out += -q_face[j - 1, k]
        end
    end
    return out
end

"""
    _limit_outflow_to_hp!(q_face, cell_out, state, config, l, delt, mass_per_m,
                          jmax_l, nf, n_faces, dxc; jlo=1, jhi=jmax_l)

Total-thickness supply limiter: cap the mass leaving each cell at its cover
above the floor net of `dzb_debt` (the tracked column where there is no
floor), scaling all its outflowing faces by one factor. Through-flow floor
cells (`_floor_through_flow`) are skipped. `cell_out` is scratch.
"""
function _limit_outflow_to_hp!(q_face, cell_out, state::CshoreState,
                               config::CshoreConfig, l::Int, delt::Float64,
                               mass_per_m::Float64, jmax_l::Int, nf::Int,
                               n_faces::Int, dxc;
                               jlo::Int = 1, jhi::Int = jmax_l)
    fill!(cell_out, 0.0)
    @inbounds for k in 1:nf
        for f in 1:n_faces
            q = q_face[f, k]
            if q > 0
                cell_out[f] += q
            elseif q < 0
                cell_out[f + 1] += -q
            end
        end
    end

    nlayers_bm = size(state.bed_mass, 2)
    @inbounds for j in jlo:jhi
        _floor_through_flow(state, config, j, l) && continue
        hp_j = _sed_cover(state, j, l)
        if hp_j == Inf
            substrate_m = 0.0
            for il in 1:nlayers_bm, kbm in 1:nf
                substrate_m += state.bed_mass[j, il, kbm]
            end
            hp_j = substrate_m / mass_per_m
        end
        mass_out = cell_out[j] * delt * mass_per_m / dxc[j]
        hp_auth = max(0.0, hp_j + state.dzb_debt[j, l])
        mass_avail = hp_auth * mass_per_m
        if mass_out > mass_avail && mass_out > 0
            scale = mass_avail / mass_out
            for k in 1:nf
                _scale_cell_outflow_faces!(q_face, j, k, n_faces, scale)
            end
        end
    end
    return nothing
end

"""
    _column_stock_above(bm, j, k, depth_mass, nl, nf) -> Float64

Mass of fraction `k` in the top `depth_mass` kg/m² of cell `j`'s tracked column.
"""
@inline function _column_stock_above(bm, j::Int, k::Int, depth_mass::Float64,
                                     nl::Int, nf::Int)
    stock = 0.0; left = depth_mass
    @inbounds for il in 1:nl
        left > 0 || break
        tot = 0.0
        for kk in 1:nf
            tot += max(bm[j, il, kk], 0.0)
        end
        tot > 0 || continue
        f = min(1.0, left / tot)
        stock += max(bm[j, il, k], 0.0) * f
        left -= tot * f
    end
    return stock
end

"""
    _limit_outflow_per_fraction_upwind!(q_face, state, delt, mass_per_m,
                                        nf, n_faces, dxc, jlo, jhi; config)

Per-fraction supply limiter: a cell sends out of fraction `k` at most its stock
(`_cell_fraction_stock`) plus the inflow of `k` over the sub-step. Cells are
processed upstream first (a +x sweep, then a -x sweep) so the inflow is final.
"""
function _limit_outflow_per_fraction_upwind!(q_face, state::CshoreState,
                                             delt::Float64, mass_per_m::Float64,
                                             nf::Int, n_faces::Int, dxc,
                                             jlo::Int, jhi::Int;
                                             config::Union{Nothing,CshoreConfig} = nothing)
    bm = state.bed_mass
    nl = size(bm, 2)
    l = state.cur_line
    @inbounds for k in 1:nf
        for j in jlo:jhi
            (j <= n_faces && q_face[j, k] < 0) && continue
            _limit_cell_fraction!(q_face, state, bm, j, k, l, delt, mass_per_m, nf, nl, n_faces, dxc, config)
        end
        for j in jhi:-1:jlo
            (j <= n_faces && q_face[j, k] > 0) && continue
            _limit_cell_fraction!(q_face, state, bm, j, k, l, delt, mass_per_m, nf, nl, n_faces, dxc, config)
        end
    end
    return nothing
end

"""
    _cell_fraction_stock(state, bm, j, k, l, mass_per_m, nf, nl, debt = 0) -> kg/m²

Stock of fraction `k` cell `j` can supply in one sub-step: its tracked column
above the floor plus the buried deposits, plus the substrate only where it is
`k` alone. `debt` (`_stock_debt`) adjusts the cover at through-flow floors.
"""
@inline function _cell_fraction_stock(state::CshoreState, bm, j::Int, k::Int, l::Int,
                                      mass_per_m::Float64, nf::Int, nl::Int,
                                      debt::Float64 = 0.0)
    @inbounds begin
        cover_mass = max(_sed_cover(state, j, l) + debt, 0.0) * mass_per_m
        col_tot = 0.0; bur_tot = 0.0
        for il in 1:nl, kk in 1:nf; col_tot += max(bm[j, il, kk], 0.0); end
        for kk in 1:nf; bur_tot += max(state.buried_mass[j, kk], 0.0); end
        bur_f = bur_tot > 0.0 ? min(1.0, max(cover_mass - col_tot, 0.0) / bur_tot) : 0.0
        stock = _column_stock_above(bm, j, k, cover_mass, nl, nf) + max(state.buried_mass[j, k], 0.0) * bur_f
        if state.reservoir_frac[j, k] >= 1.0 - 1e-12 && _frozen_pure(state, j, k)
            stock += max(cover_mass - col_tot - bur_tot, 0.0)
        end
        return stock
    end
end

@inline _stock_debt(state::CshoreState, config::Union{Nothing,CshoreConfig}, j::Int, l::Int) =
    (config !== nothing && _floor_through_flow(state, config, j, l)) ? state.dzb_debt[j, l] : 0.0

@inline function _limit_cell_fraction!(q_face, state::CshoreState, bm, j::Int, k::Int, l::Int,
                                       delt::Float64, mass_per_m::Float64,
                                       nf::Int, nl::Int, n_faces::Int, dxc,
                                       config::Union{Nothing,CshoreConfig} = nothing)
    @inbounds begin
        out_k = _cell_outflow_total(q_face, j, k, n_faces)
        out_k > 0 || return nothing
        stock = _cell_fraction_stock(state, bm, j, k, l, mass_per_m, nf, nl,
                                     _stock_debt(state, config, j, l))
        in_k = _cell_inflow_total(q_face, j, k, n_faces)
        need_k = out_k * delt * mass_per_m / dxc[j]
        allow = stock + in_k * delt * mass_per_m / dxc[j]
        if need_k > allow
            _scale_cell_outflow_faces!(q_face, j, k, n_faces, allow / need_k)
            MASS_DEBUG_ON[] && (MASS_DEBUG_COUNTERS.m_fraction_limited += (need_k - allow) * dxc[j])
        end
    end
    return nothing
end

"""
    _slope_diffusivity!(state, config, l, jmax_l, nf, n_faces, f_lo, f_hi, dxf, sporo1) -> Bool

Slope diffusivity `D = -∂q/∂(bed slope)` (bulk m²/s) per node and fraction
(`exner_ws.dnode_k`, `dnode`) and per face, smoothed over Hrms/2
(`exner_ws.dface`). False when no face carries any.
"""
function _slope_diffusivity!(state::CshoreState, config::CshoreConfig, l::Int,
                             jmax_l::Int, nf::Int, n_faces::Int, f_lo::Int, f_hi::Int,
                             dxf, sporo1::Float64)
    f_hi - f_lo >= 3 || return false
    ws = state.exner_ws
    Dn = ws.dnode; Dk = ws.dnode_k; D = ws.dface
    fill!(view(Dn, 1:jmax_l), 0.0); fill!(view(Dk, 1:jmax_l, :), 0.0); fill!(view(D, 1:n_faces), 0.0)
    sed = sediment(config.user); t = sed.tanphi; slp = sed.slp
    gslmax = 10.0
    bslop1 = -t * (gslmax - 1.0) / gslmax
    bslop2 =  t * (gslmax + 1.0) / (gslmax + 2.0)
    @inbounds for j in 1:jmax_l
        state.hp[j, l] < 0.01 && continue
        bs = state.exner_ws.tslope[j]
        if bslop1 < bs < bslop2
            for k in 1:nf
                d = max(state.qb_mag[j, k], abs(state.qbx[j, k])) / t / sporo1
                Dk[j, k] += d; Dn[j] += d
            end
        end
        if bs > 0.0
            bse = max(bs, 0.01)
            a = slp + sqrt(bse / t); ap = 1.0 / (2.0 * sqrt(bse * t))
            for k in 1:nf
                qs = state.qsx[j, k]
                qs < 0.0 || continue
                d = -qs * ap / a / sporo1
                Dk[j, k] += d; Dn[j] += d
            end
        end
    end
    active = false
    @inbounds for f in (f_lo + 1):(f_hi - 1)
        D[f] = (state.hp[f, l] < 0.01 || state.hp[f + 1, l] < 0.01) ? 0.0 : 0.5 * (Dn[f] + Dn[f + 1])
        D[f] > 0.0 && (active = true)
    end
    active || return false
    L_D = 0.5 * state.hrms[1]
    n_max = 0
    @inbounds for f in (f_lo + 1):(f_hi - 1)
        n_max = max(n_max, round(Int, 2.0 * (L_D / dxf[f])^2))
    end
    tmp = ws.tri_lo
    for pass in 1:min(n_max, 200)
        @inbounds for f in (f_lo + 1):(f_hi - 1); tmp[f] = D[f]; end
        @inbounds for f in (f_lo + 2):(f_hi - 2)
            pass <= round(Int, 2.0 * (L_D / dxf[f])^2) || continue
            (state.hp[f, l] < 0.01 || state.hp[f + 1, l] < 0.01) && continue
            D[f] = 0.25 * (tmp[f - 1] + 2tmp[f] + tmp[f + 1])
        end
    end
    return true
end

"""
    _compact_slope_flux!(q_face, state, config, l, nf, f_lo, f_hi, dxf)

Replace the averaged node slope by the compact face slope in the
slope-dependent part of each face flux (Rhie & Chow 1983):
q_f += -D_f [(z_{f+1} - z_f)/Δx_f - (s_f + s_{f+1})/2], split among fractions
by their shares of D.
"""
function _compact_slope_flux!(q_face, state::CshoreState, config::CshoreConfig, l::Int,
                              nf::Int, f_lo::Int, f_hi::Int, dxf)
    ws = state.exner_ws; D = ws.dface; Dk = ws.dnode_k; Dn = ws.dnode
    @inbounds for f in (f_lo + 1):(f_hi - 1)
        D[f] > 0.0 || continue
        tot = Dn[f] + Dn[f + 1]
        tot > 0.0 || continue
        sc = (state.zb[f + 1, l] - state.zb[f, l]) / dxf[f]
        sb = 0.5 * (ws.tslope[f] + ws.tslope[f + 1])
        for k in 1:nf
            share = (Dk[f, k] + Dk[f + 1, k]) / tot
            share > 0.0 || continue
            dqk = -D[f] * share * (sc - sb)
            q_face[f, k] += dqk
            ws.dq_slope[f] += dqk
        end
    end
    return nothing
end

"""
    _implicit_slope_correction!(state, config, l, delt, jmax_l, nf, n_faces, f_lo, f_hi, dxc, dxf, sporo1)

Backward-Euler treatment of the bed-slope diffusion (`Solver.implicit_slope`):
solve δ_j = δ_j^explicit - Δt/Δx_j (Δq_j - Δq_{j-1}), Δq_f = -D_f (δ_{f+1} - δ_f)/Δx_f,
and add Δq_f to the face fluxes by each fraction's share of D. Faces `f_lo`,
`f_hi` and the boundary cells are untouched.
"""
function _implicit_slope_correction!(state::CshoreState, config::CshoreConfig, l::Int, delt::Float64,
                                     jmax_l::Int, nf::Int, n_faces::Int, f_lo::Int, f_hi::Int,
                                     dxc, dxf, sporo1::Float64)
    f_hi - f_lo >= 3 || return nothing
    ws = state.exner_ws; q_face = ws.q_face
    Dn = ws.dnode; Dk = ws.dnode_k; D = ws.dface
    lo = ws.tri_lo; di = ws.tri_di; up = ws.tri_up; rhs = ws.tri_rhs
    @inbounds for j in 1:jmax_l
        QR = 0.0; QL = 0.0
        if j <= n_faces; for k in 1:nf; QR += q_face[j, k]; end; end
        if j >= 2;       for k in 1:nf; QL += q_face[j - 1, k]; end; end
        rhs[j] = -(QR - QL) / dxc[j] * delt
        cR = j <= n_faces ? D[j] / dxf[j] : 0.0
        cL = j >= 2      ? D[j - 1] / dxf[j - 1] : 0.0
        lo[j] = -delt / dxc[j] * cL
        up[j] = -delt / dxc[j] * cR
        di[j] = 1.0 + delt / dxc[j] * (cL + cR)
    end
    @inbounds for j in 2:jmax_l
        m = lo[j] / di[j - 1]
        di[j] -= m * up[j - 1]
        rhs[j] -= m * rhs[j - 1]
    end
    rhs[jmax_l] /= di[jmax_l]
    @inbounds for j in (jmax_l - 1):-1:1
        rhs[j] = (rhs[j] - up[j] * rhs[j + 1]) / di[j]
    end
    @inbounds for f in (f_lo + 1):(f_hi - 1)
        D[f] > 0.0 || continue
        dq = -D[f] * (rhs[f + 1] - rhs[f]) / dxf[f]
        dq == 0.0 && continue
        tot = Dn[f] + Dn[f + 1]
        tot > 0.0 || continue
        for k in 1:nf
            q_face[f, k] += dq * (Dk[f, k] + Dk[f + 1, k]) / tot
        end
        ws.dq_slope[f] += dq
    end
    return nothing
end

"""
    _fv_node_faces!(q_face, state, nf, f_lo, f_hi, sporo1, tail, sporo1_q = sporo1)

Face fluxes f_lo..f_hi as the mean of the two node fluxes. With IGMILD
(`state.igmild_now`) or `Solver.fv_landward_tail` the node flux is cshore.f's
QRAW (`state.q`), rescaled from its porosity basis `sporo1_q` to `sporo1`;
otherwise (QBX + QSX)/SPORO1.

With several grain sizes, the node flux of class k is a capacity times the node's
surface share F_k. The face keeps the mean of the two capacities and takes F_k from
the upwind cell. The mean of the two node fluxes carries the mix with a centred
scheme that does not damp a node-to-node zigzag, which left a checkerboard in the
surface d50 and the bed change.
"""
function _fv_node_faces!(q_face, state::CshoreState, nf::Int, f_lo::Int, f_hi::Int,
                         sporo1::Float64, tail::Bool, sporo1_q::Float64 = sporo1)
    if tail || state.igmild_now
        if sporo1_q == sporo1
            @inbounds for k in 1:nf, f in f_lo:f_hi
                q_face[f, k] = 0.5 * (state.q[f, k] + state.q[f + 1, k])
            end
        else
            r = sporo1_q / sporo1
            @inbounds for k in 1:nf, f in f_lo:f_hi
                q_face[f, k] = 0.5 * (state.q[f, k] + state.q[f + 1, k]) * r
            end
        end
    elseif nf > 1
        af = state.active_frac
        @inbounds for k in 1:nf, f in f_lo:f_hi
            q_here = (state.qbx[f, k]     + state.qsx[f, k])     / sporo1
            q_next = (state.qbx[f + 1, k] + state.qsx[f + 1, k]) / sporo1
            Fa = af[f, k]; Fb = af[f + 1, k]
            if Fa <= 1e-9 && Fb <= 1e-9
                q_face[f, k] = 0.5 * (q_here + q_next)
                continue
            end
            ca = Fa > 1e-9 ? q_here / Fa : q_next / Fb
            cb = Fb > 1e-9 ? q_next / Fb : ca
            cf = 0.5 * (ca + cb)
            q_face[f, k] = cf * (cf > 0.0 ? Fa : Fb)
        end
    else
        @inbounds for k in 1:nf, f in f_lo:f_hi
            q_here = (state.qbx[f, k]     + state.qsx[f, k])     / sporo1
            q_next = (state.qbx[f + 1, k] + state.qsx[f + 1, k]) / sporo1
            q_face[f, k] = 0.5 * (q_here + q_next)
        end
    end
    return nothing
end

"""
    compute_timestep!(state, config, l, t_window_end) -> ExnerStepResult

Choose the sub-step `delt` and fill `state.pickup_fractions[j, k]` with the
per-fraction flux divergence. Requires `state.supply_factor_applied`
(`_apply_supply_factor!` after `sedtra!`).
"""
function compute_timestep!(state::CshoreState, config::CshoreConfig, l::Int,
                            t_window_end::Float64)
    state.supply_factor_applied ||
        error("supply factor was not applied before compute_timestep!. " *
              "The driver must set state.supply_factor_applied = true after sedtra!.")

    jmax_l = state.jmax[l]
    dx  = config.grid.dx
    dxf = state.dxf
    dxc = state.dxc
    uniform = !is_telescoping(config.grid)
    dx_ref = uniform ? dx : sum(view(dxf, 1:(jmax_l - 1))) / (jmax_l - 1)

    q = view(state.q_total, 1:jmax_l)
    zb = view(state.zb, 1:jmax_l, l)

    cb = state.exner_ws.cb; fill!(cb, 0.0)
    qh = state.exner_ws.qhat
    delt_cfl = Inf
    state.nsub += 1
    lim = 1
    cap_supply = config.user.solver.exner !== :fortran_change
    thru_any = cap_supply && enforces_floor(config.user) &&
               any(j -> _floor_through_flow(state, config, j, l), 1:jmax_l)
    qraw = state.exner_ws.qraw_cfl
    thru_bare = thru_any && any(j -> _exposed_floor(state, config, j, l), 1:jmax_l)
    if thru_bare
        nfr = size(state.q, 2)
        @inbounds for j in 1:jmax_l
            a = 0.0
            for k in 1:nfr; a += state.q[j, k]; end
            qraw[j] = a
        end
    end
    qsrc = thru_bare ? view(qraw, 1:jmax_l) : q
    tau = Inf
    for pass in 1:3
        capped = false
        @inbounds for j in 1:jmax_l
            qj = qsrc[j]
            if tau < Inf
                qcap = _sed_cover(state, j, l) * dxc[j] / tau
                if abs(qj) > qcap
                    qj = copysign(qcap, qj); capped = true
                end
            end
            qh[j] = qj
        end
        if tau < Inf && thru_any
            @inbounds for j in 2:jmax_l
                (qsrc[j] > 0 && qsrc[j - 1] > 0 && _floor_through_flow(state, config, j, l)) || continue
                qcap = _sed_cover(state, j, l) * dxc[j] / tau + qh[j - 1]
                qh[j] = min(qsrc[j], qcap)
            end
            @inbounds for j in (jmax_l - 1):-1:1
                (qsrc[j] < 0 && qsrc[j + 1] < 0 && _floor_through_flow(state, config, j, l)) || continue
                qcap = _sed_cover(state, j, l) * dxc[j] / tau - qh[j + 1]
                qh[j] = max(qsrc[j], -qcap)
            end
        end
        thru_bare && smooth_field!(view(qh, 1:jmax_l), config, state.hrms[1]; itime = state.itime)
        pass > 1 && !capped && break
        delt_try = Inf
        @inbounds for j in 1:jmax_l
            dzbmax = 0.1 * max(dxc[j], dx)
            if j == 1
                delq    = qh[2] - qh[1]
                delzb1  = zb[2] - zb[1]
            elseif j == jmax_l
                delq    = qh[j] - qh[j - 1]
                delzb1  = zb[j] - zb[j - 1]
            else
                delq    = qh[j + 1] - qh[j - 1]
                delzb1  = zb[j + 1] - zb[j - 1]
            end
            cb[j] = abs(delzb1) > dzbmax ? delq / delzb1 : 0.0
            dxloc = j == 1 ? dxf[1] : j == jmax_l ? dxf[jmax_l - 1] : min(dxf[j - 1], dxf[j])
            (cap_supply && _sed_cover(state, j, l) < dzbmax) && continue
            abs(cb[j]) > 0.004 && (delt_try = min(delt_try, dxloc / abs(cb[j])))
        end
        pass > 1 && delt_try <= delt_cfl && break
        delt_cfl = delt_try
        (cap_supply && isfinite(delt_cfl)) || break
        tau = delt_cfl
    end
    floor_dt = (uniform ? minimum(view(dxf, 1:max(jmax_l - 1, 1))) : dx) / 0.004
    floor_dt < delt_cfl && (lim = 2)
    delt_cfl = min(delt_cfl, floor_dt, config.user.numerics.max_substep_s)
    csort = config.user.numerics.sorting_cfl
    if csort > 0.0 && cap_supply && size(state.active_frac, 2) > 1
        mfc = multifraction(config.user)
        nfk = size(state.active_frac, 2)
        dsort = Inf
        @inbounds for j in 1:jmax_l
            cov = _sed_cover(state, j, l)
            cov < 0.01 && continue
            la = min(max(mfc.facDOD * state.hrms[j], mfc.layer_thickness), cov)
            for k in 1:nfk
                r = abs(state.q[j, k]) / max(state.active_frac[j, k], 0.02)
                r > 0.0 && (dsort = min(dsort, csort * dxc[j] * la / r))
            end
        end
        dsort = max(dsort, 0.1 * delt_cfl)
        dsort < delt_cfl && (delt_cfl = dsort; lim = 1)
    end

    local delt::Float64
    local iend::Bool
    begin
        delt = delt_cfl
        if config.user.solver.half_window_cap && state.dt_window > 0.0
            0.5 * state.dt_window < delt && (lim = 3)
            delt = min(delt, 0.5 * state.dt_window)
        end
        if config.user.numerics.min_substep_s > 0.0 && delt < config.user.numerics.min_substep_s
            delt = config.user.numerics.min_substep_s; lim = 4
        end
        iend = false
        if state.time + delt ≥ t_window_end
            delt = t_window_end - state.time
            iend = true; lim = 5
        end
        state.delt = delt
        state.nsub_by[lim] += 1
    end

    if config.user.solver.exner === :fortran_change
        _fortran_change!(state, config, l, delt, jmax_l)
        state.supply_factor_applied = false
        return ExnerStepResult(delt=delt, iend=iend)
    end

    ρs = sediment(config.user).sg * 1000.0
    one_minus_n = 1.0 - config.user.initial.composition.porosity
    mass_per_m = ρs * one_minus_n

    nf = size(state.qbx, 2)
    fill!(view(state.pickup_fractions, 1:jmax_l, :), 0.0)
    if nf ≥ 1
        sporo1 = sediment(config.user).sporo1

        n_faces = jmax_l - 1
        q_face = state.exner_ws.q_face
        @inbounds for k in 1:nf, f in 1:n_faces
            q_face[f, k] = 0.0
        end

        jdecay = _decay_index(state, config, l, jmax_l)
        jr_l = state.jr

        f_lo = config.user.solver.seaward_decay_padding ? jdecay : 1
        f_hi_base = jr_l - 1
        if state.jdry > jr_l && state.jwd > 0
            f_hi_base = state.jdry - 1
        end
        tail = config.user.solver.fv_landward_tail
        if tail
            f_hi_base = n_faces
        end
        f_hi = min(n_faces, f_hi_base)
        _fv_node_faces!(q_face, state, nf, f_lo, f_hi, sporo1, tail, _qraw_sporo1(config))

        if f_lo > 1 && f_lo <= n_faces
            if !lab_units(config.user)
                @inbounds for k in 1:nf
                    q_edge = q_face[f_lo, k]
                    for f in 1:(f_lo - 1)
                        q_face[f, k] = q_edge
                    end
                end
            end
        end

        n_face_smooth = smoothing_passes(
            config.user.numerics.face_flux_smoothing_length, dx_ref,
            config.user.numerics.n_face_flux_smooth)
        if n_face_smooth > 0 && nf >= 1 && n_faces >= 3
            tmp = state.exner_ws.tmp_face
            pw_thresh = 0.01
            face_wet = Vector{Bool}(undef, n_faces)
            @inbounds for f in 1:n_faces
                pw_l = (f >= 1)            ? state.pwet[f]     : 0.0
                pw_r = (f + 1 <= jmax_l)   ? state.pwet[f + 1] : 0.0
                face_wet[f] = (max(pw_l, pw_r) > pw_thresh)
            end

            face_is_landward_bc = falses(n_faces)
            @inbounds for f in (f_hi + 1):n_faces
                face_is_landward_bc[f] = true
            end

            @inbounds for k in 1:nf
                for pass in 1:n_face_smooth
                    for f in 1:n_faces
                        tmp[f] = q_face[f, k]
                    end
                    for f in 2:(n_faces - 1)
                        face_wet[f] || continue
                        face_is_landward_bc[f] && continue
                        q_l = (face_wet[f - 1] && !face_is_landward_bc[f - 1]) ?
                              tmp[f - 1] : tmp[f]
                        q_r = (face_wet[f + 1] && !face_is_landward_bc[f + 1]) ?
                              tmp[f + 1] : tmp[f]
                        q_face[f, k] = 0.25 * q_l + 0.5 * tmp[f] + 0.25 * q_r
                    end
                end
            end
        end

        fr_cfg = config.user.hydro.face_reflect
        if fr_cfg !== nothing
            jr_refl = state.jr
            if jr_refl >= 2 && jr_refl < jmax_l - 1
                tanb = 0.0
                @inbounds for j in jr_refl:min(jr_refl + 3, jmax_l - 1)
                    s = (state.zb[j + 1, l] - state.zb[j, l]) / dxf[j]
                    tanb = max(tanb, s)
                end
                if tanb > fr_cfg.slope_thresh
                    tp_now = config.user.forcing.tp[clamp(state.itime, 1,
                                 length(config.user.forcing.tp))]
                    L0 = 9.81 * tp_now^2 / (2π)
                    hr_wall = max(state.hrms[jr_refl], 1e-3)
                    xi = tanb / sqrt(hr_wall / L0)
                    kr = min(fr_cfg.coef * xi^2, fr_cfg.kr_max)
                    fac_base = 1.0 - kr^2
                    n_infl = fr_cfg.n_influence
                    @inbounds for m in 0:(n_infl - 1)
                        f = jr_refl - m
                        (f >= 1 && f <= n_faces) || continue
                        wgt = 1.0 - m / n_infl
                        fac = 1.0 - wgt * (1.0 - fac_base)
                        for k in 1:nf
                            q_face[f, k] *= fac
                        end
                    end
                end
            end
        end


        if state.wall_exposed
            @inbounds for k in 1:nf
                q_face[n_faces, k] = 0.0
            end
        end

        slope_on = config.user.solver.implicit_slope &&
                   _slope_diffusivity!(state, config, l, jmax_l, nf, n_faces, f_lo, f_hi, dxf, sporo1)
        q0 = state.exner_ws.q_face0
        copyto!(q0, q_face)
        if config.user.numerics.dzb_dt_control && isfinite(config.user.numerics.max_dzb_per_step)
            cap_mass = config.user.numerics.max_dzb_per_step * mass_per_m
            bm0 = state.bed_mass; nl0 = size(bm0, 2)
            delt_u = Inf
            @inbounds for j in 1:jmax_l, k in 1:nf
                qR = j <= n_faces ? q0[j, k] : 0.0
                qL = j >= 2      ? q0[j - 1, k] : 0.0
                r = (qR - qL) / dxc[j]
                r > 0.0 || continue
                d_jk = config.user.numerics.max_dzb_per_step / r
                d_jk < delt_u || continue
                _cell_fraction_stock(state, bm0, j, k, l, mass_per_m, nf, nl0,
                                     _stock_debt(state, config, j, l)) >= cap_mass || continue
                delt_u = d_jk
            end
            if config.user.numerics.min_substep_s > 0.0 && delt_u < config.user.numerics.min_substep_s
                delt_u = config.user.numerics.min_substep_s
            end
            if delt_u < delt
                delt = delt_u
                iend = false
                state.nsub_by[lim] -= 1; lim = 6
                if state.time + delt ≥ t_window_end
                    delt = t_window_end - state.time
                    iend = true; lim = 5
                end
                state.nsub_by[lim] += 1
                state.delt = delt
            end
        end
        for pass in 1:3
            if pass > 1
                copyto!(q_face, q0)
                pass == 2 && (state.nsub_by[7] += 1)
            end
            fill!(state.exner_ws.dq_slope, 0.0)
            if slope_on
                _compact_slope_flux!(q_face, state, config, l, nf, f_lo, f_hi, dxf)
                _implicit_slope_correction!(state, config, l, delt, jmax_l, nf, n_faces, f_lo, f_hi, dxc, dxf, sporo1)
            end

            if enforces_floor(config.user)
                _limit_outflow_to_hp!(q_face, state.exner_ws.cell_out, state,
                                      config, l, delt, mass_per_m, jmax_l, nf,
                                      n_faces, dxc)

            end
            _limit_outflow_per_fraction_upwind!(q_face, state, delt, mass_per_m,
                                                nf, n_faces, dxc, 1, jmax_l; config)

            if !(config.user.numerics.dzb_dt_control && isfinite(config.user.numerics.max_dzb_per_step))
                break
            end
            dqs = state.exner_ws.dq_slope
            max_rate = 0.0
            @inbounds for j in 1:jmax_l
                div_j = 0.0
                for k in 1:nf
                    qR = j <= n_faces ? q_face[j, k] : 0.0
                    qL = j >= 2      ? q_face[j - 1, k] : 0.0
                    div_j += qR - qL
                end
                div_s = (j <= n_faces ? dqs[j] : 0.0) - (j >= 2 ? dqs[j - 1] : 0.0)
                r = max(abs(div_j) - abs(div_s), 0.0) / dxc[j]
                r > max_rate && (max_rate = r)
            end
            max_rate > 0.0 || break
            delt_cap = config.user.numerics.max_dzb_per_step / max_rate
            if config.user.numerics.min_substep_s > 0.0 && delt_cap < config.user.numerics.min_substep_s
                delt_cap = config.user.numerics.min_substep_s
            end
            delt_cap < delt || break
            ratio = delt_cap / delt
            delt = delt_cap
            iend = false
            state.nsub_by[lim] -= 1; lim = 6
            if state.time + delt ≥ t_window_end
                delt = t_window_end - state.time
                iend = true; lim = 5
            end
            state.nsub_by[lim] += 1
            state.delt = delt
            ratio > 0.9 && break
        end

        seaward_bc = config.user.bed.seaward_sediment
        open_seaward = seaward_bc === :open || seaward_bc === :outflow
        @inbounds for k in 1:nf
            if seaward_bc === :outflow && q_face[1, k] > 0.0
                state.pickup_fractions[1, k] =
                    q_face[1, k] / dxc[1] * delt * mass_per_m
                state.pickup_fractions[jmax_l, k] =
                    -q_face[n_faces, k] / dxc[jmax_l] * delt * mass_per_m
            elseif open_seaward
                state.pickup_fractions[1, k] = 0.0
                state.pickup_fractions[jmax_l, k] =
                    -q_face[n_faces, k] / dxc[jmax_l] * delt * mass_per_m
            else
                state.pickup_fractions[1, k] =
                    q_face[1, k] / dxc[1] * delt * mass_per_m
                state.pickup_fractions[jmax_l, k] =
                    -q_face[n_faces, k] / dxc[jmax_l] * delt * mass_per_m
            end
            for j in 2:(jmax_l - 1)
                div_j = (q_face[j, k] - q_face[j - 1, k]) / dxc[j]
                state.pickup_fractions[j, k] = div_j * delt * mass_per_m
            end
        end

        _pk_vol() = begin
            s = 0.0
            @inbounds for j in 1:jmax_l, k in 1:nf
                s -= state.pickup_fractions[j, k] * state.dxc[j]
            end
            s / mass_per_m
        end
        _ledger_on() && _ledger_add!("pk_raw", _pk_vol())
        _prev_pk = _ledger_on() ? _pk_vol() : 0.0

        if open_seaward
            @inbounds for k in 1:nf
                q_ext = seaward_bc === :outflow ? min(q_face[1, k], 0.0) : q_face[1, k]
                state.sed_export_seaward += -q_ext * delt
                state.line_budget[1, state.cur_line] += -q_ext * delt
            end
        end

        wl = config.user.bed.washload_d
        if wl > 0.0
            gs = config.user.initial.composition.grain_sizes
            @inbounds for k in 1:nf
                gs[k] < wl || continue
                for j in 1:jmax_l
                    p = state.pickup_fractions[j, k]
                    if p < 0.0
                        state.sed_export_washload -= p * dxc[j] / mass_per_m
                        state.pickup_fractions[j, k] = 0.0
                    end
                end
            end
        end

        _ledger_on() && _ledger_add!("pk_after_boundary", _pk_vol() - _prev_pk)
        _prev_pk = _ledger_on() ? _pk_vol() : 0.0
    end

    state.supply_factor_applied = false

    _ledger_on() && _ledger_add!("pk_final", _pk_vol())
        return ExnerStepResult(delt=delt, iend=iend)
end

"""
    _fortran_change!(state, config, l, delt, jmax)

cshore.f CHANGE (ICALL = 1, lines 4980-5083), single fraction, uniform grid:
DZBDT from the smoothed Q, Lax–Wendroff correction R = Δt²·CB²/dx², one SMOOTH
pass (`fortran_npt`), then ADJUST closes the volume against the boundary flux.
"""
function _fortran_change!(state::CshoreState, config::CshoreConfig, l::Int,
                          delt::Float64, jmax::Int)
    dx = config.grid.dx
    q  = view(state.q_total, 1:jmax)
    zb = view(state.zb, 1:jmax, l)
    dzbdt = zeros(jmax); cb = zeros(jmax); delzb = zeros(jmax)
    @inbounds for j in 2:(jmax - 1)
        dzbdt[j] = (q[j - 1] - q[j + 1]) / (2.0 * dx)
    end
    state.wall_exposed && jmax >= 3 && (dzbdt[jmax - 1] = (q[jmax - 2] - q[jmax - 1]) / dx)
    dzbmax = 0.1 * dx
    @inbounds for j in 1:jmax
        if j == 1
            delq = q[2] - q[1]; delz = zb[2] - zb[1]
        elseif j == jmax
            delq = q[j] - q[j - 1]; delz = zb[j] - zb[j - 1]
        else
            delq = q[j + 1] - q[j - 1]; delz = zb[j + 1] - zb[j - 1]
        end
        cb[j] = abs(delz) > dzbmax ? delq / delz : 0.0
    end
    r = (delt^2 / dx^2) .* cb .^ 2
    @inbounds for j in 1:jmax
        delzb[j] = delt * dzbdt[j]
    end
    @inbounds for j in 2:(jmax - 1)
        delzb[j] += zb[j + 1] * (r[j + 1] + r[j]) / 4.0 -
                    zb[j] * (r[j] / 2.0 + (r[j + 1] + r[j - 1]) / 4.0) +
                    zb[j - 1] * (r[j] + r[j - 1]) / 4.0
    end
    st = config.user.structures
    stone = st !== nothing && st.stone_on_sand
    mesh = st !== nothing && st.wire_mesh !== nothing
    snp = stone ? st.porous.snp : 0.0
    if stone
        @inbounds for j in 1:jmax
            if state.hpston[j] > 0.0
                zp = state.zb_hard[j, l]
                dum = zp - state.zbston[j]
                state.vdsand[j] = dum > 0.0 ? dum + snp * state.hpston[j] : snp * (zp - state.zpston[j])
                state.vdsand[j] + delzb[j] < 0.0 && (delzb[j] = -state.vdsand[j])
            else
                state.vdsand[j] = 0.0
            end
        end
    end
    smooth_boxcar!(delzb, fortran_npt(config, state.itime, state.hrms[1]))
    if mesh
        @inbounds for j in 1:jmax
            delzb[j] + zb[j] < state.zmesh[j] && (delzb[j] = state.zmesh[j] - zb[j])
        end
    end
    adjust = (delt * (q[1] - q[jmax]) - _simpson(delzb, dx)) / (state.xb[jmax] - state.xb[1])
    state.sed_export_seaward -= delt * q[1]; state.line_budget[1, l] -= delt * q[1]
    state.sed_export_landward += delt * q[jmax]; state.line_budget[2, l] += delt * q[jmax]
    clay = has_clay(config.user)
    clay && eroson!(state, config, l; forcing_only = true)
    @inbounds for j in 1:jmax
        z_old = state.zb[j, l]
        if stone
            _stone_on_sand_update!(state, j, l, delzb[j] + adjust, snp)
        else
            state.zb[j, l] += delzb[j] + adjust
        end
        clay && _clay_erode!(state, config, l)
        state.zb[j, l] < state.zb_hard[j, l] && (state.zb[j, l] = state.zb_hard[j, l])
        (clay || mesh) && (state.hp[j, l] = state.zb[j, l] - state.zb_hard[j, l])
        mesh && state.zb[j, l] < state.zmesh[j] && (state.zb[j, l] = state.zmesh[j])
        state.delzb[j, l] = state.zb[j, l] - z_old
        state.dzb_debt[j, l] = 0.0
    end
    _accumulate_volumes!(state, config, l, jmax, delt)
    fill!(view(state.pickup_fractions, 1:jmax, :), 0.0)
    return nothing
end

"""
    _stone_on_sand_update!(state, j, l, d, snp)

cshore.f ISTSAN = 1 (CHANGE 5084-5114): apply bed change `d` at node `j` under
a fixed stone layer; `zb_hard` is the sand surface (ZP). Deposition fills the
pores first, erosion empties them.
"""
@inline function _stone_on_sand_update!(state::CshoreState, j::Int, l::Int, d::Float64, snp::Float64)
    zb = state.zb[j, l]; zp = state.zb_hard[j, l]; hp = state.hp[j, l]; zbst = state.zbston[j]
    if state.hpston[j] <= 0.0
        zb += d; zp = zb
    elseif d >= 0.0
        dum = snp * hp
        if d >= dum
            zb += d - dum; zp = zb
        else
            zb = zbst; zp += d / snp
        end
    elseif hp > 0.0
        zb = zbst; zp += d / snp
    else
        dum = zb - zbst + d
        if dum >= 0.0
            zb += d; zp = zb
        else
            zb = zbst; zp = zbst + dum / snp
        end
    end
    state.zb[j, l] = zb; state.zb_hard[j, l] = zp
    return nothing
end

"""Port of FORTRAN `INTGRL` (Simpson's rule; trapezoid on the last panel for an even count)."""
function _simpson(f::AbstractVector{Float64}, del::Float64)
    num = length(f)
    imax = (num - 1) ÷ 2
    neven = imax < (num - 1) / 2 ? 1 : 0
    nend = neven == 1 ? num - 1 : num
    se = f[2]; so = 0.0
    for i in 2:imax
        se += f[2i]; so += f[2i - 1]
    end
    g = del / 3.0 * (f[1] + 4.0 * se + 2.0 * so + f[nend])
    neven == 1 && (g += (f[nend] + f[num]) * del / 2.0)
    return g
end

"""
    _stale_hp(config) -> Bool

Whether cshore.f's CHANGE keeps `hp` between bed updates instead of refreshing it from the bed: with
clay (EROSON moves the clay surface) and with a wire mesh (HP is taken before the bed is raised to ZMESH,
main 1164-1172).
"""
_stale_hp(config::CshoreConfig) = has_clay(config.user) ||
    (config.user.structures !== nothing && config.user.structures.wire_mesh !== nothing)

"""
    apply_hardbottom_clamp!(state, config, l)

Enforce `zb ≥ zb_hard` (and the wire mesh) and refresh `hp`; the volume added
is tallied in `state.hardbottom_injected`. `bed_mass` is not modified. With
`Solver(exner = :fortran_change)` and clay or a wire mesh, CHANGE has already
clamped the bed and set `hp` as cshore.f does (before the mesh clamp), so
nothing is done.
"""
function apply_hardbottom_clamp!(state::CshoreState, config::CshoreConfig, l::Int)
    !enforces_floor(config.user) && return state
    config.user.solver.exner === :fortran_change && _stale_hp(config) && return state
    jmax_l = state.jmax[l]

    warn_threshold = 1e-5
    big_threshold  = 1e-3
    n_clamped      = 0
    max_d          = 0.0
    sum_d          = 0.0

    @inbounds for j in 1:jmax_l
        zh = state.zb_hard[j, l]
        if zh == -Inf
            state.hp[j, l] = Inf
            continue
        end
        d = state.zb[j, l] - zh
        if d < 0
            depth_below = -d
            n_clamped += 1
            sum_d += depth_below
            state.hardbottom_injected += depth_below * state.dxc[j]
            if depth_below > max_d
                max_d = depth_below
            end
            if depth_below > big_threshold
                @warn "apply_hardbottom_clamp!: zb dropped $(depth_below) m below zb_hard at j=$j (limiter missed a case?)"
            end
            state.zb[j, l] = zh
            d = 0.0
        end
        state.hp[j, l] = d
    end
    if config.user.structures !== nothing && config.user.structures.wire_mesh !== nothing
        @inbounds for j in 1:jmax_l
            zm = state.zmesh[j]
            if state.zb[j, l] < zm
                state.hardbottom_injected += (zm - state.zb[j, l]) * state.dxc[j]
                state.zb[j, l] = zm
                isfinite(state.zb_hard[j, l]) && (state.hp[j, l] = zm - state.zb_hard[j, l])
            end
        end
    end

    if n_clamped > 0 && max_d > warn_threshold &&
       get(ENV, "CSHORE_VERBOSE_CLAMP", "0") == "1"
        ρs   = sediment(config.user).sg * 1000.0
        sand_frac = 1.0 - config.user.initial.composition.porosity
        mass_inj = sum_d * config.grid.dx * ρs * sand_frac
        @info "apply_hardbottom_clamp! summary" n_clamped max_d_m=max_d sum_d_m=sum_d approx_mass_injected_kg_per_m=mass_inj
    end
    return state
end
