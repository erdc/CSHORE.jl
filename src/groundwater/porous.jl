# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

@inline _hp_por(state::CshoreState, j::Int, l::Int)   = state.por_sep ? state.hp_por[j, l] : state.hp[j, l]
@inline _zp_por(state::CshoreState, j::Int, l::Int)   = state.por_sep ? state.zpor[j, l] : state.zb_hard[j, l]
@inline _ztop_por(state::CshoreState, j::Int, l::Int) = state.por_sep ? state.ztop_por[j, l] : Inf

"""
    _update_hp_por!(state, l)

`hp_por = max(min(zb, ztop) - zp, 0)` on line `l`.
"""
function _update_hp_por!(state::CshoreState, l::Int)
    @inbounds for j in 1:state.jmax[l]
        d = min(state.zb[j, l], state.ztop_por[j, l]) - state.zpor[j, l]
        state.hp_por[j, l] = d > 0.0 ? d : 0.0
    end
    return state
end

"""
    porous_flow!(state, config, j, l, pkhsig, dedx)

Set the porous-layer discharge velocity mean `upmean` and std `upstd` (m/s), flux `qp` (m²/s) and
dissipation `dpsta` at node `j`. `pkhsig`: wavenumber × σ; `dedx`: surface gradient ∂η/∂x.
"""
function porous_flow!(state::CshoreState, config::CshoreConfig,
                      j::Int, l::Int, pkhsig::Float64, dedx::Float64)
    hp_j = _hp_por(state, j, l)

    if hp_j == 0.0
        state.upmean[j] = 0.0
        state.upstd[j]  = 0.0
        state.dpsta[j]  = 0.0
        config.user.solver.fortran_numerics || (state.qp[j] = 0.0)
        return nothing
    end

    p = porous(config.user)
    wnu = p === nothing ? 1.0e-6 : p.wnu
    snp = p === nothing ? 0.4 : p.snp
    sdp = p === nothing ? 0.05 : p.sdp
    C_por = 1.0 - snp
    α  = 1000.0 * wnu * C_por^2 / (snp * sdp)^2
    β1 = 5.0 * C_por / snp^3 / sdp
    β2 = 7.5 * 5.0 * C_por / sqrt(2.0) / snp^2
    alsta  = α  / GRAV
    besta1 = β1 / GRAV
    besta2 = β2 / GRAV

    a_coef = 1.9 * besta1
    b2_val = besta2 / state.wt[j]
    b_coef = alsta + 1.9 * b2_val
    state.upstd[j] = 0.5 * (sqrt(b_coef^2 + 4.0 * a_coef * pkhsig) - b_coef) / a_coef

    sqrg1 = sqrt(2.0 / pif())
    a_fric = sqrg1 * (b2_val + besta1 * state.upstd[j])
    c_cos2 = state.ctheta[j]^2
    state.upmean[j] = -dedx / (alsta + a_fric * (1.0 + c_cos2))

    upstd_j = state.upstd[j]
    if upstd_j > 0.0
        ratio = state.upmean[j] / upstd_j
        if ratio > 0.5
            state.upmean[j] = 0.5 * upstd_j
        elseif ratio < -0.5
            state.upmean[j] = -0.5 * upstd_j
        end
    end

    state.qp[j] = state.upmean[j] * hp_j

    a2 = state.upmean[j]^2
    b2 = state.upstd[j]^2
    state.dpsta[j] = hp_j * (alsta * (a2 + b2) + a_fric * (2.0 * b2 + a2 * (1.0 + 2.0 * c_cos2)))

    return nothing
end
