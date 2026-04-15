#==============================================================================
overtopping.jl — Wave overtopping / runup / landward transmission.

Port of FORTRAN SUBROUTINE QORATE (lines 3920-4006, ICALL=0 prediction).
ICALL=1 (runup output statistics) is deferred to a separate diagnostics
function.

SUBROUTINE WTRANS (lines 6116-6236) deferred — requires IWTRAN=1 landward
water body specification.
==============================================================================#

"""
    overtopping_rate!(state, config, itime, l, iteqo) -> (converged::Bool)

Port of FORTRAN SUBROUTINE QORATE, ICALL=0 (prediction phase, lines 3960-4006).

1. Calls `wetdry!` to compute swash zone and overtopping flux `QOTF`.
2. Computes new combined rate `QONEW = QOTF [+ SPRATE]`.
3. Checks convergence of `QO(L)`.
4. Blends old and new values with a damping factor.

Returns `true` if converged (no more iterations needed), `false` if not.
"""
function overtopping_rate!(state::CshoreState, config::CshoreConfig,
                            itime::Int, l::Int, iteqo::Int)
    # 1. Compute swash zone + QOTF
    wetdry!(state, config, itime, l, iteqo)

    # 2. New combined rate
    qonew = state.qotf  # + state.sprate for IPERM=1 (not supported yet)

    # 3. Convergence check (FORTRAN lines 3968-3985)
    if qonew < 1e-5
        state.qo[l] = qonew
        return true   # converged
    end

    dum = abs(qonew - state.qo[l]) / qonew
    aer = 1e-4 / qonew
    if aer < 1e-2; aer = 1e-2; end
    if dum < aer
        state.qo[l] = qonew
        return true   # converged
    end

    # 4. Blend (FORTRAN lines 3988-3998)
    fractn = 0.5 + 0.1 * iteqo
    if fractn > 0.9; fractn = 0.9; end
    if iteqo == 10; fractn = 0.5; end
    if iteqo == 20; fractn = 0.0; end
    state.qo[l] = fractn * state.qo[l] + (1.0 - fractn) * qonew

    return false  # not converged
end

"""
    transmission!(state, config, l) — TODO (requires IWTRAN=1)

Port of FORTRAN SUBROUTINE WTRANS. Handles wave transmission through the
crest into a landward water body.
"""
function transmission!(state::CshoreState, config::CshoreConfig, l::Int)
    error("transmission! not yet implemented — requires IWTRAN=1 setup (FORTRAN lines 6116-6236)")
end
