"""
    mass_budget_terms(state, config, l) -> NamedTuple

Budget terms of line `l` (m³/m): `dV`, `debt`, exports, `residual`, `gross` =
Σ|zb − zb0|·dxc, `tol = atol + rtol·gross`, and `stack_drift` (largest relative
departure of a node's bed-mass stack from nominal; diagnostic).
"""
function mass_budget_terms(state::CshoreState, config::CshoreConfig, l::Int)
    jmax_l = state.jmax[l]
    dV = 0.0
    gross = 0.0
    debt = 0.0
    @inbounds for j in 1:jmax_l
        d = (state.zb[j, l] - state.zb0[j, l]) * state.dxc[j]
        dV += d
        gross += abs(d)
        debt += state.dzb_debt[j, l] * state.dxc[j]
    end
    nl = config.grid.nl
    exp_s = nl > 1 ? state.line_budget[1, l] : state.sed_export_seaward
    exp_l = nl > 1 ? state.line_budget[2, l] : state.sed_export_landward
    along = nl > 1 ? state.line_budget[3, l] : 0.0
    exp_w = nl > 1 ? 0.0 : state.sed_export_washload
    exp_a = state.line_budget[4, l]
    residual = dV + debt + exp_s + exp_l + exp_w + exp_a - along
    tol = config.user.solver.mass_budget_atol + config.user.solver.mass_budget_rtol * gross
    mf = multifraction(config.user)
    nominal = mf.nlayers * mf.layer_thickness * sediment(config.user).sg * 1000.0 * (1.0 - mf.porosity)
    stack_drift = 0.0
    @inbounds for j in 1:jmax_l
        tot = 0.0
        for il in 1:size(state.bed_mass, 2), k in 1:size(state.bed_mass, 3)
            tot += state.bed_mass[j, il, k]
        end
        stack_drift = max(stack_drift, abs(tot - nominal) / nominal)
    end
    return (dV = dV, debt = debt, export_seaward = exp_s,
            export_landward = exp_l, export_aeolian = exp_a, alongshore = along,
            residual = residual, gross = gross, tol = tol, stack_drift = stack_drift)
end

"""
    check_mass_budget!(state, config, itime) -> Bool

Check the sediment budget after a BC window; on violation
`numerics.mass_budget_check` = `:error` throws, `:warn` logs, `:off` skips.
"""
function check_mass_budget!(state::CshoreState, config::CshoreConfig, itime::Int)
    config.user.solver.exner === :fortran_change && return true
    config.user.numerics.mass_budget_check === :off && return true

    ok = true
    for l in 1:config.grid.nl
        t = mass_budget_terms(state, config, l)
        abs(t.residual) <= t.tol && continue
        ok = false
        msg = "mass budget violated"
        if config.user.numerics.mass_budget_check === :error
            error("$msg\n" *
                  "  line              = $l\n" *
                  "  BC window (itime) = $itime,  t = $(state.time) s\n" *
                  "  residual          = $(t.residual) m³/m   (tol $(t.tol))\n" *
                  "  dV                = $(t.dV) m³/m\n" *
                  "  dzb_debt          = $(t.debt) m³/m   (deferred, not lost)\n" *
                  "  sed_export_seaward= $(t.export_seaward) m³/m\n" *
                  "  sed_export_landward= $(t.export_landward) m³/m\n" *
                  "  aeolian export    = $(t.export_aeolian) m³/m\n" *
                  "  hardbottom_injected  = $(state.hardbottom_injected) m³/m\n" *
                  "  stack_drift (max rel)= $(t.stack_drift)   (bed_mass stack vs nominal; diagnostic)\n" *
                  "  bed_supply_shortfall = $(state.bed_supply_shortfall) m³/m\n" *
                  "Re-run with mass_ledger = true and read " *
                  "CSHORE.MASS_LEDGER to attribute the drift to a pipeline stage.")
        else
            @warn(msg, line = l, itime = itime, time_s = state.time,
                  residual = t.residual, tol = t.tol, dV = t.dV,
                  dzb_debt = t.debt, export_seaward = t.export_seaward,
                  export_landward = t.export_landward,
                  export_aeolian = t.export_aeolian,
                  hardbottom_injected = state.hardbottom_injected,
                  bed_supply_shortfall = state.bed_supply_shortfall,
                  stack_drift = t.stack_drift,
                  maxlog = 5)
        end
    end
    return ok
end
