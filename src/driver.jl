# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    run_simulation!(config::CshoreConfig; outdir=".", time_limit_s=Inf) -> CshoreState

Entry point. Allocates state, applies initial bathymetry, and runs the full
CSHORE time loop. A run that takes longer than `time_limit_s` seconds of wall time stops with a
`RunTimeLimit` error (the NetCDF output is closed and keeps the profiles written so far).
"""
function run_simulation!(config::CshoreConfig;
                         outdir::AbstractString=".",
                         outfile::Union{Nothing,AbstractString}=nothing,
                         output_interval_s::Real=0.0,
                         write_composition::Bool=true,
                         write_T_profile::Bool=true,
                         write_transport::Bool=true,
                         write_runup_stats::Bool=true,
                         provenance::Union{ProvenanceConfig,Nothing}=nothing,
                         progress_callback::Union{Function,Nothing}=nothing,
                         fortran_output::Union{Nothing,AbstractString}=nothing,
                         fortran_meta::Dict{Symbol,Any}=Dict{Symbol,Any}(),
                         time_limit_s::Real=Inf)
    (time_limit_s > 0) || throw(ArgumentError("run_simulation!: time_limit_s must be > 0 s, got $time_limit_s"))
    isfinite(time_limit_s) || return _run_simulation!(config, outdir, outfile, output_interval_s, write_composition,
        write_T_profile, write_transport, write_runup_stats, provenance, progress_callback, fortran_output, fortran_meta)
    limit = (time() + Float64(time_limit_s), Float64(time_limit_s))
    return task_local_storage(:cshore_time_limit, limit) do
        _run_simulation!(config, outdir, outfile, output_interval_s, write_composition, write_T_profile,
                         write_transport, write_runup_stats, provenance, progress_callback, fortran_output, fortran_meta)
    end
end

"""
    RunTimeLimit(limit_s, time)

Thrown by `run_simulation!` when a run passes its `time_limit_s` of wall time; `time` is the model time (s) the
run had reached.
"""
struct RunTimeLimit <: Exception
    limit_s::Float64
    time::Float64
end
Base.showerror(io::IO, e::RunTimeLimit) =
    print(io, "RunTimeLimit: the run passed its limit of $(e.limit_s) s of wall time at model time $(e.time) s")

function _check_time_limit(state::CshoreState)
    v = get(task_local_storage(), :cshore_time_limit, nothing)
    v === nothing && return nothing
    deadline, limit = v::Tuple{Float64,Float64}
    time() > deadline && throw(RunTimeLimit(limit, state.time))
    return nothing
end

function _run_simulation!(config::CshoreConfig, outdir, outfile, output_interval_s, write_composition,
                          write_T_profile, write_transport, write_runup_stats, provenance, progress_callback,
                          fortran_output, fortran_meta)
    return _with_numerics(config) do
        state = initialize_state(config)
        _FACE_BAND_WARNED[] = false

        prov_state = provenance === nothing ? nothing :
                     init_provenance(provenance, state, config)

        writer = nothing
        fo = nothing
        try
            if outfile !== nothing
                writer = lock(NETCDF_IO_LOCK) do
                    open_netcdf(joinpath(outdir, outfile), config, state;
                                output_interval_s=output_interval_s,
                                write_composition=write_composition,
                                write_T_profile=write_T_profile,
                                write_transport=write_transport,
                                write_runup_stats=write_runup_stats,
                                provenance=provenance,
                                prov_state=prov_state)
                end
            end
            fortran_output === nothing || (fo = open_fortran_output(fortran_output; meta = fortran_meta))
            if fo !== nothing
                for l in 1:config.grid.nl
                    _bind_line!(state, l)
                    _locate_crest!(state, config, l)
                    write_fortran_output!(fo, state, config, 0, l)
                end
            end
            if writer !== nothing
                lock(NETCDF_IO_LOCK) do
                    write_step!(writer, state, state.time; prov_state=prov_state)
                end
            end

            n_steps_total = _n_windows(config)
            for itime in 1:n_steps_total
                _check_time_limit(state)
                step_bc_window!(state, config, itime; prov_state=prov_state,
                                prov_cfg=provenance, fortran_output=fo)
                check_mass_budget!(state, config, itime)
                if writer !== nothing
                    lock(NETCDF_IO_LOCK) do
                        maybe_write_step!(writer, state, state.time; prov_state=prov_state)
                    end
                end
                if progress_callback !== nothing
                    try
                        progress_callback(itime, n_steps_total, state)
                    catch err
                        @warn "run_simulation!: progress_callback raised — disabling" exception=err
                        progress_callback = nothing
                    end
                end
            end
            if writer !== nothing && state.time > writer.last_write_time + 1e-9
                lock(NETCDF_IO_LOCK) do
                    write_step!(writer, state, state.time; prov_state=prov_state)
                end
            end
        finally
            writer !== nothing && lock(NETCDF_IO_LOCK) do
                close_netcdf!(writer)
            end
            fo !== nothing && close_fortran_output!(fo)
        end

        return state
    end
end

"""
    _n_windows(config), _run_end_time(config)

Number of BC windows a run advances (`ntimes` with lab units, `ntimes - 1` otherwise, at least 1) and the
time the last one ends.
"""
_n_windows(config::CshoreConfig) =
    max(1, lab_units(config.user) ? ntime(config.boundary) : ntime(config.boundary) - 1)
function _run_end_time(config::CshoreConfig)
    n = _n_windows(config)
    return _window_end(config, n, config.user.forcing.time[n])
end

"""
    step_bc_window!(state, config, itime) -> Nothing

Advance all cross-shore lines by one boundary-condition window. On return
`state.time == timebc[itime+1]` and `state.itime == itime`. The unit step of `BMI.update`.
"""
step_bc_window!(state::CshoreState, config::CshoreConfig, itime::Int; kw...) =
    _with_numerics(() -> _step_bc_window!(state, config, itime; kw...), config)

function _step_bc_window!(state::CshoreState, config::CshoreConfig, itime::Int;
                          prov_state::Union{ProvenanceState,Nothing}=nothing,
                          prov_cfg::Union{ProvenanceConfig,Nothing}=nothing,
                          fortran_output = nothing)
    state.itime = itime
    state.time  = config.user.forcing.time[itime]
    wf = _evaluate_window_forcing!(state, config, itime)
    om = fortran_output isa FortranOutput && config.user.solver.fortran_numerics ?
         fortran_output.io[:OMESSG] : nothing

    task_local_storage(:cshore_omessg, om) do
        for l in 1:config.grid.nl
            _bind_line!(state, l)
            l > 1 && (state.time = config.user.forcing.time[itime])
            _step_line!(state, config, wf, itime, l; prov_state=prov_state, prov_cfg=prov_cfg)
            _warn_seaward_level(state, config, l)
            fortran_output === nothing || write_fortran_output!(fortran_output, state, config, itime, l)
            _check_face_in_band(state, config, l)
            config.grid.nl > 1 && _line_output!(state.line_out[l], state, l, config.user.hydro.transmission)
        end
    end

    return nothing
end

"""
    _warn_seaward_level(state, config, l)

cshore.f's screen warning at the end of a window (main 1253-1266, IPROFL > 0): the
water level at the seaward boundary is above the highest bed elevation. FORTRAN mode
only, once per run.
"""
function _warn_seaward_level(state::CshoreState, config::CshoreConfig, l::Int)
    (config.user.solver.fortran_numerics && is_morphodynamic(config.user)) || return nothing
    jm = state.jmax[l]
    zmax = maximum(view(state.zb, 1:jm, l))
    state.h[1] + state.zb[1, l] - zmax > 0.0 &&
        @warn "Water elevation at seaward boundary exceeds maximum elevation" time = state.time line = l maxlog = 1 _id = objectid(state)
    return nothing
end

const _FACE_BAND_WARNED = Ref(false)
function _check_face_in_band(state::CshoreState, config::CshoreConfig, l::Int)
    g = config.grid
    (is_telescoping(g) && is_morphodynamic(config.user) && !_FACE_BAND_WARNED[]) || return nothing
    j0 = state.jswl[l]; j1 = state.jmax[l] - 1
    j1 > j0 || return nothing
    jf = j0; smax = 0.0
    @inbounds for j in j0:j1
        s = abs(state.zb[j + 1, l] - state.zb[j, l]) / state.dxf[j]
        s > smax && (smax = s; jf = j)
    end
    xf = state.xb[jf + 1]
    if smax > 0.3 && xf > g.refine_x1 - 5.0 * g.dx_fine
        _FACE_BAND_WARNED[] = true
        @warn "The face (steepest slope $(round(smax, digits = 2)) at x = $(round(xf, digits = 1)) m, " *
              "t = $(round(state.time / 86400, digits = 1)) d) has reached the landward edge of the fine band " *
              "(x = $(round(g.refine_x1, digits = 1)) m): it is now on the coarse grid. Extend the band with " *
              "refine_margin_landward, refine_x1 or refine_z1."
    end
    return nothing
end

"""
    _iqydy_change!(state, config)

cshore.f CHANGE ICALL = 2 (5124-5194), IQYDY = 1: after the last line's window, each
line's bed changes by the upwind alongshore gradient of the window-integrated longshore
transport, distributed in proportion to the smoothed |Δzb| and stopping at the floor.
With `fortran_numerics`, lines 1..ILINE-1 keep the bed slope of their bed before the
change for the next window's first wave solve (cshore.f recomputes BSLOPE only for line
ILINE after CHANGE, main 1275).
"""
function _iqydy_change!(state::CshoreState, config::CshoreConfig)
    nl = config.grid.nl; dx = config.grid.dx
    if config.user.solver.fortran_numerics
        for ll in 1:nl - 1
            state.bottom_zb[ll] = state.zb[1:state.jmax[ll], ll]
        end
    end
    npt = fortran_npt(config, state.itime, state.hrms[1])
    sporo1 = sediment(config.user).sporo1
    dy = config.bathymetry.dyline
    avy = zeros(nl); adzx = zeros(nl)
    for ll in 1:nl
        jm = state.jmax[ll]
        cb = smooth_boxcar!(state.vy[1:jm, ll], npt)
        dj = smooth_boxcar!([abs(state.zb[j, ll] - state.dzx[j, ll]) for j in 1:jm], npt)
        avy[ll] = _simpson(cb, dx); adzx[ll] = _simpson(dj, dx)
        state.vy[1:jm, ll] = cb; state.dzx[1:jm, ll] = dj
    end
    v = smooth_boxcar!(copy(avy), npt)
    vdy = [(v[ll + 1] - v[ll]) / dy[ll] for ll in 1:nl - 1]
    avy[1] = vdy[1]; avy[nl] = vdy[nl - 1]
    for ll in 2:nl - 1
        avy[ll] = v[ll] * dy[ll] >= 0.0 ? vdy[ll - 1] : vdy[ll]
    end
    for ll in 1:nl
        avy[ll] = avy[ll] / max(adzx[ll], 1e-6) / sporo1
    end
    for ll in 1:nl
        jm = state.jmax[ll]
        dj = smooth_boxcar!([-state.dzx[j, ll] * avy[ll] for j in 1:jm], npt)
        @inbounds for j in 1:jm
            z0 = state.zb[j, ll]
            state.zb[j, ll] += dj[j]
            zh = state.zb_hard[j, ll]
            if zh > -1e20 && state.zb[j, ll] < zh
                state.zb[j, ll] = zh
            end
            state.line_budget[3, ll] += (state.zb[j, ll] - z0) * state.dxc[j]
        end
    end
    return nothing
end

"""
    WindowForcing

Forcing of one BC window, evaluated at `timebc[itime]` before any line advances:
seaward wave condition, window end, duration, thermal forcing (or `nothing`).
Wind stress, tide and the imposed current are written into `state`.
"""
struct WindowForcing
    wave::WaveParams
    t_window_end::Float64
    dt_win::Float64
    thf::Union{Nothing,NamedTuple}
end

"""
    _window_end(config, itime, t_start) -> Float64

End time of BC window `itime`, which starts at `t_start` (cshore.f TIMEBC(ITIME+1)).
"""
function _window_end(config::CshoreConfig, itime::Int, t_start::Float64)
    ntimes = ntime(config.boundary)
    t = config.user.forcing.time
    ntimes ≥ itime + 1 && return t[itime + 1]
    config.user.forcing.t_end !== nothing && return config.user.forcing.t_end
    ntimes ≥ 2 && return t_start + (t[ntimes] - t[ntimes - 1])
    return t_start + 3600.0
end

function _evaluate_window_forcing!(state::CshoreState, config::CshoreConfig, itime::Int)
    wave = _current_wave_params(config, itime)
    t_window_end = _window_end(config, itime, state.time)

    thf = nothing
    if thermal_config(config.user) !== nothing && thermal_bc(config.user) !== nothing
        dt_bc = t_window_end - state.time
        if dt_bc > 0
            Ta = _interp_thermal(thermal_bc(config.user).T_air,
                                 thermal_bc(config.user).time, state.time, t_window_end)
            Tw = _interp_thermal(thermal_bc(config.user).T_water,
                                 thermal_bc(config.user).time, state.time, t_window_end)
            prescribed = if !isempty(thermal_bc(config.user).snow_depth)
                _interp_thermal(thermal_bc(config.user).snow_depth,
                                thermal_bc(config.user).time, state.time, t_window_end)
            else
                NaN
            end
            thf = (Ta = Ta, Tw = Tw, dt_bc = dt_bc, prescribed = prescribed)
        end
    end

    if has_wind(config.user)
        bc = config.boundary
        t_now = state.time
        w10   = bc.w10[itime]
        wangl = bc.wangle[itime]
        wcd   =!isempty(bc.windcd) ? bc.windcd[itime] :
                (w10 < 11.0 ? 1.2e-3 : 0.49e-3 + 0.065e-3 * w10)
        if config.user.solver.fortran_numerics
            tau_norm = (wcd / 837.0 / GRAV) * w10 * w10
            ang_rad  = (pif() / 180.0) * wangl
        else
            tau_norm = (1.0 / 837.0) * wcd * w10^2 / GRAV
            ang_rad  = deg2rad(wangl)
        end
        state.twxsta = tau_norm * cos(ang_rad)
        state.twysta = tau_norm * sin(ang_rad)
    end

    if has_tide(config.user)
        ti = config.user.forcing.tide
        wm = config.user.forcing.window_mean && !lab_units(config.user)
        on_bc = ti.time == config.boundary.timebc
        at(v, k, t) = on_bc && k <= length(v) ? v[k] : _interp_at(v, ti.time, t)
        tide_at(v) = wm ? 0.5 * (at(v, itime, state.time) + at(v, itime + 1, t_window_end)) : at(v, itime, state.time)
        state.detady_now = tide_at(ti.detady)
        if !lab_units(config.user)
            state.dswldt_now = if !isempty(ti.dswldt)
                tide_at(ti.dswldt)
            else
                _dswldt_from_swlbc(config.boundary, state.time)
            end
        else
            state.dswldt_now = 0.0
        end
    else
        state.detady_now = 0.0
        state.dswldt_now = 0.0
    end

    if has_current(config.user)
        ci = config.user.forcing.current
        state.vbc_now = _interp_at(ci.vbc, ci.time, state.time)
        fill!(state.icurrent_solved, false)
    else
        state.vbc_now = 0.0
    end

    state.dt_window = t_window_end - config.user.forcing.time[itime]
    return WindowForcing(wave, t_window_end, state.dt_window, thf)
end

"""
    _step_line!(state, config, wf::WindowForcing, itime, l; ...)

One line through one BC window, in order: `_line_step_thermal!` (sets ALT, hence
`zb_hard`), `_line_step_hydro!`, `_line_step_aeolian!`, `_line_step_slopes!` (runs
even when the hydro phase returned early).
"""
function _step_line!(state::CshoreState, config::CshoreConfig, wf::WindowForcing,
                     itime::Int, l::Int;
                     prov_state::Union{ProvenanceState,Nothing}=nothing,
                     prov_cfg::Union{ProvenanceConfig,Nothing}=nothing)
    _line_step_thermal!(state, config, wf, l)
    _line_step_hydro!(state, config, wf.wave, itime, l, wf.t_window_end;
                      prov_state=prov_state, prov_cfg=prov_cfg)
    _line_step_aeolian!(state, config, wf, l; prov_state=prov_state, prov_cfg=prov_cfg)
    _line_step_slopes!(state, config, wf, l; prov_state=prov_state, prov_cfg=prov_cfg)
    return nothing
end

"Phase 1: snow + thermal advance for line `l` from the window forcing."
function _line_step_thermal!(state::CshoreState, config::CshoreConfig,
                             wf::WindowForcing, l::Int)
    thf = wf.thf
    thf === nothing && return nothing
    if snow(config.user) !== nothing || !isnan(thf.prescribed)
        update_snow!(state.thermal, something(snow(config.user), SnowConfig()), state, config,
                     thf.Ta, thf.dt_bc, l; prescribed_depth=thf.prescribed)
    end
    update_thermal!(state, config, thermal_config(config.user), state.thermal,
                    thf.Ta, thf.Tw, thf.dt_bc, l)
    return nothing
end

"""
Phase 3: aeolian transport for line `l`, after the wave/morphodynamic sub-steps, with wind and SWL
read at the window start (as the waves and the wind stress are; the window mean with `window_mean`).
"""
function _line_step_aeolian!(state::CshoreState, config::CshoreConfig,
                             wf::WindowForcing, l::Int;
                             prov_state::Union{ProvenanceState,Nothing}=nothing,
                             prov_cfg::Union{ProvenanceConfig,Nothing}=nothing)
    (has_aeolian(config.user) && wf.dt_win > 0) ||
        return nothing
    _update_hp_from_hardbottom!(state, l)
    _step_aeolian_line!(state, config, l, wf.dt_win; t_force = config.user.forcing.time[state.itime],
                        prov_state = prov_state, prov_cfg = prov_cfg)
    update_vegetation_density!(state, config, wf.dt_win)
    return nothing
end

"""
Phase 4: subaerial slope relaxation for line `l`, once per BC window: dry failure
past `slopes.tanphi_dry`, then creep over dt_win.
"""
function _line_step_slopes!(state::CshoreState, config::CshoreConfig,
                            wf::WindowForcing, l::Int;
                            prov_state::Union{ProvenanceState,Nothing}=nothing,
                            prov_cfg::Union{ProvenanceConfig,Nothing}=nothing)
    is_morphodynamic(config.user) || return nothing
    if config.user.bed.slopes.tanphi_dry > 0.0
        aval_before = (prov_state !== nothing && prov_cfg !== nothing) ?
            copy(state.bed_mass[1:state.jmax[l], 1, :]) : nothing
        if _ledger_on()
            v = _ledger_vol(state, l)
            apply_subaerial_avalanche!(state, config, l)
            _ledger_add!("avalanche_dry", _ledger_vol(state, l) - v)
        else
            apply_subaerial_avalanche!(state, config, l)
        end
        if aval_before !== nothing
            step_provenance!(prov_state, prov_cfg, aval_before, state, config, l; route_transport=false)
        end
    end
    if config.user.bed.slopes.creep !== nothing && wf.dt_win > 0
        if prov_state !== nothing && prov_cfg !== nothing
            pk = zeros(state.jmax[l], size(state.bed_mass, 3))
            apply_hillslope_diffusion!(state, config, l, wf.dt_win; pickup = pk)
            step_provenance!(prov_state, prov_cfg, zeros(0, 0), state, config, l; pickup = pk, outlet = :landward)
        else
            apply_hillslope_diffusion!(state, config, l, wf.dt_win)
        end
    end
    return nothing
end

"""
    _interp_at(values, times, t) -> Float64

Linear interpolation of a time series at `t`, clamped to the endpoints.
"""
function _interp_at(values::Vector{Float64}, times::Vector{Float64}, t::Float64)
    n = length(times)
    n == 0 && return 0.0
    t ≤ times[1] && return values[1]
    t ≥ times[n] && return values[n]
    i = searchsortedlast(times, t)
    i = clamp(i, 1, n - 1)
    w = (t - times[i]) / (times[i + 1] - times[i])
    return (1 - w) * values[i] + w * values[i + 1]
end

"""
    _dswldt_from_swlbc(boundary, t) -> Float64

Rate of change of SWL at `t` from `boundary.swlbc` (0 with one time point): DSWLDT
for ITIDE=1 + ILAB=0 when it is not given.
"""
function _dswldt_from_swlbc(boundary, t::Float64)
    tb = boundary.timebc
    sb = boundary.swlbc
    n = length(tb)
    (n < 2) && return 0.0
    t ≤ tb[1] && return (sb[2] - sb[1]) / (tb[2] - tb[1])
    t ≥ tb[n] && return (sb[n] - sb[n - 1]) / (tb[n] - tb[n - 1])
    i = searchsortedlast(tb, t)
    i = clamp(i, 1, n - 1)
    return (sb[i + 1] - sb[i]) / (tb[i + 1] - tb[i])
end

"""
    _interp_thermal(values, times, t0, t1) -> Float64

Average of the linearly interpolated values at `t0` and `t1` (mean air or water
temperature of a BC window), clamped to the endpoints.
"""
function _interp_thermal(values::Vector{Float64}, times::Vector{Float64},
                         t0::Float64, t1::Float64)
    n = length(times)
    n == 0 && return 0.0
    if t1 ≤ times[1];  return values[1];   end
    if t0 ≥ times[n];  return values[n];   end
    @inline function vat(t)
        if t ≤ times[1]; return values[1]; end
        if t ≥ times[n]; return values[n]; end
        i = searchsortedlast(times, t)
        i = clamp(i, 1, n - 1)
        w = (t - times[i]) / (times[i + 1] - times[i])
        return (1 - w) * values[i] + w * values[i + 1]
    end
    return 0.5 * (vat(t0) + vat(t1))
end

"""
    _current_wave_params(config, itime) -> WaveParams

Offshore boundary conditions at time index `itime`; `wangbc` stays in degrees
(LWAVE converts to radians).
"""
function _current_wave_params(config::CshoreConfig, itime::Int)
    bc = config.boundary
    tp    = bc.tpbc[itime]
    hrms0 = bc.hrmsbc[itime]
    angle = bc.wangbc[itime]
    swl   = bc.swlbc[itime]
    wkpo  = (2 * pif() / tp)^2 / GRAV
    wset  = config.user.forcing.wset === nothing ? NaN : bc.wsetbc[itime]
    return WaveParams(; tp=tp, hrms0=hrms0, angle=angle, swl=swl, wkpo=wkpo, wset=wset)
end

function _locate_crest!(state::CshoreState, config::CshoreConfig, l::Int)
    jmax_l = state.jmax[l]
    zbc = isempty(state.bottom_zb[l]) ? view(state.zb, :, l) : state.bottom_zb[l]
    rcrest = crest_levels(config.user)
    if !isempty(rcrest) && rcrest[min(l, length(rcrest))] > -1e10
        rc = rcrest[min(l, length(rcrest))]
        jc = findfirst(j -> zbc[j] ≥ rc, 1:jmax_l)
        state.jcrest[l] = jc === nothing ? argmax(view(zbc, 1:jmax_l)) : jc
    elseif config.user.solver.fortran_numerics
        _fortran_crest!(state, config, l)
        return nothing
    else
        zmax = -Inf
        state.jcrest[l] = jmax_l
        @inbounds for j in 1:jmax_l
            if zbc[j] > zmax
                zmax = zbc[j]
                state.jcrest[l] = j
            end
        end
    end
    state.rcrest[l] = state.zb[state.jcrest[l], l]
    return nothing
end

"""
    _fortran_crest!(state, config, l)

cshore.f's RCREST/JCREST: the LAST node at the profile maximum (`>=`). Fixed bed:
from the raw interpolation of the input profile (BOTTOM 2423-2447); moving bed: from
the current bed, after every sub-step (BOTTOM 2510-2518, main 1288-1296).
"""
function _fortran_crest!(state::CshoreState, config::CshoreConfig, l::Int)
    jmax_l = state.jmax[l]
    z = if is_morphodynamic(config.user)
        view(state.zb, 1:jmax_l, l)
    else
        bi = config.bathymetry; nb = bi.nbinp[l]
        [interp1(view(bi.xbinp, 1:nb, l), view(bi.zbinp, 1:nb, l), state.xb[j]) for j in 1:jmax_l]
    end
    rc = z[1]; jc = state.jcrest[l] > 0 ? state.jcrest[l] : 1
    @inbounds for j in 2:jmax_l
        if z[j] - rc >= 0.0
            rc = z[j]; jc = j
        end
    end
    state.jcrest[l] = jc; state.rcrest[l] = rc
    return nothing
end

"""
    _fortran_crest_step!(state, config, l)

The end-of-sub-step crest update of cshore.f (main 1286-1296), keeping the crest it
replaces in `jcrest_out`/`rcrest_out`: OUTPUT runs before the update and prints that one.
"""
function _fortran_crest_step!(state::CshoreState, config::CshoreConfig, l::Int)
    state.jcrest_out[l] = state.jcrest[l]; state.rcrest_out[l] = state.rcrest[l]
    _fortran_crest!(state, config, l)
    return nothing
end

"""
    _morphodynamic_substep!(state, config, l, t_window_end;
                            prov_state=nothing, prov_cfg=nothing) -> iend::Bool

One morphodynamic sub-step on line `l`, after its hydrodynamic sub-step: sediment
transport, adaptive Δt, per-fraction mass balance, hardbottom clamp, avalanching,
ICLAY/IVEG hooks. Returns `true` when the end of the BC window is reached.
"""
function _morphodynamic_substep!(state::CshoreState, config::CshoreConfig,
                                 l::Int, t_window_end::Float64;
                                 prov_state::Union{ProvenanceState,Nothing}=nothing,
                                 prov_cfg::Union{ProvenanceConfig,Nothing}=nothing)
    stale_hp = config.user.solver.exner === :fortran_change && _stale_hp(config)
    stale_hp || _update_hp_from_hardbottom!(state, l)
    _column_sync_cover!(state, config, l)
    active_layer_fractions!(state, config, l)
    smooth_active_composition!(state, config, l)

    stale_hp || _update_hp_from_hardbottom!(state, l)

    st_ = config.user.structures
    jm = state.jmax[l]
    state.wall_exposed = st_ !== nothing && st_.wall && jm >= 2 &&
                         state.zb[jm - 1, l] < state.zb_hard[jm, l]

    sedtra!(state, config, l)
    _fortran_qwx(config) && _sedtra_qwx!(state, config, l)
    fill!(state.wd_save, NaN)

    _apply_supply_factor!(state, config, l)
    state.supply_factor_applied = true

    result = compute_timestep!(state, config, l, t_window_end)

    jmax_l = state.jmax[l]
    bed_mass_before = if prov_state !== nothing
        copy(state.bed_mass[1:jmax_l, 1, :])
    else
        nothing
    end

    if config.user.solver.exner === :fortran_change
    elseif _ledger_on()
        ρs = sediment(config.user).sg * 1000.0
        mpm = ρs * (1.0 - config.user.initial.composition.porosity)
        exp_dv = 0.0
        @inbounds for j in 1:jmax_l
            pj = 0.0
            for k in 1:size(state.pickup_fractions, 2)
                pj += state.pickup_fractions[j, k]
            end
            exp_dv -= pj * state.dxc[j] / mpm
        end
        _ledger_add!("transport_expected", exp_dv)
        _ledger_add!("pk_driver", exp_dv)
        v0 = _ledger_vol(state, l)
        update_bed_composition!(state, config, l, result.delt)
        _ledger_add!("transport", _ledger_vol(state, l) - v0)
    else
        update_bed_composition!(state, config, l, result.delt)
    end

    if _ledger_on()
        v = _ledger_vol(state, l)
        apply_hardbottom_clamp!(state, config, l)
        v2 = _ledger_vol(state, l); _ledger_add!("clamp", v2 - v); v = v2
        config.user.bed.slopes.underwater && apply_underwater_avalanche!(state, config, l)
        _ledger_add!("avalanche_uw", _ledger_vol(state, l) - v); v = _ledger_vol(state, l)
        config.user.bed.slopes.tanphi_dry > 0.0 && apply_subaerial_avalanche!(state, config, l)
        _ledger_add!("avalanche_dry", _ledger_vol(state, l) - v)
    else
        apply_hardbottom_clamp!(state, config, l)
        config.user.bed.slopes.underwater && apply_underwater_avalanche!(state, config, l)
        config.user.bed.slopes.tanphi_dry > 0.0 && apply_subaerial_avalanche!(state, config, l)
    end

    if prov_state !== nothing && prov_cfg !== nothing && bed_mass_before !== nothing
        step_provenance!(prov_state, prov_cfg, bed_mass_before, state, config, l)
    end

    if has_clay(config.user) && config.user.solver.exner !== :fortran_change
        eroson!(state, config, l; t_window_end=t_window_end)
    end

    if veg_mode(config.user) in (1, 3) && is_morphodynamic(config.user) && !is_dike_mode(config.user)
        check_vegetation_uprooting!(state, config, l)
    end

    if result.iend && l == config.grid.nl && config.user.bed.alongshore_gradient
        _iqydy_change!(state, config)
    end

    _accumulate_series!(state, config, l, result.delt)
    config.user.solver.fortran_numerics && !_ponding(config) && _fortran_crest_step!(state, config, l)
    state.time += result.delt
    return result.iend
end

"""
    _sedtra_qwx!(state, config, l)

cshore.f's global QWX as SEDTRA leaves it (loop 150, 4520-4531): the swash water flux
at JDRY when the swash zone extends past JR.
"""
function _sedtra_qwx!(state::CshoreState, config::CshoreConfig, l::Int)
    (config.user.solver.swash_zone && state.jdry > state.jr) || return nothing
    j = state.jdry
    if !has_porous(config.user) && !has_infiltration(config.user)
        q = state.qo[l]
        if _ponding(config) && state.nopond == 0
            j >= state.jx2 && (q = state.qm)
            if state.jxw < j < state.jx2
                q = state.qo[l] - (state.qo[l] - state.qm) * (state.xb[j] - state.xb[state.jxw]) /
                                  (state.xb[state.jx2] - state.xb[state.jxw])
            end
        end
        state.qwx = q
    else
        state.qwx = state.qo[l] - state.qp[j]
    end
    return nothing
end

@inline function _accumulate_series!(state::CshoreState, config::CshoreConfig, l::Int, dt::Float64)
    jm = state.jmax[l]
    state.tsqo[l] += dt * (_ponding(config) && state.nopond == 0 ? state.qm : state.qo[l])
    @inbounds for k in 1:size(state.qbx, 2)
        state.tsqbx[l] += dt * state.qbx[jm, k]
        state.tsqsx[l] += dt * state.qsx[jm, k]
    end
    return nothing
end

function _tidal_flux!(state::CshoreState, config::CshoreConfig, l::Int)
    (has_tide(config.user) && !lab_units(config.user)) || return nothing
    fill!(state.qtide, 0.0)
    jswl = state.jswl[l]
    if jswl > 0 && jswl <= state.jmax[l]
        @inbounds for j in 1:jswl
            state.qtide[j] = (state.xb[jswl] - state.xb[j]) * state.dswldt_now
        end
    end
    return nothing
end

"""
    _line_step_hydro!(state, config, wave, itime, l, t_window_end)

Hydrodynamics and morphodynamic sub-steps of line `l` in BC window `itime`, until
`state.time` reaches `t_window_end`. A fixed bed or calm window takes one wave
solve for the whole window.
"""
function _line_step_hydro!(state::CshoreState, config::CshoreConfig,
                         wave::WaveParams, itime::Int, l::Int,
                         t_window_end::Float64;
                         prov_state::Union{ProvenanceState,Nothing}=nothing,
                         prov_cfg::Union{ProvenanceConfig,Nothing}=nothing)
    _reject_out_of_scope_flags(config)

    state.wsetup[1] = 0.0
    state.hrms[1]   = wave.hrms0
    state.qo[l]     = 0.0
    state.tsqo[l] = 0.0; state.tsqbx[l] = 0.0; state.tsqsx[l] = 0.0
    if config.user.bed.alongshore_gradient
        @inbounds for j in 1:state.jmax[l]
            state.vy[j, l] = 0.0
            state.dzx[j, l] = state.zb[j, l]
        end
    end


    trans_pond = config.user.hydro.transmission || _ponding(config)
    trans_pond ||(config.user.solver.fortran_numerics && itime > 1) || _locate_crest!(state, config, l)
    _ponding(config) && (state.qm = 0.0)

    max_substeps = 100_000
    gw_stepped = false
    for _substep in 1:max_substeps
        _check_time_limit(state)
        swl = wave.swl
        jmax_l = state.jmax[l]
        ichk = false
        state.jswl[l] = jmax_l
        @inbounds for j in 1:jmax_l
            d = swl - state.zb[j, l]
            state.swldep[j, l] = d
            if !ichk && d < 0.0
                state.jswl[l] = j
                ichk = true
            end
        end
        _tidal_flux!(state, config, l)
        compute_bed_slope!(state, config, l)
        state.por_sep && _update_hp_por!(state, l)
        config.user.hydro.transmission && _watran_window!(state, config, itime, l, swl)
        _ponding(config) && _ponded!(state, config, l)

        state.wsetup[1] = 0.0

        wci_along_active =config.user.hydro.alongshore && config.user.hydro.wave_current && _angle_on(state, config)
        wci_along_maxite = wci_along_active ? config.user.solver.iwcint_along_maxite : 1
        wci_along_tol    = config.user.solver.iwcint_along_tol

        if wci_along_active
            jmax_seed = state.jmax[l]
            @inbounds for j in 1:jmax_seed
                state.vmean_prev[j] = state.vmean[j]
            end
        end

        wci_residual = NaN
        wci_iters = 0
        for iwci_pass in 1:wci_along_maxite
            wci_iters = iwci_pass

            itemax =is_morphodynamic(config.user) ? 4 : 20
            config.user.solver.fortran_numerics && (state.iteqo = 1)
            transform_waves!(state, config, wave, l)
            if !config.user.solver.swash_zone
                state.jwd = state.jr; state.jdry = state.jr; state.swash_still = false
                state.qotf = 0.0; state.qo[l] = 0.0
            else
                trans_end() = config.user.hydro.transmission && state.jr == state.jmax[l]
                function no_swash!()
                    state.jwd = state.jr; state.jdry = state.jr; state.qo[l] = 0.0
                    state.swash_still = false
                    return true
                end
                qo_used = state.qo[l]
                state.iteqo = 1
                converged = trans_end() ? no_swash!() : overtopping_rate!(state, config, itime, l, 1)
                converged || _omessg_2904(state.jr, l, state.time, 1, qo_used, state.qo[l])
                if !converged
                    for iteqo in 2:itemax
                        qo_used = state.qo[l]
                        state.iteqo = iteqo
                        transform_waves!(state, config, wave, l)
                        converged = trans_end() ? no_swash!() : overtopping_rate!(state, config, itime, l, iteqo)
                        converged || _omessg_2904(state.jr, l, state.time, iteqo, qo_used, state.qo[l])
                        if converged; break; end
                    end
                end
                dqo = state.qo[l] - qo_used
                if dqo != 0.0
                    @inbounds for i in 1:state.jr
                        state.h[i] > 0.0 || continue
                        state.umean[i] += dqo / state.h[i]
                        sigt = state.cp[i] * state.sigsta[i]
                        state.usta[i] = sigt > 1e-10 ? min(state.umean[i] / sigt, 1.0) : 0.0
                    end
                end
            end

            if config.user.solver.fortran_numerics && _angle_on(state, config)
                @inbounds for i in 1:state.jr
                    state.vstd[i] = state.cp[i] * state.sigsta[i] * abs(state.stheta[i])
                end
            end
            if _fortran_qwx(config)
                q = state.qo[l]
                has_porous(config.user) && (q -= _hp_por(state, state.jr, l) * state.upmean[state.jr])
                has_tide(config.user) && !lab_units(config.user) && (q += state.qtide[state.jr])
                state.qwx = q
            end
            jr   = state.jr
            jwd  = state.jwd
            jdry = state.jdry
            @inbounds for j in 1:min(jwd, jmax_l)
                state.pwet[j] = 1.0
            end
            copyto!(state.umean_wave, state.umean)
            copyto!(state.ustd_wave,  state.ustd)
            if jdry > jr
                tranwd!(state.h,    jr, state.hwd,    jwd, jdry)
                tranwd!(state.sigma, jr, state.sigwd,  jwd, jdry)
                tranwd!(state.umean, jr, state.umeawd, jwd, jdry)
                tranwd!(state.ustd,  jr, state.ustdwd, jwd, jdry)
                if has_porous(config.user) && !has_infiltration(config.user)
                    tranwd!(state.upmean, jr, state.upmwd, jwd, jdry)
                end
                if _angle_on(state, config)
                    tranwd!(state.vmean, jr, state.vmeawd, jwd, jdry)
                    tranwd!(state.vstd,  jr, state.vstdwd, jwd, jdry)
                end
                @inbounds for j in 1:min(jdry, jmax_l)
                    state.hrms[j] = SQR8 * state.sigma[j]
                end
            elseif jdry < jr || (jdry == jr && config.user.solver.fortran_numerics)
                jdry = jr; state.jdry = jr
                @inbounds for j in (jwd + 1):jr
                    state.pwet[j] = 1.0
                end
            end
            if config.user.solver.smoothing && config.user.solver.smoothing_operator === :fortran_boxcar
                jd = max(jdry, jr)
                npt = fortran_npt(config, itime, wave.hrms0)
                if jd ≥ 2
                    smooth_boxcar!(view(state.h,     1:jd), npt)
                    smooth_boxcar!(view(state.sigma, 1:jd), npt)
                    smooth_boxcar!(view(state.ustd,  1:jd), npt)
                    smooth_boxcar!(view(state.umean, 1:jd), npt)
                end
                if has_porous(config.user) && !has_infiltration(config.user) && jd ≥ 2
                    smooth_boxcar!(view(state.upmean, 1:jd), npt)
                    if config.user.solver.swash_zone
                        swl_bc = config.boundary.swlbc[itime]
                        @inbounds for j in 2:min(jd, jmax_l)
                            zpj = _zp_por(state, j, l)
                            dzp = zpj
                            if dzp < swl_bc && zpj >= _zp_por(state, j - 1, l)
                                dzp = swl_bc
                            end
                            etapor = state.zb[j, l] * state.pwet[j] + dzp * (1.0 - state.pwet[j])
                            state.qp[j] = state.upmean[j] * (min(etapor, _ztop_por(state, j, l)) - zpj) * state.pwet[j]
                        end
                    end
                end
                if _angle_on(state, config)
                    if jd ≥ 2
                        smooth_boxcar!(view(state.vmean, 1:jd), npt)
                        smooth_boxcar!(view(state.vstd,  1:jd), npt)
                    end
                    jr ≥ 2 && smooth_boxcar!(view(state.vsta, 1:jr), npt)
                end
                if jr ≥ 2
                    smooth_boxcar!(view(state.usta,  1:jr), npt)
                    smooth_boxcar!(view(state.dfsta, 1:jr), npt)
                    if config.user.hydro.roller
                        smooth_boxcar!(view(state.rq, 1:jr), npt)
                    else
                        smooth_boxcar!(view(state.dbsta, 1:jr), npt)
                    end
                end
                @inbounds for j in 1:min(jd, jmax_l)
                    state.hrms[j] = SQR8 * state.sigma[j]
                end
            end
            config.user.hydro.transmission && _watran_post!(state, config, itime, l)

            runup_statistics!(state, config, itime, l)

            if groundwater_model(config.user) !== nothing && !gw_stepped
                step_groundwater!(state, config, wave, l,
                                  t_window_end - config.user.forcing.time[itime])
                gw_stepped = true
            end

            if !wci_along_active
                break
            end
            jmax_cur = state.jmax[l]
            local res = 0.0
            @inbounds for j in 1:jmax_cur
                d = abs(state.vmean[j] - state.vmean_prev[j])
                d > res && (res = d)
            end
            wci_residual = res
            if res < wci_along_tol
                break
            end
            @inbounds for j in 1:jmax_cur
                state.vmean_prev[j] = state.vmean[j]
            end
        end

        if is_fixed_bed(config.user) || _is_calm_window(config, wave)
            state.delt =t_window_end - state.time
            _accumulate_series!(state, config, l, is_fixed_bed(config.user) ? 1.0 : state.delt)
            state.time = t_window_end
            return state
        end

        if is_dike_mode(config.user)
            if !state.eroson_initialized[l]
                @inbounds for j in 1:state.jmax[l]
                    state.zb0[j, l] = state.zb[j, l]
                end
            end
            iend, dt_used = eroson!(state, config, l; t_window_end=t_window_end)
            config.user.solver.fortran_numerics && !_ponding(config) && _fortran_crest_step!(state, config, l)
            _accumulate_series!(state, config, l, dt_used)
            state.time += dt_used
            if iend || state.time >= t_window_end
                return state
            end
            continue
        end

        iend = _morphodynamic_substep!(state, config, l, t_window_end;
                                       prov_state=prov_state, prov_cfg=prov_cfg)
        trans_pond && _crest_update!(state, config, l)
        iend && return state
    end
    error("_line_step_hydro!: exceeded $max_substeps sub-steps in BC window " *
          "($(t_window_end - state.time) s remaining) — check CFL / adaptive dt")
end

"""
    _is_calm_window(config, wave) -> Bool

True when the window carries too little wave energy to move sediment
(`numerics.calm_window_hrms`). Never with an imposed alongshore current or a tidal flux.
"""
@inline function _is_calm_window(config::CshoreConfig, wave::WaveParams)
    config.user.numerics.calm_window_hrms >= 0.0        || return false
    wave.hrms0 <= config.user.numerics.calm_window_hrms || return false
    has_current(config.user) && return false
    has_tide(config.user) && return false
    return true
end

"""
    _apply_supply_factor!(state, config, l)

Hook for global supply limiters, called once per sub-step before the bed update. A
no-op: the per-fraction supply limit is applied inside `_transport_kernel`.
"""
function _apply_supply_factor!(state::CshoreState, config::CshoreConfig, l::Int)
    return state
end

"""
    _update_hp_from_hardbottom!(state, l)

`state.hp[j, l] = max(0, zb − zb_hard)`; `+Inf` where `zb_hard = -Inf` (no
hardbottom). Must run before `sedtra!`.
"""
function _update_hp_from_hardbottom!(state::CshoreState, l::Int)
    jmax_l = state.jmax[l]
    @inbounds for j in 1:jmax_l
        zh = state.zb_hard[j, l]
        if zh == -Inf
            state.hp[j, l] = Inf
        else
            d = state.zb[j, l] - zh
            state.hp[j, l] = d > 0 ? d : 0.0
        end
    end
    return state
end

"""
    _reject_out_of_scope_flags(config)

Guard against unsupported flag combinations; none is rejected at present.
"""
function _reject_out_of_scope_flags(config::CshoreConfig)
    return nothing
end

"""
    _transform_waves_seaward_bc!(state, config, wave, l) -> Bool

Seaward boundary state at j=1 for the wave march. Returns `false` when the seaward
node is dry (`state.jr/xr/zr` pinned to j=1; no march).
"""
function _transform_waves_seaward_bc!(state::CshoreState, config::CshoreConfig,
                                      wave::WaveParams, l::Int)
    rq_bc  = 0.0
    eps1   = config.user.solver.eps1
    iangle = Int(_angle_on(state, config))
    iveg   = veg_mode(config.user)
    iroll  = Int(config.user.hydro.roller)
    iwcint = Int(config.user.hydro.wave_current)

    if state.hrms[1] < 1e-5
        state.hrms[1] = 1e-5
    end
    config.user.solver.fortran_numerics && (state.vmean[1] = 0.0)
    state.sigma[1]  = state.hrms[1] / SQR8
    isnan(wave.wset) || (state.wsetup[1] = wave.wset)
    state.h[1]      = state.wsetup[1] + state.swldep[1, l]
    if state.h[1] ≤ eps1
        state.jr = 1
        state.xr = state.xb[1]
        state.zr = state.zb[1, l]
        return false
    end
    state.sigsta[1] = state.sigma[1] / state.h[1]
    wcf = iwcint == 1 && config.user.solver.wave_current_flux === :fortran
    wcf || (state.qwx = 0.0)
    state.qwy = 0.0

    lwave!(state, config, 1, l, state.h[1], wave; hrms_j=state.hrms[1])

    sigma2 = state.sigma[1]^2
    state.sxxsta[1] = sigma2 * state.fsx
    state.efsta[1]  = sigma2 * state.fe
    if iangle == 1
        state.sxysta[1] = sigma2 * state.fsy
    end
    if wcf
        state.qwx = state.qo[l]
        if has_tide(config.user) && !lab_units(config.user)
            state.qwx += state.qtide[1]
        end
        qwy1 = GRAV * sigma2 * state.stheta[1] / state.cp[1]
        state.sxxsta[1] += state.qwx^2 / (GRAV * state.h[1])
        iangle == 1 && (state.sxysta[1] += state.qwx * qwy1 / (GRAV * state.h[1]))
    end

    if config.user.bed.friction_model === :swart
        _update_fb2_swart!(state, config, 1, l, state.sigsta[1] * state.cp[1], state.wt[1])
    end
    if state.fb2[1, l] > 0.0 || stems_act(state, config, 1, l, state.h[1])
        usigt = -state.sigsta[1] * GRAV * state.h[1] / state.cp[1]^2
        if iangle == 1
            usigt *= state.ctheta[1]
        end
        dum = state.sigsta[1] * state.cp[1]
        if wcf && dum > 1e-10
            usigt += state.qwx / state.h[1] / dum
        end
        gbx, gf = friction_coefficients(state.ctheta[1], usigt, state.stheta[1], 0.0, iangle)
        state.gbx[1] = gbx
        state.gf[1]  = gf
        state.tbxsta[1] = state.fb2[1, l] * gbx * dum^2 / GRAV
        state.dfsta[1]  = state.fb2[1, l] * gf  * dum^3 / GRAV
        if iveg in (1, 2)
            apply_veg_friction!(state, config, 1, l, state.h[1], dum)
        end
    else
        state.tbxsta[1] = 0.0
        state.dfsta[1]  = 0.0
    end

    dbreak!(state, config, 1, l, state.hrms[1], state.h[1], state.wt[1])
    if has_porous(config.user)
        if config.user.solver.fortran_numerics
            state.upmean[1] = 0.0; state.qp[1] = 0.0; state.upstd[1] = 0.0; state.dpsta[1] = 0.0
        else
            porous_flow!(state, config, 1, l, state.wkp_arr[1] * state.sigma[1], 0.0)
        end
    end
    if iveg == 3
        veg_dissipation!(state, config, 1, l)
    end

    if iroll == 1
        state.rq[1] = rq_bc
        state.sxxsta[1] += state.rx[1] * state.rq[1]
    end

    begin
        h_1 = state.h[1]
        state.wsetup[1] = !isnan(wave.wset) ? wave.wset :
                          (h_1 > eps1 ? state.sxxsta[1] / (GRAV * h_1) : 0.0)
    end

    if iwcint == 1 && !wcf
        if state.h[1] > config.user.solver.min_depth_wcint
            usigt_1 = state.fb2[1, l] > 0.0 ?
                -state.sigsta[1] * GRAV * state.h[1] / state.cp[1]^2 : 0.0
            if iangle == 1; usigt_1 *= state.ctheta[1]; end
            sigt_1 = state.sigsta[1] * state.cp[1]
            state.qwx = usigt_1 * sigt_1 * state.h[1]
        else
            state.qwx = 0.0
        end
        if has_tide(config.user) && !lab_units(config.user)
            state.qwx += state.qtide[1]
        end
    end
    return true
end

"""
    srfsp!(state, config, wave, l)

Surf similarity parameter ξ = tanβ / √(H₀/L₀) in `state.ssp` (cshore.f Subr.23 SRFSP):
deep-water height `√2·Hrms₀`, wavelength `2π/WKPO`, bed slope across the runup node `jr`.
"""
function srfsp!(state::CshoreState, config::CshoreConfig, wave::WaveParams, l::Int)
    jr = state.jr
    jmax_l = state.jmax[l]
    (jr > 1 && jr < jmax_l) || return nothing
    cp1 = state.cp[1]
    (isfinite(cp1) && cp1 > 0.0) || return nothing

    co  = GRAV * wave.tp / (2 * pif())
    arg = min(abs(co / cp1 * state.stheta[1]), SQR2 / 2.0)
    thetao = asin(arg)
    denom = 0.5 * co * cos(thetao)
    denom > 0.0 || return nothing
    hrmso = state.hrms[1] * sqrt(max((cp1 * state.wn[1] * state.ctheta[1]) / denom, 0.0))

    dxr = state.xb[jr + 1] - state.xb[jr - 1]
    dxr != 0.0 || return nothing
    tanb = (state.zb[jr + 1, l] - state.zb[jr - 1, l]) / dxr

    l0 = 2 * pif() / wave.wkpo
    steep = SQR2 * hrmso / l0
    steep > 0.0 || return nothing
    ssp = tanb / sqrt(steep)
    isfinite(ssp) && (state.ssp = ssp)
    return nothing
end

"""
    _omessg(f)

Call `f(io)` with cshore.f's OMESSG file (unit 40) when the run writes FORTRAN output
in FORTRAN mode (set by `step_bc_window!`); otherwise do nothing.
"""
function _omessg(f::F) where {F}
    io = get(task_local_storage(), :cshore_omessg, nothing)
    io isa IO && f(io)
    return nothing
end

"""cshore.f FORMAT 2901: the march ends where the square of σ is negative."""
_omessg_2901(jp1, l, time, iteqo, ite, qo) = _omessg() do io
    _rec(io); _rec(io, "END OF LANDWARD MARCHING: ")
    _rec(io, "Square of sigma SIGTIE is negative at node ", _fI(jp1, 6), "Line=", _fI(l, 3))
    _rec(io, " TIME =", _fF(time, 13, 3), " ITEQO=", _fI(iteqo, 2), " ITE=", _fI(ite, 2), " QO=", _fF(qo, 13, 9))
end

"""cshore.f FORMAT 2902: the march ends where the depth falls below EPS1."""
_omessg_2902(jp1, l, time, iteqo, qo) = _omessg() do io
    _rec(io); _rec(io, "END OF LANDWARD MARCHING: ")
    _rec(io, "Water depth is less than EPS1 at node ", _fI(jp1, 6), "Line=", _fI(l, 3))
    _rec(io, " TIME =", _fF(time, 13, 3), " ITEQO =", _fI(iteqo, 2), " QO =", _fF(qo, 13, 9))
end

"""cshore.f FORMAT 2903: the march iteration at a node did not converge."""
_omessg_2903(maxite, eps1, jp1, l, time, qo) = _omessg() do io
    _rec(io); _rec(io, "WARNING: Convergence was not reached after MAXITE= ", _fI(maxite, 4))
    _rec(io, " iterations with relative error EPS1 = ", _fE(eps1, 17, 5))
    _rec(io, "at node JP1 = ", _fI(jp1, 4), " Line L=", _fI(l, 3), " TIME= ", _fF(time, 13, 3))
    _rec(io, "QO(L)=", _fF(qo, 13, 9))
end

"""cshore.f FORMAT 2904: QORATE did not converge on this QO iteration."""
_omessg_2904(jr, l, time, iteqo, qoused, qo) = _omessg() do io
    _rec(io); _rec(io, "NO CONVERGENCE OF QO ITERATION")
    _rec(io, "Landward end node JR=", _fI(jr, 6), " Line=", _fI(l, 3), " TIME=", _fF(time, 13, 3))
    _rec(io, "Iteration number ITEQO=", _fI(iteqo, 3), "   assumed QO=", _fF(qoused, 13, 9))
    _rec(io, "computed QO=", _fF(qo, 13, 9))
end

"""
    transform_waves!(state, config, wave, l)

Landward-marching wave solver: energy-flux equation for σ² and cross-shore momentum
equation for the setup, node by node with a predictor-corrector iteration. The march
ends at JMAX-1 or where the depth drops below EPS1.
"""
function transform_waves!(state::CshoreState, config::CshoreConfig,
                          wave::WaveParams, l::Int)
    eps1   = config.user.solver.eps1
    eps2   = config.user.solver.eps2
    maxite = config.user.solver.maxite
    dxf    = state.dxf
    iangle = Int(_angle_on(state, config))
    iveg   = veg_mode(config.user)
    iroll  = Int(config.user.hydro.roller)
    iwcint = Int(config.user.hydro.wave_current)
    iwcint_along = Int(config.user.hydro.alongshore)

    wcf =iwcint == 1 && config.user.solver.wave_current_flux === :fortran
    @inline _qwy_f(hh, vv, sig, jj, rqv) =
        hh * vv + GRAV * sig^2 * state.stheta[jj] / state.cp[jj] + (iroll == 1 ? rqv * state.stheta[jj] : 0.0)
    @inline _qdisp_f(jj, qwy) = iangle == 0 ? state.qwx :
        state.qwx * state.ctheta[jj] + qwy * state.stheta[jj]
    @inline qdisp_at(j::Int) =
        if iwcint == 0
            0.0
        elseif iwcint_along == 1 && iangle == 1
            state.qwx + state.vmean_prev[j] * state.stheta[j] * state.h[j]
        else
            state.qwx
        end

    @inline function _vmean_trial(jp1::Int, j::Int, sxy_jp1::Float64, h_jp1::Float64,
                                  sigsta_jp1::Float64, cth::Float64, sth::Float64, dx_::Float64;
                                  usigt::Float64 = 0.0, predictor::Bool = false)
        state.fb2[jp1, l] > 0.0 || return 0.0
        dsxy = sxy_jp1 - state.sxysta[j]
        if sth * dsxy > 0.0; dsxy = 0.0; end
        tby = -dsxy / dx_ + state.twysta
        if has_tide(config.user) || has_current(config.user)
            tby -= h_jp1 * state.detady_now
        end
        vegcv = 1.0
        if veg_mode(config.user) >= 1
            if predictor && config.user.solver.fortran_numerics
                vg =veg_drag(config.user)::VegetationInput
                vh = size(state.vegh, 1) > 0 ? state.vegh[jp1, l] : vg.vegh[jp1, l]
                vegcv = 1.0 + (sigsta_jp1 > h_jp1 ? h_jp1 : vh) * vg.vegfb[jp1, l]
            else
                vegcv = veg_longshore_factor(state, config, jp1, l, h_jp1)
            end
        end
        dum3 = state.cp[jp1]^2 / GRAV
        gby = tby / (state.fb2[jp1, l] * dum3 * sigsta_jp1^2) / vegcv
        return longshore_vstgby(cth, usigt, sth, gby) * sigsta_jp1 * state.cp[jp1]
    end

    _transform_waves_seaward_bc!(state, config, wave, l) ||
        return state

    jdum = state.jmax[l]
    if config.user.hydro.transmission || _ponding(config) || config.user.solver.fortran_numerics
        state.rcrest[l] > wave.swl && (jdum = state.jcrest[l])
        config.user.hydro.transmission && state.ioflow == 1 && (jdum = state.jcrest[l])
    end
    jp1 = 1
    march_aborted = false
    state.march_abort = 0
    for j in 1:(state.jmax[l] - 1)
        jp1 = j + 1
        dx   = dxf[j]
        dxd2 = 0.5 * dx

        diss_j = state.dfsta[j] + state.dbsta[j]
        if has_porous(config.user); diss_j += state.dpsta[j]; end
        if iveg == 3; diss_j += state.dvegsta[j]; end
        dum = diss_j * state.wt[j]
        dum = (state.efsta[j] - dx * dum) / state.fe
        if dum ≤ 0.0
            h_sub = state.wsetup[j] + state.swldep[jp1, l]
            if config.user.hydro.submerged_transmission && h_sub >= config.user.solver.submerged_h_min
                dum = (min(config.user.solver.sismax, 0.25) * h_sub)^2
            else
                _omessg_2901(j + 1, l, state.time, state.iteqo, 0, state.qo[l])
                jp1 = j
                march_aborted = true
                state.march_abort = 1
                break
            end
        end
        sigite = sqrt(dum)

        rqite = 0.0
        if iroll == 1
            rqite = state.rq[j] + dx * (state.dbsta[j] - state.rbeta[j] * state.rq[j]) / state.re[j]
            rqite = max(0.0, rqite)
        end

        state.sxxsta[jp1] = state.fsx * sigite^2
        if iangle == 1
            state.sxysta[jp1] = state.fsy * sigite^2
        end
        if iroll == 1
            state.sxxsta[jp1] += state.rx[j] * state.rq[j]
            if iangle == 1
                state.sxysta[jp1] += state.ry[j] * state.rq[j]
            end
        end
        if wcf
            state.sxxsta[jp1] += state.qwx^2 / GRAV / state.h[j]
        end
        tb_pred = state.tbxsta[j]
        if iveg == 3 && config.user.solver.fortran_numerics
            tb_pred = veg_momentum_multiplier(state, config, j, l) * state.tbxsta[j]
            if _veg_gate(state, config, j, l)
                tb_pred += phase_averaged_drag(state, config, j, l, state.hrms[j], state.h[j])
            end
        elseif iveg == 3
            tb_pred = veg_bed_stress(state, config, j, l, state.h[j], state.sigsta[j] * state.cp[j]) +
                      veg_stream_stress_node(state, config, j, l)
        end
        state.wsetup[jp1] = state.wsetup[j] -
            (state.sxxsta[jp1] - state.sxxsta[j] +
             (tb_pred - state.twxsta) * dx) / max(state.h[j], eps1)
        hite = state.wsetup[jp1] + state.swldep[jp1, l]

        overtopped = false
        if hite < eps1
            if config.user.hydro.submerged_transmission && -hite < state.hrms[j]
                for k in (jp1 + 1):min(jp1 + 20, state.jmax[l])
                    if state.wsetup[j] + state.swldep[k, l] >= config.user.solver.submerged_h_min
                        overtopped = true; break
                    end
                end
            end
            if overtopped
                hite = config.user.solver.submerged_h_min
                state.wsetup[jp1] = hite - state.swldep[jp1, l]
            else
                _omessg_2902(j + 1, l, state.time, state.iteqo, state.qo[l])
                jp1 = j
                march_aborted = true
                state.march_abort = 2
                break
            end
        end

        qwy_w = 0.0
        if wcf
            state.qwx = state.qo[l]
            has_porous(config.user) && (state.qwx -= state.qp[j])
            if has_tide(config.user) && !lab_units(config.user)
                state.qwx += state.qtide[jp1]
            end
            qwy_w = iangle == 1 ? _qwy_f(hite, state.vmean[j], sigite, j, state.rq[j]) : 0.0
            qdisp_jp1 = _qdisp_f(j, qwy_w)
        else
            qdisp_jp1 = qdisp_at(jp1)
        end
        lwave!(state, config, jp1, l, hite, wave; qdisp=qdisp_jp1, hrms_j=sigite*SQR8)

        vite = 0.0
        if iangle == 1
            sxy_p = state.fsy * sigite^2
            if iroll == 1; sxy_p += state.ry[j] * state.rq[j]; end
            wcf && (sxy_p += state.qwx * qwy_w / GRAV / hite)
            sig_p = min(sigite / hite, config.user.solver.sismax)
            us_p = -state.ctheta[j] * sig_p * hite / (state.cp[jp1]^2 / GRAV)
            if iroll == 1 && sigite > 0.0
                us_p *= 1.0 + (state.cp[jp1] / GRAV) * state.rq[j] / sigite^2
            end
            wcf && (us_p += state.qwx / hite / (sig_p * state.cp[jp1]))
            vite = _vmean_trial(jp1, j, sxy_p, hite, sig_p,
                                state.ctheta[j], state.stheta[j], dx; usigt = us_p, predictor = true)
        end

        if config.user.bed.friction_regime
            sigt_pre = hite > eps1 ? state.cp[jp1] * sigite / hite : 0.0
            ustd_pre = sigt_pre * state.ctheta[jp1]
            _update_fb2_spatial!(state, config, jp1, l, ustd_pre)
        elseif config.user.bed.friction_model === :swart
            _update_fb2_swart!(state, config, jp1, l,
                               hite > eps1 ? state.cp[jp1] * sigite / hite : 0.0, state.wt[jp1])
        end

        converged = false
        ite_aborted = false
        energy_aborted = false
        for ite in 1:maxite
            hrmite = sigite * SQR8
            dbreak!(state, config, jp1, l, hrmite, hite, state.wt[jp1])
            if has_porous(config.user)
                pkhsig = config.user.solver.fortran_numerics ?
                    state.wkp_arr[jp1] * hite * min(sigite / hite, config.user.solver.sismax) :
                    state.wkp_arr[jp1] * sigite
                dedx = (state.wsetup[jp1] - state.wsetup[j]) / dx
                porous_flow!(state, config, jp1, l, pkhsig, dedx)
                if wcf
                    state.qwx = state.qo[l] - state.qp[jp1]
                    has_tide(config.user) && !lab_units(config.user) && (state.qwx += state.qtide[jp1])
                end
            end
            state.sigsta[jp1] = sigite / hite
            if state.sigsta[jp1] > config.user.solver.sismax
                state.sigsta[jp1] = config.user.solver.sismax
            end
            sigt = state.cp[jp1] * state.sigsta[jp1]

            if state.fb2[jp1, l] > 0.0 || stems_act(state, config, jp1, l, hite)
                dum2 = GRAV * hite / state.cp[jp1]^2
                usigt = -state.ctheta[jp1] * state.sigsta[jp1] * dum2
                if iroll == 1 && sigite > 0.0
                    usigt *= 1.0 + (state.cp[jp1] / GRAV) * rqite / sigite^2
                end
                wcf && (usigt += state.qwx / hite / sigt)
                vsigt = iangle == 1 ? vite / sigt : 0.0
                gbx, gf = friction_coefficients(state.ctheta[jp1], usigt,
                                                state.stheta[jp1], vsigt, iangle)
                state.gbx[jp1] = gbx
                state.gf[jp1]  = gf
                state.tbxsta[jp1] = state.fb2[jp1, l] * gbx * sigt^2 / GRAV
                state.dfsta[jp1]  = state.fb2[jp1, l] * gf  * sigt^3 / GRAV
                if iveg in (1, 2)
                    apply_veg_friction!(state, config, jp1, l, hite, sigt)
                end
            else
                usigt = 0.0
                state.tbxsta[jp1] = 0.0
                state.dfsta[jp1]  = 0.0
            end

            if iwcint == 1 && !wcf
                state.qwx = hite > config.user.solver.min_depth_wcint ? usigt * sigt * hite : 0.0
                if has_tide(config.user) && !lab_units(config.user)
                    state.qwx += state.qtide[jp1]
                end
            end

            if iveg == 3
                veg_dissipation!(state, config, jp1, l, hrmite, hite)
            end

            dumd =state.dfsta[jp1] + state.dfsta[j] + state.dbsta[jp1] + state.dbsta[j]
            if has_porous(config.user)
                dumd += state.dpsta[jp1] + state.dpsta[j]
            end
            if iveg == 3
                dumd += state.dvegsta[jp1] + state.dvegsta[j]
            end
            dumd *= 0.5 * (state.wt[j] + state.wt[jp1])
            dum  = (state.efsta[j] - dxd2 * dumd) / state.fe
            if dum ≤ 0.0
                _omessg_2901(j + 1, l, state.time, state.iteqo, ite, state.qo[l])
                jp1 = j
                ite_aborted = true
                energy_aborted = true
                break
            end
            state.sigma[jp1] = sqrt(dum)
            config.user.hydro.saturation_limit && (state.sigma[jp1] = min(state.sigma[jp1], config.user.solver.sismax * hite))

            fortran_roller = iroll == 1 && config.user.solver.fortran_numerics
            if iroll == 1 && !fortran_roller
                dum1 = state.re[jp1] + dxd2 * state.rbeta[jp1]
                dum2 = (state.re[j] - dxd2 * state.rbeta[j]) * state.rq[j] +
                       dxd2 * (state.dbsta[jp1] + state.dbsta[j])
                state.rq[jp1] = max(0.0, dum2 / dum1)
            end

            state.sxxsta[jp1] = state.fsx * state.sigma[jp1]^2
            if iangle == 1
                state.sxysta[jp1] = state.fsy * state.sigma[jp1]^2
            end
            if iroll == 1
                rq_s =fortran_roller ? rqite : state.rq[jp1]
                state.sxxsta[jp1] += state.rx[jp1] * rq_s
                if iangle == 1
                    state.sxysta[jp1] += state.ry[jp1] * rq_s
                end
            end
            wcf && (state.sxxsta[jp1] += state.qwx^2 / GRAV / hite)
            if iveg == 3
                if config.user.solver.fortran_numerics
                    stream_stress = _veg_gate(state, config, j, l) ?
                        0.5 * (phase_averaged_drag(state, config, j, l, state.hrms[j], state.h[j]) +
                               phase_averaged_drag(state, config, jp1, l, hrmite, hite)) : 0.0
                    tb_jp1 = veg_momentum_multiplier(state, config, jp1, l, hite) * state.tbxsta[jp1]
                    tb_j   = veg_momentum_multiplier(state, config, j, l)   * state.tbxsta[j]
                else
                    stream_stress = veg_stream_stress(state, config, j, jp1, l, hrmite, hite)
                    tb_jp1 = veg_bed_stress(state, config, jp1, l, hite, sigt)
                    tb_j   = veg_bed_stress(state, config, j, l, state.h[j], state.sigsta[j] * state.cp[j])
                end
                state.wsetup[jp1] = state.wsetup[j] -
                    (2.0 * (state.sxxsta[jp1] - state.sxxsta[j]) +
                     dx * (tb_jp1 + tb_j + 2.0 * (stream_stress - state.twxsta))) /
                    max(hite + state.h[j], eps1)
            else
                stream_stress = state.fsx * (state.dfsta[jp1] + state.dfsta[j]) /
                                (state.wn[jp1] * state.cp[jp1] + state.wn[j] * state.cp[j])
                state.wsetup[jp1] = state.wsetup[j] -
                    (2.0 * (state.sxxsta[jp1] - state.sxxsta[j]) +
                     dx * (state.tbxsta[jp1] + state.tbxsta[j] +
                           2.0 * (stream_stress - state.twxsta))) /
                    max(hite + state.h[j], eps1)
            end

            state.h[jp1] = state.wsetup[jp1] + state.swldep[jp1, l]
            if overtopped && state.h[jp1] < config.user.solver.submerged_h_min
                state.h[jp1] = config.user.solver.submerged_h_min
                state.wsetup[jp1] = state.h[jp1] - state.swldep[jp1, l]
            end
            state.sigsta[jp1] = state.sigma[jp1] / state.h[jp1]
            if state.sigsta[jp1] > config.user.solver.sismax
                state.sigsta[jp1] = config.user.solver.sismax
            end
            if state.h[jp1] ≤ eps1
                _omessg_2902(j + 1, l, state.time, state.iteqo, state.qo[l])
                jp1 = j
                ite_aborted = true
                break
            end

            if wcf
                qwy_w = iangle == 1 ? _qwy_f(state.h[jp1], vite, state.sigma[jp1], jp1, rqite) : 0.0
                qdisp_jp1 = _qdisp_f(jp1, qwy_w)
            else
                qdisp_jp1 = qdisp_at(jp1)
            end
            lwave!(state, config, jp1, l, state.h[jp1], wave; qdisp=qdisp_jp1, hrms_j=sigite*SQR8)

            ev = 0.0
            if iangle == 1
                sxy_c = state.fsy * state.sigma[jp1]^2
                if iroll == 1; sxy_c += state.ry[jp1] * (fortran_roller ? rqite : state.rq[jp1]); end
                wcf && (sxy_c += state.qwx * qwy_w / GRAV / state.h[jp1])
                state.sxysta[jp1] = sxy_c
                us_c = -state.ctheta[jp1] * state.sigsta[jp1] * state.h[jp1] / (state.cp[jp1]^2 / GRAV)
                if iroll == 1 && state.sigma[jp1] > 0.0
                    us_c *= 1.0 + (state.cp[jp1] / GRAV) * rqite / state.sigma[jp1]^2
                end
                wcf && (us_c += state.qwx / state.h[jp1] / (state.sigsta[jp1] * state.cp[jp1]))
                state.vmean[jp1] = _vmean_trial(jp1, j, sxy_c, state.h[jp1], state.sigsta[jp1],
                                                state.ctheta[jp1], state.stheta[jp1], dx; usigt = us_c)
                ev = abs(state.vmean[jp1] - vite)
            end

            if fortran_roller
                state.rq[jp1] = ((state.re[j] - dxd2 * state.rbeta[j]) * state.rq[j] +
                                 dxd2 * (state.dbsta[jp1] + state.dbsta[j])) /
                                (state.re[jp1] + dxd2 * state.rbeta[jp1])
            end
            esigma = abs(state.sigma[jp1] - sigite)
            eh     = abs(state.h[jp1] - hite)
            erq    = iroll == 1 ? abs(state.rq[jp1] - rqite) : 0.0
            if esigma < eps1 && eh < eps1 && erq < eps2 && ev < eps1
                converged = true
                break
            end
            sigite = 0.5 * (state.sigma[jp1] + sigite)
            hite   = 0.5 * (state.h[jp1] + hite)
            if iangle == 1; vite = 0.5 * (state.vmean[jp1] + vite); end
            if iroll == 1
                rqite = 0.5 * (state.rq[jp1] + rqite)
            end
        end
        if !converged && !ite_aborted && config.user.solver.fortran_numerics
            _omessg_2903(maxite, eps1, jp1, l, state.time, state.qo[l])
            state.sigma[jp1] = sigite
            state.h[jp1] = hite
            iangle == 1 && (state.vmean[jp1] = vite)
            iroll == 1 && (state.rq[jp1] = rqite)
        end
        if ite_aborted
            if config.user.hydro.submerged_transmission && energy_aborted &&
               isfinite(hite) && hite >= config.user.solver.submerged_h_min
                jp1 = j + 1
                state.h[jp1] = hite
                state.sigma[jp1] = min(config.user.solver.sismax, 0.25) * hite
            else
                march_aborted = true
                state.march_abort = energy_aborted ? 1 : 3
                break
            end
        end

        if overtopped && state.h[jp1] < config.user.solver.submerged_h_min
            state.h[jp1] = config.user.solver.submerged_h_min
        end
        config.user.hydro.saturation_limit && (state.sigma[jp1] = min(state.sigma[jp1], config.user.solver.sismax * state.h[jp1]))
        state.hrms[jp1]  = SQR8 * state.sigma[jp1]
        state.wsetup[jp1] = state.h[jp1] - state.swldep[jp1, l]

        if wcf
            qwy_w = iangle == 1 ? _qwy_f(state.h[jp1], state.vmean[jp1], state.sigma[jp1], jp1, state.rq[jp1]) : 0.0
            qdisp_jp1 = _qdisp_f(jp1, qwy_w)
        else
            qdisp_jp1 = qdisp_at(jp1)
        end
        lwave!(state, config, jp1, l, state.h[jp1], wave; qdisp=qdisp_jp1, hrms_j=state.hrms[jp1])
        dbreak!(state, config, jp1, l, state.hrms[jp1], state.h[jp1], state.wt[jp1])
        if iveg == 3
            veg_dissipation!(state, config, jp1, l)
        end
        state.sigsta[jp1] = state.sigma[jp1] / state.h[jp1]
        if state.sigsta[jp1] > config.user.solver.sismax
            state.sigsta[jp1] = config.user.solver.sismax
        end
        sigt = state.sigsta[jp1] * state.cp[jp1]
        if has_porous(config.user)
            pkhsig = state.wkp_arr[jp1] * state.h[jp1] * state.sigsta[jp1]
            dedx = (state.wsetup[jp1] - state.wsetup[j]) / dx
            porous_flow!(state, config, jp1, l, pkhsig, dedx)
            if wcf
                state.qwx = state.qo[l] - state.qp[jp1]
                has_tide(config.user) && !lab_units(config.user) && (state.qwx += state.qtide[jp1])
            end
        end

        sigma2 = state.sigma[jp1]^2
        state.sxxsta[jp1] = sigma2 * state.fsx
        state.efsta[jp1]  = sigma2 * state.fe
        if iangle == 1
            state.sxysta[jp1] = sigma2 * state.fsy
        end
        if iroll == 1
            state.sxxsta[jp1] += state.rx[jp1] * state.rq[jp1]
            if iangle == 1
                state.sxysta[jp1] += state.ry[jp1] * state.rq[jp1]
            end
        end
        if wcf
            state.sxxsta[jp1] += state.qwx^2 / GRAV / state.h[jp1]
            iangle == 1 && (state.sxysta[jp1] += state.qwx * qwy_w / GRAV / state.h[jp1])
        end
        if state.fb2[jp1, l] > 0.0 || stems_act(state, config, jp1, l, state.h[jp1])
            usigt = -state.ctheta[jp1] * state.sigsta[jp1] * state.h[jp1] /
                    (state.cp[jp1]^2 / GRAV)
            if iroll == 1 && state.sigma[jp1] > 0.0
                usigt *= 1.0 + (state.cp[jp1] / GRAV) * state.rq[jp1] / state.sigma[jp1]^2
            end
            wcf && sigt > 0.0 && (usigt += state.qwx / state.h[jp1] / sigt)
            vsigt_f = (iangle == 1 && sigt > 0.0) ? state.vmean[jp1] / sigt : 0.0
            gbx, gf = friction_coefficients(state.ctheta[jp1], usigt,
                                            state.stheta[jp1], vsigt_f, iangle)
            state.gbx[jp1] = gbx
            state.gf[jp1]  = gf
            state.tbxsta[jp1] = state.fb2[jp1, l] * gbx * sigt^2 / GRAV
            state.dfsta[jp1]  = state.fb2[jp1, l] * gf  * sigt^3 / GRAV
            if iveg in (1, 2)
                apply_veg_friction!(state, config, jp1, l, state.h[jp1], sigt)
            end
        else
            state.tbxsta[jp1] = 0.0
            state.dfsta[jp1]  = 0.0
        end
        if iangle == 1 && config.user.solver.fortran_numerics
            dsxy = state.sxysta[jp1] - state.sxysta[j]
            state.stheta[jp1] * dsxy > 0.0 && (dsxy = 0.0)
            tby = -dsxy / dx + state.twysta
            has_tide(config.user) && (tby -= state.h[jp1] * state.detady_now)
            state.tbysta[jp1] = tby
            if j == 1
                state.tbysta[1] = tby
                state.vmean[1] = state.vmean[jp1]
            end
            state.gby[jp1] = state.fb2[jp1, l] > 0.0 ?
                tby / (state.fb2[jp1, l] * state.cp[jp1]^2 / GRAV * state.sigsta[jp1]^2) /
                (iveg >= 1 ? veg_longshore_factor(state, config, jp1, l, state.h[jp1]) : 1.0) : 0.0
        end

        if state.h[jp1] < eps1 || jp1 == jdum
            break
        end
    end

    state.jr = jp1
    state.xr = state.xb[jp1]
    state.zr = state.zb[jp1, l]
    if config.user.bed.friction_model === :swart
        @inbounds for j in (jp1 + 1):state.jmax[l]
            state.fb2[j, l] = state.fb2[jp1, l]
        end
    end

    srfsp!(state, config, wave, l)

    @inbounds for i in 1:jp1
        sigt = state.cp[i] * state.sigsta[i]
        state.ustd[i]  = sigt * state.ctheta[i]
        state.umean[i] = -state.ustd[i] * state.sigsta[i] * GRAV * state.h[i] /
                         state.cp[i]^2
        if iroll == 1 && state.sigma[i] > 1e-10
            state.umean[i] *= (1.0 + (state.cp[i] / GRAV) * state.rq[i] / state.sigma[i]^2)
        end
        qwx_i = state.qo[l]
        if has_porous(config.user)
            qwx_i -= _hp_por(state, i, l) * state.upmean[i]
        end
        if has_tide(config.user) && !lab_units(config.user)
            qwx_i += state.qtide[i]
        end
        if qwx_i != 0.0 && state.h[i] > 0.0
            state.umean[i] += qwx_i / state.h[i]
        end
        state.usta[i]  = sigt > 1e-10 ? min(state.umean[i] / sigt, 1.0) : 0.0

        state.ursell[i] = ursell_number(state.hrms[i], state.wkp_arr[i], state.h[i])
        nl_d = nonlinearity(config)
        sk, as_ = wave_shape(nl_d, state.hrms[i], state.wkp_arr[i], state.h[i])
        state.biphase[i] = nl_d.enabled ? atan(as_, sk) : 0.0

        state.skewness[i]  = sk
        state.asymmetry[i] = as_
        if iangle == 1 && config.user.solver.fortran_numerics
            state.vsta[i] = state.vmean[i] / sigt
        elseif iangle == 1
            state.vstd[i] = sigt * abs(state.stheta[i])
            SIGT_NOWAVE = 1e-3
            wave_driven = sigt > SIGT_NOWAVE

            if i > 1 && state.fb2[i, l] > 0.0
                dsxy = state.sxysta[i] - state.sxysta[i - 1]
                if state.stheta[i] * dsxy > 0.0; dsxy = 0.0; end
                tbysta_wave_wind = -dsxy / dxf[i - 1] + state.twysta

                vegcv = veg_mode(config.user) >= 1 ? veg_longshore_factor(state, config, i, l, state.h[i]) : 1.0

                if has_current(config.user) && !state.icurrent_solved[l]
                    tbysta_target = if wave_driven
                        vsigt_target = state.vbc_now / sigt
                        gby_target = gby_from_vsigt(state.ctheta[i],
                                                    state.stheta[i],
                                                    vsigt_target)
                        dum3_ref = state.cp[i]^2 / GRAV
                        gby_target * vegcv *
                            state.fb2[i, l] * dum3_ref * state.sigsta[i]^2
                    else
                        state.fb2[i, l] * vegcv * state.vbc_now * abs(state.vbc_now) / GRAV
                    end
                    h_ref = state.h[i]
                    if h_ref > 1e-6
                        state.detady_now = (tbysta_wave_wind - tbysta_target) / h_ref
                        state.icurrent_solved[l] = true
                    end
                end

                tbysta_i = tbysta_wave_wind
                if has_tide(config.user) || has_current(config.user)
                    tbysta_i -= state.h[i] * state.detady_now
                end
                state.tbysta[i] = tbysta_i

                if wave_driven
                    dum3 =state.cp[i]^2 / GRAV
                    gby_raw = tbysta_i / (state.fb2[i, l] * dum3 * state.sigsta[i]^2)
                    if vegcv != 1.0
                        gby_raw /= vegcv
                    end
                    state.gby[i] = gby_raw
                    usigt = state.usta[i]
                    vsigt = longshore_vstgby(state.ctheta[i], usigt,
                                             state.stheta[i], state.gby[i])
                    state.vmean[i] = vsigt * sigt
                    state.vsta[i] = vsigt
                else
                    cf2 =state.fb2[i, l] * vegcv
                    if cf2 > 1e-12 && abs(tbysta_i) > 1e-15
                        state.vmean[i] = sign(tbysta_i) *
                                         sqrt(GRAV * abs(tbysta_i) / cf2)
                    else
                        state.vmean[i] = 0.0
                    end
                    state.gby[i]  = 0.0
                    state.vsta[i] = 0.0
                end
            else
                state.gby[i] = 0.0
                state.tbysta[i] = 0.0
                state.vmean[i] = 0.0
                state.vsta[i] = 0.0
            end

            if iroll == 1
                state.qwy += state.rq[i] * state.stheta[i]
            end
        end

        if iangle == 0 && has_current(config.user)
            state.vmean[i] = state.vbc_now
        end
    end

    if config.user.hydro.longshore_mixing_M > 0.0 && iangle == 1
        mix_longshore_current!(state, config, l)
    end

    if config.user.solver.smoothing && jp1 ≥ 3 && config.user.solver.smoothing_operator !== :fortran_boxcar
        h1s = wave.hrms0
        smooth_field!(view(state.h,      1:jp1), config, h1s)
        smooth_field!(view(state.sigma,  1:jp1), config, h1s)
        smooth_field!(view(state.ustd,   1:jp1), config, h1s)
        smooth_field!(view(state.umean,  1:jp1), config, h1s)
        smooth_field!(view(state.usta,   1:jp1), config, h1s)
        smooth_field!(view(state.dfsta,  1:jp1), config, h1s)
        smooth_field!(view(state.dbsta,  1:jp1), config, h1s)
        if iveg == 3
            smooth_field!(view(state.dvegsta, 1:jp1), config, h1s)
        end
    end

    return state
end
