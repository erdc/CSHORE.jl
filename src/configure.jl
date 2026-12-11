# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

run_simulation!(config::CshoreConfig, out::Output; kw...) =
    run_simulation!(config; outdir = out.outdir, outfile = out.outfile,
                    output_interval_s = out.interval_s, write_composition = out.composition,
                    write_T_profile = out.T_profile, write_transport = out.transport, kw...)

"""
    auto_refine_band(initial, forcing; gamma = 0.78, clear_decay = false) -> (x0, x1)

Fine-grid band from the forcing: from one `transition_length` seaward of the depth where the
largest waves break (`h_b = sqrt(2) * max(hrms) / gamma`, below `min(swl)`) to the profile crest.
`clear_decay = true` keeps the transition ramp two background cells landward of the seaward decay padding.
"""
function auto_refine_band(ic::InitialConditions, f::Forcing; gamma::Float64 = 0.78,
                          clear_decay::Bool = false)
    hb = sqrt(2.0) * maximum(f.hrms) / gamma
    z_break = minimum(f.swl) - hb
    i0 = findfirst(>=(z_break), ic.z)
    x0 = i0 === nothing ? ic.x[1] : ic.x[i0] - ic.transition_length
    if clear_decay
        i_sl = findfirst(>=(maximum(f.swl)), ic.z)
        x_sl = i_sl === nothing ? ic.x[end] : ic.x[i_sl]
        x_decay = ic.x[1] + (x_sl - ic.x[1]) / 4
        x0 = max(x0, x_decay + 2 * ic.dx + ic.transition_length)
    end
    x1 = ic.x[argmax(ic.z)] + ic.refine_margin_landward
    return (max(x0, ic.x[1]), min(x1, ic.x[end]))
end

"""
    elevation_refine_band(initial) -> (x0, x1)

Fine-grid band from the last up-crossing of `refine_z0` before the crest to where the profile first
reaches `refine_z1` (the crest if it never does or `refine_z1` is unset), plus `refine_margin_landward`.
"""
function elevation_refine_band(ic::InitialConditions)
    ic_crest = argmax(ic.z)
    ic.z[ic_crest] >= ic.refine_z0 ||
        throw(ArgumentError("refine_z0 = $(ic.refine_z0) m is above the whole initial profile"))
    i0 = something(findlast(<(ic.refine_z0), view(ic.z, 1:ic_crest)), 0) + 1
    i1 = isfinite(ic.refine_z1) ? findnext(>=(ic.refine_z1), ic.z, i0) : nothing
    xc = i1 === nothing ? ic.x[ic_crest] : ic.x[i1]
    x0 = ic.x[i0]
    x1 = xc + ic.refine_margin_landward
    x1 > x0 || throw(ArgumentError("refine_z1 must lie landward of refine_z0 on the profile"))
    return (max(x0, ic.x[1]), min(x1, ic.x[end]))
end

"""
    fortran_equivalent(u::UserConfig) -> UserConfig
    fortran_equivalent(cfg::CshoreConfig) -> CshoreConfig

The mapping behind `mode = :cshore_f`: the cshore.f branch of every configurable departure
(window-mean field forcing, WSETBC = 0, constant SHIELD, no avalanching, no bed-change clamp or rate
control, no face smoothing, open seaward boundary, boxcar smoothing, half-window step, FORTRAN HWDMIN,
constant γ; `formula = :size_adaptive` becomes `:original`). A setting with no cshore.f branch (thermal,
wave nonlinearity, `Numerics.min_substep_s`, ...) is refused with an `ArgumentError`, as `configure` refuses it.
"""
function fortran_equivalent(u::UserConfig)
    nfractions_of(u) == 1 || throw(ArgumentError(
        "fortran_equivalent: cshore.f transports one grain size; this configuration has " *
        "$(nfractions_of(u)). Use a single grain size for FORTRAN-equivalent runs."))
    f = u.forcing; b = u.bed; h = u.hydro; n = u.numerics
    f2 = _rebuild(f; window_mean = !f.lab_units,
                     wset = f.wset === nothing ? zeros(length(f.time)) : f.wset)
    fm = b.transport.formula === :size_adaptive ? :original : b.transport.formula
    b2 = _rebuild(b; transport = _rebuild(b.transport; formula = fm, size_dependent_shields = false),
                     slopes = _rebuild(b.slopes; underwater = false, tanphi_dry = 0.0),
                     seaward_sediment = :open, friction_regime = false, friction_model = :constant)
    h2 = _rebuild(h; breaking = _rebuild(h.breaking; method = :constant, delay = 0.0), nl_dispersion = false)
    n2 = _rebuild(n; max_dzb_per_step = Inf, dzb_dt_control = false, n_face_flux_smooth = 0)
    s2 = _rebuild(u.solver; swash_hwdmin = :fortran, wave_current_flux = :fortran, fortran_numerics = true,
                            smoothing = true, smoothing_operator = :fortran_boxcar, half_window_cap = true,
                            exner = :fortran_change,
                            seaward_decay_padding = true, implicit_slope = false)
    i2 = _rebuild(u.initial; smooth_bottom = true, segment_inputs = true,
                  dx_fine = isnan(u.initial.dx_fine) ? 0.0 : u.initial.dx_fine)
    v2 = u.vegetation === nothing ? nothing : _rebuild(u.vegetation; root_binding = false)
    r = _rebuild(u; initial = i2, forcing = f2, bed = b2, hydro = h2, numerics = n2, solver = s2, vegetation = v2,
                 mode = :cshore_f)
    _require_cshore_f(r; who = "fortran_equivalent",
                      fix = "fortran_equivalent maps the extended numerics to cshore.f's; these settings have no " *
                            "cshore.f branch: remove them first.")
    return r
end
function fortran_equivalent(cfg::CshoreConfig)
    u = fortran_equivalent(cfg.user)
    (cfg.user.mode === :cshore_f && _same_settings(u, cfg.user)) && return cfg
    return _construct(u)
end

function _same_settings(a, b)
    a === b && return true
    typeof(a) == typeof(b) || return false
    (a isa AbstractArray || a isa Union{Number,Symbol,AbstractString,Nothing,Function} || isempty(fieldnames(typeof(a)))) &&
        return isequal(a, b)
    return all(_same_settings(getfield(a, k), getfield(b, k)) for k in fieldnames(typeof(a)))
end

"""
    CSHORE.MODES = (:cshore_f, :extended)

The values of `mode`: `:cshore_f` (default) reproduces cshore.f and refuses any setting cshore.f does
not have; `:extended` takes the settings as given with the struct defaults.
"""
const MODES = (:cshore_f, :extended)

function _check_mode(mode)
    mode in MODES || throw(ArgumentError(
        "mode must be :cshore_f (default: the run reproduces cshore.f) or :extended (the Julia extensions); got $(repr(mode))"))
    return mode
end

"""
    _noncshoref_requests(u::UserConfig) -> Vector{String}

The settings of `u` that ask for something cshore.f does not have. A field at its struct default or
at the cshore.f value is not a request.
"""
function _noncshoref_requests(u::UserConfig)
    bad = String[]
    req(cond, what) = (cond && push!(bad, what); nothing)
    only_f(name, v, f) = req(!isequal(v, f), "$name = $(repr(v)) (cshore.f: $(repr(f)))")
    either(name, v, dflt, f) = req(!(isequal(v, dflt) || isequal(v, f)), "$name = $(repr(v)) (cshore.f: $(repr(f)))")

    ic = u.initial; b = u.bed; tr = b.transport; sl = b.slopes; h = u.hydro; n = u.numerics; s = u.solver
    ng = length(ic.composition.grain_sizes)
    req(ng > 1, "InitialConditions.composition.grain_sizes ($ng grain sizes; cshore.f transports one)")
    req(ic.dx_fine > 0, "InitialConditions.dx_fine = $(ic.dx_fine) (a fine grid band; cshore.f has a uniform grid)")
    req(ic.refine !== :auto || any(isfinite, (ic.refine_x0, ic.refine_x1, ic.refine_z0, ic.refine_z1)),
        "InitialConditions.refine / refine_x0 / refine_x1 / refine_z0 / refine_z1 (a fine grid band; cshore.f has a uniform grid)")
    only_f("InitialConditions.segment_inputs", ic.segment_inputs, true)

    req(u.thermal !== nothing, "thermal = Thermal(...) (the permafrost model" *
        ((u.thermal !== nothing && u.thermal.snow !== nothing) ? " and its snow cover)" : ")"))
    req(u.aeolian !== nothing, "aeolian = Aeolian(...) (wind-blown transport)")
    req(u.groundwater !== nothing && u.groundwater.model !== nothing,
        "Groundwater.model (the groundwater moisture model; infiltration and ponding are cshore.f's)")
    req(u.forcing.current !== nothing, "Forcing.current (an imposed alongshore current)")
    req(!u.forcing.lab_units && u.forcing.wset !== nothing && any(!iszero, u.forcing.wset),
        "Forcing.wset in field mode (cshore.f sets WSETBC = 0 when ILAB = 0; it reads wset in lab mode only)")
    req(u.forcing.wind !== nothing && u.forcing.wind.windcd !== nothing,
        "WindForcing.windcd (cshore.f's wind drag is always Large & Pond 1981)")

    only_f("TransportOptions.formula", tr.formula, :original)
    req(!(tr.igmild in (:off, :fortran)), "TransportOptions.igmild = $(repr(tr.igmild)) (cshore.f: :off or :fortran)")
    dtr = TransportOptions()
    for k in (:hiding_exposure, :hiding_method, :svr_scale, :svr_wave_scale, :svr_current_scale, :tadapt_multiplier,
              :facDOD, :xbeach_facsl, :swash_transport_unblended)
        only_f("TransportOptions.$k", getfield(tr, k), getfield(dtr, k))
    end
    either("SlopeRelaxationConfig.tanphi_dry", sl.tanphi_dry, SlopeRelaxationConfig().tanphi_dry, 0.0)
    only_f("SlopeRelaxationConfig.min_thaw", sl.min_thaw, SlopeRelaxationConfig().min_thaw)
    req(sl.creep !== nothing, "SlopeRelaxationConfig.creep (hillslope creep / diffusion)")
    req(!(b.seaward_sediment in (nothing, :open)), "Bed.seaward_sediment = $(repr(b.seaward_sediment)) (cshore.f: :open)")
    only_f("Bed.landward_sediment", b.landward_sediment, :closed)
    only_f("Bed.friction_regime", b.friction_regime, false)
    only_f("Bed.friction_model", b.friction_model, :constant)
    only_f("Bed.washload_d", b.washload_d, 0.0)

    only_f("Breaking.method", h.breaking.method, :constant)
    only_f("Breaking.delay", h.breaking.delay, 0.0)
    req(h.nonlinearity !== nothing && h.nonlinearity.enabled, "Hydrodynamics.nonlinearity (wave shape: skewness / asymmetry)")
    req(h.face_reflect !== nothing, "Hydrodynamics.face_reflect (wave reflection at a steep face)")
    only_f("Hydrodynamics.nl_dispersion", h.nl_dispersion, false)
    only_f("Hydrodynamics.alongshore", h.alongshore, false)
    only_f("Hydrodynamics.v_transport", h.v_transport, false)
    only_f("Hydrodynamics.breaking_fraction", h.breaking_fraction, :battjes_janssen)
    only_f("Hydrodynamics.saturation_limit", h.saturation_limit, false)
    only_f("Hydrodynamics.submerged_transmission", h.submerged_transmission, false)
    only_f("Hydrodynamics.breaker_delay_lam", h.breaker_delay_lam, 0.0)
    only_f("Hydrodynamics.longshore_mixing_M", h.longshore_mixing_M, 0.0)

    if u.vegetation !== nothing
        only_f("Vegetation.root_binding", u.vegetation.root_binding, false)
        only_f("Vegetation.dynamics", u.vegetation.dynamics, false)
        req(u.vegetation.cover !== nothing, "Vegetation.cover (the aeolian surface-cover model)")
        req(veg_mode(u) == 3 && !(h.dissipation in 1:3),
            "Hydrodynamics.dissipation = $(h.dissipation) with vegetation mode 3 (cshore.f takes IDISS = 1, 2 or 3 " *
            "with IVEG = 3 and reads no wave records with any other value)")
    end
    req(u.structures !== nothing && u.structures.porous !== nothing && !isempty(u.structures.porous.ztop),
        "PorousInput.ztop (a permeable layer with its own top; cshore.f's layer reaches the bed)")

    either("Numerics.max_dzb_per_step", n.max_dzb_per_step, Numerics().max_dzb_per_step, Inf)
    only_f("Numerics.n_face_flux_smooth", n.n_face_flux_smooth, 0)
    only_f("Numerics.face_flux_smoothing_length", n.face_flux_smoothing_length, 0.0)
    only_f("Numerics.min_substep_s", n.min_substep_s, 0.0)
    only_f("Numerics.max_substep_s", n.max_substep_s, Inf)
    only_f("Numerics.calm_window_hrms", n.calm_window_hrms, 0.0)
    either("Solver.exner", s.exner, :finite_volume, :fortran_change)
    either("Solver.smoothing_operator", s.smoothing_operator, :tridiagonal, :fortran_boxcar)
    only_f("Solver.smoothing", s.smoothing, true)
    only_f("Solver.half_window_cap", s.half_window_cap, true)
    only_f("Solver.fv_landward_tail", s.fv_landward_tail, false)
    only_f("Solver.seaward_decay_padding", s.seaward_decay_padding, true)
    only_f("Solver.wave_current_flux", s.wave_current_flux, :fortran)
    only_f("Solver.swash_hwdmin", s.swash_hwdmin, :fortran)
    only_f("Solver.swash_start_gap", s.swash_start_gap, 0)
    ds = Solver()
    for k in (:eps1, :eps2, :maxite, :min_depth_wcint, :sismax, :roller_beta)
        only_f("Solver.$k", getfield(s, k), getfield(ds, k))
    end
    return bad
end

function _require_cshore_f(u::UserConfig; extra::Vector{String} = String[], covered::Vector{String} = String[],
                           file::Bool = false, who::AbstractString = "configure", fix::AbstractString = "")
    bad = vcat(extra, [b for b in _noncshoref_requests(u) if !any(c -> startswith(b, c * " ="), covered)])
    isempty(bad) && return nothing
    add = file ? "add the root key `mode = \"extended\"` at the top of the file (before the first [section])" :
                 "pass `mode = :extended`"
    throw(ArgumentError(
        "$who: the default mode (`mode = $(file ? "\"cshore_f\"" : ":cshore_f")`) reproduces cshore.f, which does not have:\n  " *
        join(bad, "\n  ") * "\n" *
        (isempty(fix) ? "To run the extended Julia model (these settings as given, and the extended defaults), " * add * "." : fix)))
end

"""
    _build_mode(u::UserConfig, mode; post = identity, extra, file, who) -> CshoreConfig

Build `u` in `mode`: `:extended` as given; `:cshore_f` refuses what cshore.f does not have, then builds
what `fortran_equivalent` gives. `post` edits the cshore.f settings before the final build.
"""
function _build_mode(u::UserConfig, mode::Symbol; post = identity, extra::Vector{String} = String[],
                     covered::Vector{String} = String[], file::Bool = false, who::AbstractString = "configure")
    _check_mode(mode)
    if mode === :extended
        ue = _rebuild(u; mode = :extended)
        _check_one_porosity(ue)
        return _construct(ue)
    end
    _require_cshore_f(u; extra, covered, file, who)
    return _construct(post(fortran_equivalent(_construct(u; zero_friction_ok = true).user)))
end

nfractions_of(u::UserConfig) = max(1, length(u.initial.composition.grain_sizes))

function _floor_points(hx, hz, who)
    hz isa Vector{Float64} || throw(ArgumentError("$who: hardbottom_x needs hardbottom_z as a vector at those points"))
    length(hx) == length(hz) || throw(DimensionMismatch("$who: hardbottom_x and hardbottom_z must match"))
    length(hx) >= 1 || throw(ArgumentError("$who: hardbottom_x is empty"))
    issorted(hx) || throw(ArgumentError("$who: hardbottom_x must be ascending"))
    all(isfinite, hz) || throw(ArgumentError("$who: hardbottom_z on its own points (hardbottom_x) must be finite"))
    return (hx, hz)
end

function _pack_floor_points(pts)
    all(isnothing, pts) && return (xfloor = zeros(0, 0), zfloor = zeros(0, 0), nfloor = Int[])
    any(isnothing, pts) && throw(ArgumentError(
        "give every line's hard bottom on its own points (hardbottom_x), or none's"))
    n = [length(p[1]) for p in pts]; m = maximum(n)
    X = zeros(m, length(pts)); Z = zeros(m, length(pts))
    for (l, p) in enumerate(pts)
        X[1:n[l], l] = p[1]; Z[1:n[l], l] = p[2]
        n[l] < m && (X[n[l]+1:end, l] .= p[1][end]; Z[n[l]+1:end, l] .= p[2][end])
    end
    return (xfloor = X, zfloor = Z, nfloor = n)
end

function _multiline_bathy(u::UserConfig, x, z, fb1, zh1, porous, fp1)
    ic = u.initial; L = ic.lines; nl = length(L)
    nl >= 2 || throw(ArgumentError("InitialConditions.lines needs at least two lines (got $nl)"))
    (L[1].x == x && L[1].z == z) || throw(ArgumentError(
        "InitialConditions.lines[1] must be the profile given as InitialConditions.x / z"))
    ic.dx_fine > 0 && throw(ArgumentError("multi-line runs need a uniform grid (dx_fine = 0)"))
    nfractions_of(u) == 1 || throw(ArgumentError("multi-line runs support one grain size"))
    for (what, on) in (("the thermal model", u.thermal !== nothing), ("aeolian transport", u.aeolian !== nothing),
                       ("vegetation (IVEG >= 1)", u.vegetation !== nothing),
                       ("ponding or infiltration (IPOND = 1, INFILT = 1)", u.groundwater !== nothing),
                       ("dike erosion (IPROFL = 2)", u.structures !== nothing && u.structures.dike !== nothing),
                       ("an erodible clay bottom (ICLAY = 1)", u.bed.clay !== nothing),
                       ("wave transmission (IWTRAN = 1)", u.hydro.transmission),
                       ("a landward wall (IVWALL)", u.structures !== nothing && u.structures.wall),
                       ("wire mesh (ISEDAV = 2)", u.structures !== nothing && u.structures.wire_mesh !== nothing),
                       ("stone on sand (IPERM = 1 with ISEDAV = 0)", u.structures !== nothing && u.structures.stone_on_sand),
                       ("tide (ITIDE = 1)", u.forcing.tide !== nothing), ("an imposed current", u.forcing.current !== nothing))
        on && throw(ArgumentError("multi-line runs (ILINE > 1) do not support $what; " *
                                  "they cover the core wave, swash and transport model only"))
    end
    nb = [length(Li.x) for Li in L]; nbm = maximum(nb)
    xb = zeros(nbm, nl); zb = zeros(nbm, nl); fb = zeros(nbm, nl)
    any_hb = !isempty(zh1) || any(Li.hardbottom_z !== nothing for Li in L) || porous !== nothing
    zh = zeros(any_hb ? nbm : 0, any_hb ? nl : 0)
    fpts = Any[fp1; fill(nothing, nl - 1)]
    for (l, Li) in enumerate(L)
        n = nb[l]
        length(Li.z) == n || throw(DimensionMismatch("lines[$l]: x and z must match"))
        Li.x[1] == 0.0 || throw(ArgumentError("lines[$l]: x must start at 0 (the seaward boundary)"))
        xb[1:n, l] = Li.x; zb[1:n, l] = Li.z
        if l == 1
            fb[1:n, l] = view(fb1, 1:n, 1)
        else
            f = Li.friction === nothing ? u.bed.friction : Li.friction
            f isa Real ? (fb[1:n, l] .= f) :
                (length(f) == n || throw(DimensionMismatch("lines[$l]: friction vector must match x"));
                 fb[1:n, l] = f)
        end
        if any_hb
            h = l == 1 ? (isempty(zh1) ? nothing : view(zh1, 1:n, 1)) : Li.hardbottom_z
            if l > 1 && Li.hardbottom_x !== nothing
                fpts[l] = _floor_points(Li.hardbottom_x, Li.hardbottom_z, "lines[$l]")
                h = [segment_interp(Li.hardbottom_x, Li.hardbottom_z, xi) for xi in Li.x]
            end
            if l > 1 && h === nothing && ic.hardbottom_z isa Float64
                h = [min(ic.hardbottom_z, zi) for zi in Li.z]
            end
            if h === nothing && porous !== nothing
                np_p = porous.npinp[l]
                xp = view(porous.xpinp, 1:np_p, l); zp = view(porous.zpinp, 1:np_p, l)
                h = [interp1(xp, zp, xi) for xi in Li.x]
                (l > 1 && fp1 !== nothing) && (fpts[l] = (collect(xp), collect(zp)))
            end
            h === nothing && throw(ArgumentError("lines[$l] has no hardbottom_z but another line does: give every line a floor, or none"))
            length(h) == n || throw(DimensionMismatch("lines[$l]: hardbottom_z must match x"))
            zh[1:n, l] = h
        end
        n < nbm && (xb[n+1:end, l] .= xb[n, l]; zb[n+1:end, l] .= zb[n, l]; fb[n+1:end, l] .= fb[n, l];
                    any_hb && (zh[n+1:end, l] .= zh[n, l]))
    end
    y = [Li.y for Li in L]
    return BathyInput(; xbinp = xb, zbinp = zb, fbinp = fb, zhinp = zh, nbinp = nb,
                        xs = zeros(nl), yline = y, dyline = diff(y), agline = [Li.angle for Li in L],
                        _pack_floor_points(any_hb ? fpts : fill(nothing, nl))...)
end

"""
    _check_choices(u::UserConfig)

Every option given as a `Symbol` names one of its choices (`ArgumentError` otherwise, listing them), and
`Solver.swash_hwdmin` is `nothing`, `:fortran` or a depth > 0 m.
"""
function _check_choices(u::UserConfig)
    s = u.solver; h = u.hydro; tr = u.bed.transport
    for (name, v, ok) in (("Solver.smoothing_operator", s.smoothing_operator, (:tridiagonal, :fortran_boxcar)),
                          ("Solver.wave_current_flux", s.wave_current_flux, (:fortran, :undertow)),
                          ("Solver.exner", s.exner, (:finite_volume, :fortran_change)),
                          ("Hydrodynamics.breaker_delay_mode", h.breaker_delay_mode, (:onset, :full)),
                          ("Hydrodynamics.breaking_fraction", h.breaking_fraction, (:battjes_janssen, :baldock)),
                          ("InitialConditions.refine", u.initial.refine, (:auto, :manual, :elevation)),
                          ("TransportOptions.formula", tr.formula, (:original, :size_adaptive, :soulsby_vanrijn)),
                          ("TransportOptions.hiding_method", tr.hiding_method, (:egiazaroff, :wilcock_crowe)),
                          ("TransportOptions.igmild", tr.igmild, (:off, :fortran, :on)),
                          ("Bed.friction_model", u.bed.friction_model, (:constant, :swart)),
                          ("Bed.landward_sediment", u.bed.landward_sediment, (:closed, :open)),
                          ("Numerics.mass_budget_check", u.numerics.mass_budget_check, (:error, :warn, :off)))
        v in ok || throw(ArgumentError("$name must be $(join(repr.(ok), ", ", " or ")), got $(repr(v))"))
    end
    hw = s.swash_hwdmin
    (hw === nothing || hw === :fortran || (hw isa Float64 && isfinite(hw) && hw > 0)) || throw(ArgumentError(
        "Solver.swash_hwdmin must be nothing, :fortran or a depth > 0 m, got $(repr(hw))"))
    return nothing
end

"""
    _check_friction(b, morph)

Bed friction is finite and >= 0 everywhere, and > 0 on a movable bed (sediment transport divides by it).
`morph = false` for a cshore.f-numerics run: cshore.f accepts zero friction on a movable bed, where the
transport thresholds become infinite and no sediment moves.
"""
function _check_friction(b::BathyInput, morph::Bool)
    for l in 1:length(b.nbinp), i in 1:b.nbinp[l]
        v = b.fbinp[i, l]
        (isfinite(v) && (morph ? v > 0 : v >= 0)) || throw(ArgumentError(
            "Bed.friction must be finite and $(morph ? "> 0 on a movable bed" : ">= 0") (got $v at x = " *
            "$(b.xbinp[i, l]) m$(length(b.nbinp) > 1 ? " on line $l" : ""))"))
    end
    return nothing
end

function _check_porous_separate(p::PorousInput)
    for l in 1:size(p.zpinp, 2), i in 1:p.npinp[l]
        isfinite(p.zpinp[i, l]) || throw(ArgumentError(
            "PorousInput.zpinp must be finite (point $i): give zpinp = ztop (or the bed) where there is no layer"))
    end
    if !isempty(p.ztop)
        size(p.ztop) == size(p.zpinp) || throw(DimensionMismatch("PorousInput.ztop must match zpinp in size"))
        any(isnan, p.ztop) && throw(ArgumentError("PorousInput.ztop has NaN"))
        isfinite(p.cstabn) && throw(ArgumentError(
            "PorousInput.cstabn (cshore.f stone transport of a gravel bed that is itself the porous layer) " *
            "cannot be combined with PorousInput.ztop (a stone layer on another bed)"))
    end
    return nothing
end

function _reject_nan_floor(b::BathyInput)
    isempty(b.zhinp) && return nothing
    for l in 1:size(b.zhinp, 2), i in 1:b.nbinp[l]
        isnan(b.zhinp[i, l]) && throw(ArgumentError(
            "the erosion floor (hardbottom_z, or the porous_z / PorousInput bottom it defaults to) is NaN at input point $i" *
            (size(b.zhinp, 2) > 1 ? " of line $l" : "") * " (x = $(b.xbinp[i, l])): give -Inf for \"no floor at this point\""))
    end
    return nothing
end

function _reject_inf_porous_floor(b::BathyInput, u::UserConfig)
    (isempty(b.zhinp) || !has_porous(u) || porous_separate(u)) && return nothing
    for l in 1:size(b.zhinp, 2), i in 1:b.nbinp[l]
        b.zhinp[i, l] == -Inf && throw(ArgumentError(
            "the erosion floor is -Inf at input point $i" * (size(b.zhinp, 2) > 1 ? " of line $l" : "") *
            " (x = $(b.xbinp[i, l])), but in this mode (FORTRAN mode, stone_on_sand, wire_mesh or clay) the floor " *
            "is also the bottom of the permeable layer (cshore.f ZP; layer thickness = bed - floor), so -Inf is an " *
            "infinitely thick layer: give the floor = the bed (zp = z) where there is no layer, " *
            "e.g. hardbottom_z = porous_z from nbs_gravel_revetment"))
    end
    return nothing
end

function _reject_removed_bookkeeping(u::UserConfig)
    _reject_veg_dynamics(u)
    (u.groundwater !== nothing && u.groundwater.iqydy !== nothing) && throw(ArgumentError(
        "`Groundwater.iqydy` moved (2026-11-02) to `Bed.alongshore_gradient` (cshore.f IQYDY, multi-line runs)."))
    (u.structures !== nothing && u.structures.crest_width !== nothing) && throw(ArgumentError(
        "`Structures.crest_width` was renamed (2026-11-06) to `Structures.runup_wire_height` (cshore.f RWH, " *
        "default 0.02 m): it is the runup wire height above the bed, not a width, and only enters the runup statistics."))
    return nothing
end

"""Copy a `@kwdef` struct with some fields replaced."""
function _rebuild(x::T; kw...) where {T}
    cur = (; (k => getfield(x, k) for k in fieldnames(T))...)
    return T(; merge(cur, (; kw...))...)
end

function _with(cfg::CshoreConfig; kw...)
    for k in keys(kw)
        k in fieldnames(CshoreConfig) || throw(ArgumentError("_with: CshoreConfig has no field $k"))
    end
    d = Dict{Symbol,Any}(f => getfield(cfg, f) for f in fieldnames(CshoreConfig))
    for (k, v) in kw; d[k] = v; end
    return CshoreConfig(; d...)
end


"""
    configure(; initial, forcing, bed, hydro, thermal, vegetation, aeolian,
                groundwater, structures, numerics, solver, mode = :cshore_f) -> CshoreConfig

Build a run from the category structs. `initial`, `forcing` and `bed` are required; every other
category is off when absent. `mode = :cshore_f` (default) reproduces cshore.f and throws an
`ArgumentError` naming any setting cshore.f does not have; `mode = :extended` takes the settings as
given with the struct defaults.
"""
function configure(; initial::InitialConditions, forcing::Forcing,
                     bed::Union{Nothing,Bed} = nothing,
                     hydro::Hydrodynamics = Hydrodynamics(),
                     thermal::Union{Nothing,Thermal} = nothing,
                     vegetation::Union{Nothing,Vegetation} = nothing,
                     aeolian::Union{Nothing,Aeolian} = nothing,
                     groundwater::Union{Nothing,Groundwater} = nothing,
                     structures::Union{Nothing,Structures} = nothing,
                     solver::Solver = Solver(),
                     numerics::Numerics = Numerics(),
                     mode::Symbol = :cshore_f)
    _check_mode(mode)
    bed === nothing && throw(ArgumentError(
        "configure: `bed = Bed(friction = ...)` is required -- friction changes every " *
        "result and has no defensible default. Recipes: examples/julia/setups.jl"))
    (bed.morphodynamic === true && bed.sediment === nothing) && throw(ArgumentError(
        "configure: Bed(morphodynamic = true) needs a SedimentConfig"))
    morph = bed.morphodynamic === nothing ? bed.sediment !== nothing : bed.morphodynamic
    thermal !== nothing && forcing.thermal === nothing && throw(ArgumentError(
        "configure: Thermal is on but Forcing.thermal (T_air, T_water) is missing -- " *
        "the run would be driven at 0 °C"))
    aeolian !== nothing && forcing.wind === nothing && throw(ArgumentError(
        "configure: Aeolian is on but Forcing.wind is missing"))
    (structures !== nothing && structures.dike !== nothing && !morph) && throw(ArgumentError(
        "configure: a dike (erosion mode) needs Bed.sediment"))
    (aeolian === nothing && forcing.wind !== nothing && !morph) &&
        @info "configure: Forcing.wind on a fixed bed with no Aeolian drives only the surface wind stress (setup and currents)" maxlog=1
    aeolian_res = aeolian
    if aeolian !== nothing && vegetation !== nothing && vegetation.cover !== nothing
        k = aeolian.kernel
        (k.vegetation isa ContourVegetation && isnan(k.vegetation.z_contour)) || throw(ArgumentError(
            "configure: vegetation cover given twice -- in Vegetation.cover and in " *
            "Aeolian.kernel.vegetation; state it once, in Vegetation"))
        kernel = AeolianConfig(; (f => (f === :vegetation ? vegetation.cover : getfield(k, f))
                                  for f in fieldnames(AeolianConfig))...)
        aeolian_res = Aeolian(kernel = kernel, windshear = aeolian.windshear,
                              wave_coupling = aeolian.wave_coupling, threshold_extras = aeolian.threshold_extras)
    end
    return _build_mode(UserConfig(; initial, forcing, bed, hydro, thermal, vegetation, solver, aeolian = aeolian_res,
                                    groundwater, structures, numerics), mode)
end

"""
    _construct(u::UserConfig) -> CshoreConfig

Build the internal structs (grid, bathymetry, boundary series, thermal BC, interpolated vegetation,
swash crest) from the categories. The only place a `CshoreConfig` is assembled from user input.
"""
function _construct(u::UserConfig; zero_friction_ok::Bool = u.solver.fortran_numerics)
    ic = u.initial; f = u.forcing; bed = u.bed; h = u.hydro; nm = u.numerics
    st = u.structures === nothing ? Structures() : u.structures
    gw = u.groundwater === nothing ? Groundwater() : u.groundwater
    comp = ic.composition; tr = bed.transport
    morph = is_morphodynamic(u)
    _check_forcing(u)
    h.breaking.method in (:constant, :ruessink2003, :steepness_sr) || throw(ArgumentError(
        "Breaking.method must be :constant, :ruessink2003 or :steepness_sr, got $(repr(h.breaking.method))"))
    _check_choices(u)
    nt = length(f.time)
    x = ic.x; z = ic.z; np = length(x)
    np == length(z) || throw(DimensionMismatch("InitialConditions: x and z must match"))

    porous = st.porous
    if porous === nothing && ic.porous_z !== nothing
        length(ic.porous_z) == np || throw(DimensionMismatch("porous_z must match length of x"))
        porous = PorousInput(x, ic.porous_z; porosity = comp.porosity, stone_diameter = st.stone_diameter)
    end

    hardbottom_z = ic.hardbottom_z isa Float64 ? [min(ic.hardbottom_z, zb) for zb in z] : ic.hardbottom_z
    floor_pts = nothing
    if ic.hardbottom_x !== nothing
        floor_pts = _floor_points(ic.hardbottom_x, ic.hardbottom_z, "InitialConditions")
        hardbottom_z = [segment_interp(ic.hardbottom_x, ic.hardbottom_z, xi) for xi in x]
    end
    por_is_floor = porous !== nothing && !porous_separate(u)
    porous_separate(u) && _check_porous_separate(porous)
    th = thermal_config(u)

    sediment = bed.sediment === nothing ? SedimentConfig(wf = 0.026) : bed.sediment
    if isempty(comp.grain_sizes)
        comp = _rebuild(comp; grain_sizes = [sediment.d50], fractions = [1.0])
        ic = _rebuild(ic; composition = comp)
        u = _rebuild(u; initial = ic)
    end
    _reject_removed_bookkeeping(u)
    mf = multifraction(u)
    validate(mf)
    seaward = bed.seaward_sediment === nothing ? :open : bed.seaward_sediment
    seaward in (:open, :closed, :outflow) || throw(ArgumentError("seaward_sediment must be :open, :closed or :outflow, got $(seaward)"))
    if morph && th === nothing && hardbottom_z === nothing && !por_is_floor && !ic.allow_unbounded
        throw(ArgumentError(
            "a morphodynamic run needs an erosion bound: pass hardbottom_z (a level, or a per-node vector) " *
            "or Thermal(...). Without one the bed is unbounded below -- measured at " *
            "-41,000 m3/m in one year. Pass allow_unbounded = true to accept that explicitly." *
            (porous === nothing ? "" : " A Structures.porous layer is permeable only, not an erosion floor " *
                                      "(nbs_gravel_revetment returns a floor to pass as hardbottom_z).")))
    end
    fbinp = bed.friction isa Float64 ? fill(bed.friction, np, 1) :
            (length(bed.friction) == np || throw(DimensionMismatch("friction vector must match length of x ($np)"));
             reshape(copy(bed.friction), np, 1))
    effective_hb = hardbottom_z
    if effective_hb === nothing && por_is_floor
        xp = view(porous.xpinp, :, 1); zp = view(porous.zpinp, :, 1)
        effective_hb = [interp1(xp, zp, x[i]) for i in 1:np]
        u.solver.fortran_numerics && (floor_pts = (collect(view(xp, 1:porous.npinp[1])), collect(view(zp, 1:porous.npinp[1]))))
    end
    zhinp = effective_hb === nothing ? zeros(0, 0) :
            (length(effective_hb) == np || throw(DimensionMismatch("hardbottom_z must match length of x ($np)"));
             reshape(copy(effective_hb), np, 1))
    bathy = if isempty(ic.lines)
        BathyInput(; xbinp = reshape(copy(x), np, 1), zbinp = reshape(copy(z), np, 1), fbinp, zhinp,
                     nbinp = [np], xs = [x[1]], yline = Float64[], dyline = Float64[], agline = zeros(1),
                     _pack_floor_points(isempty(zhinp) ? [nothing] : [floor_pts])...)
    else
        _multiline_bathy(u, x, z, fbinp, zhinp, por_is_floor ? porous : nothing, floor_pts)
    end
    _reject_nan_floor(bathy)
    _check_friction(bathy, morph && !zero_friction_ok)
    _reject_inf_porous_floor(bathy, u)
    w = f.wind
    w === nothing || _check_wind_forcing(w, f.time)
    dirs(v) = u.mode === :cshore_f ? collect(v) : _unwrap_deg(v)
    if w !== nothing && (length(w.time) != nt || any(w.time .!= f.time))
        wa = dirs(w.wangle)
        w = WindForcing(time = copy(f.time), w10 = [interp1(w.time, w.w10, ti) for ti in f.time],
                        wangle = [interp1(w.time, wa, ti) for ti in f.time],
                        windcd = w.windcd === nothing ? nothing : [interp1(w.time, w.windcd, ti) for ti in f.time])
    end
    wmean(v) = (f.window_mean && !f.lab_units) ?
               [i < nt ? 0.5 * (v[i] + v[i + 1]) : v[i] for i in 1:nt] : v
    bc = BoundaryTimeSeries(; timebc = f.time, tpbc = wmean(f.tp), hrmsbc = wmean(f.hrms),
                              wsetbc = f.wset === nothing ? zeros(nt) : wmean(f.wset), swlbc = wmean(f.swl),
                              wangbc = f.wang === nothing ? zeros(nt) : wmean(f.wang),
                              w10 = w === nothing ? Float64[] : wmean(collect(w.w10)),
                              wangle = w === nothing ? Float64[] : wmean(dirs(w.wangle)),
                              windcd = (w === nothing || w.windcd === nothing) ? Float64[] : collect(w.windcd))
    icg = ic
    if isnan(ic.dx_fine)
        want = DEFAULT_FACE_BAND[] && morph && isempty(ic.lines) && ic.dx > 0.1 + 1e-9 && !ic.smooth_bottom &&
               u.solver.exner !== :fortran_change && u.solver.smoothing_operator !== :fortran_boxcar
        placed = ic.refine !== :auto
        (placed && !want) && throw(ArgumentError(
            "InitialConditions(refine = $(repr(ic.refine))) places a fine band, but dx_fine is not given and this run " *
            "has no automatic face band: give the band's spacing, InitialConditions(dx_fine = ...)"))
        d = InitialConditions(x = Float64[], z = Float64[], dx = ic.dx)
        icg = !want ? _rebuild(ic; dx_fine = 0.0) :
              placed ? _rebuild(ic; dx_fine = 0.1) :
              _rebuild(ic; dx_fine = 0.1,
                       refine_margin_landward = ic.refine_margin_landward == d.refine_margin_landward ? 5.0 :
                                                ic.refine_margin_landward,
                       transition_length = ic.transition_length == d.transition_length ? 5.0 * ic.dx :
                                           ic.transition_length)
    end
    rx0, rx1 = icg.refine_x0, icg.refine_x1
    if icg.dx_fine > 0 && icg.refine === :elevation
        isfinite(icg.refine_z0) ||
            throw(ArgumentError("refine = :elevation needs refine_z0 (refine_z1 defaults to the crest)"))
        rx0, rx1 = elevation_refine_band(icg)
    elseif icg.dx_fine > 0 && icg.refine === :auto
        rx0, rx1 = auto_refine_band(icg, f; gamma = h.breaking.gamma,
                                    clear_decay = u.solver.seaward_decay_padding)
    elseif icg.dx_fine > 0 && icg.refine === :manual && !(isfinite(rx0) && isfinite(rx1))
        throw(ArgumentError("refine = :manual needs refine_x0 and refine_x1"))
    end
    (isfinite(ic.dx) && ic.dx > 0) || throw(ArgumentError(
        "InitialConditions.dx, the grid spacing, must be finite and > 0 m, got $(ic.dx)"))
    nn_fine = icg.dx_fine > 0.0 ? ceil(Int, (x[end] - x[1]) / icg.dx_fine) + 100 : 0
    np_all = isempty(ic.lines) ? np : maximum(length(L.x) for L in ic.lines)
    grid = GridConfig(; dx = ic.dx, nn = max(20000, 2np_all + 100, nn_fine), nl = max(1, length(ic.lines)),
                        dx_fine = icg.dx_fine, refine_x0 = rx0, refine_x1 = rx1,
                        transition_length = icg.transition_length)
    nodes = _grid_nodes(grid, ic)
    for v in (isempty(ic.lines) ? [x] : [L.x for L in ic.lines])
        n = length(generate_grid_nodes(grid, v[1], v[end]))
        n >= 3 || throw(ArgumentError(
            "the grid has $n node$(n == 1 ? "" : "s"): dx = $(ic.dx) m is too coarse for the $(v[end] - v[1]) m profile " *
            "(at least 3 nodes are needed)"))
    end
    if nodes > grid.nn
        u.mode === :cshore_f && throw(ArgumentError(
            "the grid has $nodes nodes, more than the $(grid.nn) the default mode allocates (cshore.f's arrays have a " *
            "fixed size): use a larger dx, or mode = :extended"))
        grid = _rebuild(grid; nn = nodes + 100)
    end

    enforced = ic.hardbottom_active === nothing ? (hardbottom_z !== nothing || (porous !== nothing && !isempty(zhinp))) :
               ic.hardbottom_active

    tbc = thermal_bc(u)
    if th !== nothing
        tbc === nothing && throw(ArgumentError("Thermal is on but Forcing.thermal (T_air, T_water) is missing"))
    end

    vegetation = veg_drag(u)
    if vegetation !== nothing && vegetation.source !== nothing
        node = (:vegn, :vegb, :vegd, :vegh, :vegrd, :vegrh, :vegfb, :rowidx_vegn, :rowidx_vegb, :rowidx_vegd, :source)
        vegetation = _rebuild(vegetation.source; (k => getfield(vegetation, k) for k in fieldnames(VegetationInput) if k ∉ node)...)
    end
    veg_cfg = vegetation
    if vegetation !== nothing && size(vegetation.vegn, 1) > 0
        for (k, a) in ((:vegn, vegetation.vegn), (:vegb, vegetation.vegb), (:vegd, vegetation.vegd), (:vegh, vegetation.vegh))
            size(a, 1) >= length(x) || throw(ArgumentError(
                "VegetationInput.$k has $(size(a, 1)) rows but the profile has $(length(x)) points: give one value per " *
                "bathymetry point" * (k === :vegh ? " (vegh is the canopy height above the bed, normally equal to vegd)" : "")))
        end
        nn_grid = grid.nn; veg_xnodes = generate_grid_nodes(grid, x[1], x[end]); nnodes = length(veg_xnodes)
        vn = zeros(nn_grid, 1); vb = zeros(nn_grid, 1); vd = zeros(nn_grid, 1); vh = zeros(nn_grid, 1)
        vrd = zeros(nn_grid, 1); vrh = zeros(nn_grid, 1); vfb = zeros(nn_grid, 1)
        ip = ic.segment_inputs ? segment_value : interp1
        for j in 1:nnodes
            xj = veg_xnodes[j]
            vn[j, 1] = ip(x, view(vegetation.vegn, 1:length(x), 1), xj)
            vb[j, 1] = ip(x, view(vegetation.vegb, 1:length(x), 1), xj)
            vd[j, 1] = ip(x, view(vegetation.vegd, 1:length(x), 1), xj)
            vh[j, 1] = ip(x, view(vegetation.vegh, 1:length(x), 1), xj)
            size(vegetation.vegrd, 1) > 0 && (vrd[j, 1] = ip(x, view(vegetation.vegrd, 1:length(x), 1), xj))
            if size(vegetation.vegrh, 1) > 0
                vrh[j, 1] = ip(x, view(vegetation.vegrh, 1:length(x), 1), xj)
            elseif size(vegetation.vegrd, 1) > 0
                vrh[j, 1] = vrd[j, 1]
            end
            fb2_j = bed.friction isa Float64 ? bed.friction : ip(x, bed.friction, xj)
            vfb[j, 1] = vegetation.vegcd * vn[j, 1] * vb[j, 1] / max(fb2_j, 1e-12)
        end
        rvn = zeros(0, 0); rvb = zeros(0, 0); rvd = zeros(0, 0)
        if u.solver.fortran_numerics && veg_mode(u) == 3
            rvn = zeros(nn_grid, 1); rvb = zeros(nn_grid, 1); rvd = zeros(nn_grid, 1)
            for j in 1:min(length(x) - 1, nn_grid)
                rvn[j, 1] = vegetation.vegn[j, 1]; rvb[j, 1] = vegetation.vegb[j, 1]; rvd[j, 1] = vegetation.vegd[j, 1]
            end
        end
        veg_cfg = VegetationInput(; vegcd = vegetation.vegcd, vegcdm = vegetation.vegcdm,
                                    rowidx_vegn = rvn, rowidx_vegb = rvb, rowidx_vegd = rvd,
                                    vegn = vn, vegb = vb, vegd = vd, vegh = vh, vegrd = vrd, vegrh = vrh, vegfb = vfb,
                                    freqmin = vegetation.freqmin, freqmax = vegetation.freqmax, freqnum = vegetation.freqnum,
                                    spec_omega = vegetation.spec_omega, spec_se = vegetation.spec_se, spec_k = vegetation.spec_k,
                                    uproot = vegetation.uproot, source = vegetation)
    end
    aeo_res = u.aeolian; cover_res = u.vegetation === nothing ? nothing : u.vegetation.cover
    if u.aeolian !== nothing
        xn = generate_grid_nodes(grid, x[1], x[end])
        _check_aeolian_kernel(u.aeolian.kernel, comp.grain_sizes)
        coincide = length(xn) == np && all(abs(xn[i] - x[i]) <= 1e-9 * max(1.0, abs(x[i])) for i in 1:np)
        cov = u.aeolian.kernel.vegetation
        src = _cover_input(cov)
        cov_new = coincide ? _cover_checked(src, np, src !== cov) : _cover_on_grid(src, x, xn)
        if cov_new !== cov
            k = u.aeolian.kernel
            aeo_res = Aeolian(kernel = AeolianConfig(; (f => (f === :vegetation ? cov_new : getfield(k, f)) for f in fieldnames(AeolianConfig))...),
                              windshear = u.aeolian.windshear, wave_coupling = u.aeolian.wave_coupling,
                              threshold_extras = u.aeolian.threshold_extras)
            cover_res === cov && (cover_res = cov_new)
        end
    end
    th_res = u.thermal
    if th_res !== nothing
        0.0 <= th_res.moisture <= 1.0 || throw(ArgumentError("Thermal.moisture is a fraction in [0, 1] (got $(th_res.moisture))"))
        (th_res.k_frozen > 0 && th_res.k_thawed > 0 && th_res.C_frozen > 0 && th_res.C_thawed > 0 && th_res.L >= 0) ||
            throw(ArgumentError("Thermal: k_frozen, k_thawed, C_frozen and C_thawed must be > 0 and L >= 0"))
    end
    if th_res !== nothing && !(isempty(th_res.R_insulation) && isempty(th_res.Q_thermosyphon))
        xn = generate_grid_nodes(grid, x[1], x[end])
        R = _thermal_on_grid(th_res.R_insulation, x, xn, "R_insulation")
        Q = _thermal_on_grid(th_res.Q_thermosyphon, x, xn, "Q_thermosyphon")
        (R !== th_res.R_insulation || Q !== th_res.Q_thermosyphon) &&
            (th_res = _rebuild(th_res; R_insulation = R, Q_thermosyphon = Q))
    end
    swash_cfg = isnan(st.crest_height) ? SwashConfig(rwh = st.runup_wire_height) :
                SwashConfig(rcrest = [st.crest_height], rwh = st.runup_wire_height)

    ic_res = InitialConditions(; (k => getfield(ic, k) for k in fieldnames(InitialConditions) if k !== :hardbottom_active)...,
                                 hardbottom_active = enforced)
    f_res = Forcing(; (k => getfield(f, k) for k in fieldnames(Forcing) if k ∉ (:wang, :wset))...,
                      wang = f.wang === nothing ? bc.wangbc : f.wang, wset = f.wset)
    bed_res = Bed(; (k => getfield(bed, k) for k in fieldnames(Bed) if k ∉ (:seaward_sediment, :morphodynamic))...,
                    seaward_sediment = seaward, morphodynamic = morph)
    veg_res = u.vegetation === nothing ? nothing :
              Vegetation(drag = veg_cfg, mode = u.vegetation.mode, dynamics = u.vegetation.dynamics, cover = cover_res,
                         root_binding = u.vegetation.root_binding)
    u_res = UserConfig(; initial = ic_res, forcing = f_res, bed = bed_res, hydro = h, thermal = th_res, solver = u.solver,
                         vegetation = veg_res, aeolian = aeo_res, groundwater = u.groundwater,
                         structures = u.structures, numerics = nm, mode = u.mode)

    return CshoreConfig(; grid, boundary = bc, bathymetry = bathy, swash = swash_cfg, user = u_res)
end

function _grid_nodes(grid::GridConfig, ic::InitialConditions)
    (isfinite(grid.dx) && grid.dx > 0) || return 0
    xs = isempty(ic.lines) ? [ic.x] : [L.x for L in ic.lines]
    return maximum((isempty(v) || !isfinite(v[1]) || !isfinite(v[end])) ? 0 :
                   length(generate_grid_nodes(grid, v[1], v[end])) for v in xs)
end

function _thermal_on_grid(v::Vector{Float64}, x, xn, name)
    np = length(x)
    isempty(v) && return v
    coincide = length(xn) == np && all(abs(xn[i] - x[i]) <= 1e-9 * max(1.0, abs(x[i])) for i in 1:np)
    coincide && length(v) == np && return v
    length(v) == np && return [interp1(x, v, xi) for xi in xn]
    length(v) == length(xn) && return v
    throw(DimensionMismatch("Thermal.$name must have one value per bathymetry point ($np) or per grid node ($(length(xn))); got $(length(v))"))
end

_cover_on_grid(c::AeolianVegetationModel, x, xn) = c
function _cover_on_grid(c::DensityVegetation, x, xn)
    np = length(x)
    remap(v) = length(v) == np ? [interp1(x, v, xi) for xi in xn] :
               (isempty(v) || length(v) == length(xn)) ? copy(v) :
               throw(DimensionMismatch("DensityVegetation arrays must have one value per bathymetry point ($np) or per grid node ($(length(xn))); got $(length(v))"))
    return DensityVegetation(vegrho = remap(c.vegrho), alpha = c.alpha, dynamics_enabled = c.dynamics_enabled,
                             vegrho_eq = remap(c.vegrho_eq), tau_growth = c.tau_growth, k_burial = c.k_burial,
                             source = c)
end
function _cover_on_grid(c::MultiSpeciesVegetation, x, xn)
    np = length(x)
    remap(M) = size(M, 1) == np ? [interp1(x, view(M, :, s), xi) for xi in xn, s in 1:size(M, 2)] :
               size(M, 1) == length(xn) ? copy(M) :
               throw(DimensionMismatch("MultiSpeciesVegetation biomass must have one row per bathymetry point ($np) or per grid node ($(length(xn))); got $(size(M, 1))"))
    return MultiSpeciesVegetation(species = c.species, biomass = remap(c.biomass),
                                  biomass_eq = remap(c.biomass_eq), dynamics_enabled = c.dynamics_enabled,
                                  source = c)
end

_cover_input(c::AeolianVegetationModel) = c
_cover_input(c::DensityVegetation) = c.source === nothing ? c : c.source
_cover_input(c::MultiSpeciesVegetation) = c.source === nothing ? c : c.source

_cover_checked(c::AeolianVegetationModel, np, fresh) = c
function _cover_checked(c::DensityVegetation, np, fresh::Bool)
    for (nm, v) in (("vegrho", c.vegrho), ("vegrho_eq", c.vegrho_eq))
        (length(v) == np || isempty(v)) || throw(DimensionMismatch(
            "DensityVegetation $nm must have one value per bathymetry point ($np); got $(length(v))"))
    end
    return !fresh ? c :
           DensityVegetation(vegrho = copy(c.vegrho), alpha = c.alpha, dynamics_enabled = c.dynamics_enabled,
                             vegrho_eq = copy(c.vegrho_eq), tau_growth = c.tau_growth, k_burial = c.k_burial)
end
function _cover_checked(c::MultiSpeciesVegetation, np, fresh::Bool)
    for (nm, M) in (("biomass", c.biomass), ("biomass_eq", c.biomass_eq))
        size(M, 1) == np || throw(DimensionMismatch(
            "MultiSpeciesVegetation $nm must have one row per bathymetry point ($np); got $(size(M, 1))"))
    end
    return !fresh ? c : MultiSpeciesVegetation(species = c.species, biomass = copy(c.biomass),
                                               biomass_eq = copy(c.biomass_eq), dynamics_enabled = c.dynamics_enabled)
end

"""
    _unwrap_deg(v) -> Vector{Float64}

Directions (degrees) shifted by whole turns so that each differs from the one before by at most 180°:
interpolating or averaging them then follows the shorter arc. Values that need no shift are kept exactly.
"""
function _unwrap_deg(v::AbstractVector)
    a = collect(Float64, v)
    for i in 2:length(a)
        a[i] = v[i] + 360.0 * round((a[i - 1] - v[i]) / 360.0)
    end
    return a
end

function _check_axis(name::AbstractString, t::AbstractVector)
    isempty(t) && throw(ArgumentError("$name is empty"))
    i = findfirst(!isfinite, t)
    i === nothing || throw(ArgumentError("$name must be finite (value $i is $(t[i]))"))
    i = findfirst(k -> t[k + 1] < t[k], 1:length(t) - 1)
    i === nothing || throw(ArgumentError(
        "$name must not decrease: value $(i + 1) ($(t[i + 1]) s) is before value $i ($(t[i]) s)"))
    return nothing
end

function _check_series(name::AbstractString, v, axis::AbstractString, n::Int)
    v === nothing && return nothing
    length(v) == n || throw(ArgumentError("$name has $(length(v)) values but $axis has $n: give one value per time"))
    i = findfirst(!isfinite, v)
    i === nothing || throw(ArgumentError("$name must be finite (value $i is $(v[i]))"))
    return nothing
end

"""
    _check_forcing(u::UserConfig)

Every forcing series has one finite value per time of its axis (Hrms >= 0, Tp > 0, |wave angle| < 90°), and
every time axis is finite and does not decrease (equal times are a window of zero length, as in cshore.f). A field-mode run needs at least
two times (the window edges) and no `t_end`; a lab run with one record needs `t_end`, which ends the last lab
window.
"""
function _check_forcing(u::UserConfig)
    f = u.forcing; nt = length(f.time)
    _check_axis("Forcing.time", f.time)
    for (k, v) in (("hrms", f.hrms), ("tp", f.tp), ("swl", f.swl), ("wang", f.wang), ("wset", f.wset))
        _check_series("Forcing.$k", v, "Forcing.time", nt)
    end
    i = findfirst(<(0.0), f.hrms)
    i === nothing || throw(ArgumentError("Forcing.hrms must be >= 0 (value $i is $(f.hrms[i]) m)"))
    i = findfirst(<=(0.0), f.tp)
    i === nothing || throw(ArgumentError(
        "Forcing.tp must be > 0 s, also in calm windows (value $i is $(f.tp[i]) s; give hrms = 0 for no waves)"))
    i = f.wang === nothing ? nothing : findfirst(a -> abs(a) >= 90.0, f.wang)
    i === nothing || throw(ArgumentError(
        "Forcing.wang is the wave angle from shore-normal in degrees, within -90..90 (value $i is $(f.wang[i]))"))
    if f.lab_units
        (f.t_end === nothing || (isfinite(f.t_end) && f.t_end >= f.time[end])) || throw(ArgumentError(
            "Forcing.t_end = $(f.t_end) s ends the last lab window, so it must not be before the last time ($(f.time[end]) s)"))
        (nt >= 2 || f.t_end !== nothing) || throw(ArgumentError(
            "Forcing has one lab record and no t_end: give Forcing.t_end, the end of its window"))
    else
        nt >= 2 || throw(ArgumentError(
            "Forcing.time has one value: in field mode the times are the edges of the forcing windows, so give at least two"))
        f.t_end === nothing || throw(ArgumentError(
            "Forcing.t_end = $(f.t_end) s ends the last lab window and is read only with lab units " *
            "(Forcing(lab_units = true), [options] ilab = 1); in field mode the last time ends the run: remove t_end"))
    end
    if f.tide !== nothing
        _check_axis("TidalInput.time", f.tide.time)
        _check_series("TidalInput.detady", f.tide.detady, "TidalInput.time", length(f.tide.time))
        isempty(f.tide.dswldt) || _check_series("TidalInput.dswldt", f.tide.dswldt, "TidalInput.time", length(f.tide.time))
    end
    if f.current !== nothing
        _check_axis("CurrentInput.time", f.current.time)
        _check_series("CurrentInput.vbc", f.current.vbc, "CurrentInput.time", length(f.current.time))
    end
    if f.thermal !== nothing
        th = f.thermal; ntt = length(th.time)
        _check_axis("ThermalForcing.time", th.time)
        _check_series("ThermalForcing.T_air", th.T_air, "ThermalForcing.time", ntt)
        _check_series("ThermalForcing.T_water", th.T_water, "ThermalForcing.time", ntt)
        if !(th.snow_depth === nothing || isempty(th.snow_depth))
            _check_series("ThermalForcing.snow_depth", th.snow_depth, "ThermalForcing.time", ntt)
            all(>=(0.0), th.snow_depth) || throw(ArgumentError("ThermalForcing.snow_depth must be ≥ 0 (m)"))
        end
    end
    u.structures === nothing ||
        _check_series("Structures.landward_swl", u.structures.landward_swl, "Forcing.time", nt)
    return nothing
end

function _check_wind_forcing(w::WindForcing, ftime::AbstractVector)
    n = length(w.time)
    n >= 1 || throw(ArgumentError("WindForcing: time is empty"))
    for (nm, v) in (("w10", w.w10), ("wangle", w.wangle), ("windcd", w.windcd))
        v === nothing && continue
        length(v) == n || throw(DimensionMismatch(
            "WindForcing.$nm has $(length(v)) values but WindForcing.time has $n: one value per time"))
        all(isfinite, v) || throw(ArgumentError("WindForcing.$nm must be finite"))
    end
    _check_axis("WindForcing.time", w.time)
    all(>=(0.0), w.w10) || throw(ArgumentError("WindForcing.w10 must be >= 0 (the direction is wangle)"))
    (w.windcd === nothing || all(>=(0.0), w.windcd)) || throw(ArgumentError("WindForcing.windcd must be >= 0"))
    if n > 1 && (w.time[1] > ftime[1] || w.time[end] < ftime[end])
        @warn "WindForcing.time covers $(w.time[1])..$(w.time[end]) s but the forcing runs $(ftime[1])..$(ftime[end]) s: " *
              "outside its range the wind is held at its first / last value" maxlog = 1
    end
    return nothing
end

function _check_aeolian_kernel(k::AeolianConfig, grain_sizes)
    bad(msg) = throw(ArgumentError("AeolianConfig: " * msg))
    k.Ck >= 0 || bad("Ck must be >= 0 (got $(k.Ck))")
    (k.karman > 0 && k.z0_factor > 0 && k.rho_air > 0) ||
        bad("karman, z0_factor and rho_air must be > 0 (got $(k.karman), $(k.z0_factor), $(k.rho_air))")
    z0 = max(k.z0_factor * maximum(grain_sizes; init = 0.0), 1e-6)
    k.z_meas > z0 || bad("z_meas = $(k.z_meas) m must lie above the roughness length z0 = z0_factor·D50 = $(z0) m")
    (0 <= k.moisture <= 1 && 0 <= k.moisture_dry <= 1) ||
        bad("moisture and moisture_dry are fractions in [0, 1] (got $(k.moisture), $(k.moisture_dry))")
    k.dry_time >= 0 || bad("dry_time must be >= 0 (got $(k.dry_time))")
    k.saturation_length > 0 || bad("saturation_length must be > 0 m (got $(k.saturation_length))")
    k.dune_decay_length > 0 || bad("dune_decay_length must be > 0 m (got $(k.dune_decay_length)); 0 gives NaN beds")
    k.sheltering_msigma >= 0 || bad("sheltering_msigma must be >= 0 (got $(k.sheltering_msigma))")
    isfinite(k.runup_buffer) || bad("runup_buffer must be finite")
    k.dt_aeolian_max > 0 || bad("dt_aeolian_max must be > 0 s (Inf = one step per window; got $(k.dt_aeolian_max))")
    _check_cover(k.vegetation)
    return nothing
end

_check_cover(::AeolianVegetationModel) = nothing
function _check_cover(c::DensityVegetation)
    all(v -> 0 <= v <= 1, c.vegrho) && all(v -> 0 <= v <= 1, c.vegrho_eq) ||
        throw(ArgumentError("DensityVegetation: vegrho and vegrho_eq are cover fractions in [0, 1]"))
    (c.alpha >= 0 && c.tau_growth > 0 && c.k_burial >= 0) || throw(ArgumentError(
        "DensityVegetation: alpha >= 0, tau_growth > 0 and k_burial >= 0 (got $(c.alpha), $(c.tau_growth), $(c.k_burial))"))
    return nothing
end
function _check_cover(c::MultiSpeciesVegetation)
    (all(>=(0.0), c.biomass) && all(>=(0.0), c.biomass_eq)) ||
        throw(ArgumentError("MultiSpeciesVegetation: biomass and biomass_eq must be >= 0"))
    return nothing
end
