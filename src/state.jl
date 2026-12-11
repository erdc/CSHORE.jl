# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    ExnerWorkspace(nn, nf)

Scratch buffers of the bed update (`update_bed_composition!`), sized once at state creation.
"""
struct ExnerWorkspace
    q_face::Matrix{Float64}
    cb::Vector{Float64}
    tmp_face::Vector{Float64}
    cell_out::Vector{Float64}
    tmp_pick::Vector{Float64}
    w::Vector{Float64}
    frac_a::Vector{Float64}
    frac_b::Vector{Float64}
    col_out::Vector{Float64}
    col_bur::Vector{Float64}
    col_tk::Vector{Float64}
    col_newc::Matrix{Float64}
    dnode::Vector{Float64}
    dnode_k::Matrix{Float64}
    dface::Vector{Float64}
    tri_lo::Vector{Float64}
    tri_di::Vector{Float64}
    tri_up::Vector{Float64}
    tri_rhs::Vector{Float64}
    qhat::Vector{Float64}
    q_face0::Matrix{Float64}
    dq_slope::Vector{Float64}
    tslope::Vector{Float64}
    qraw_cfl::Vector{Float64}
end
ExnerWorkspace(nn::Int, nf::Int, nlayers::Int = 1) = ExnerWorkspace(
    zeros(nn, nf), zeros(nn), zeros(nn), zeros(nn), zeros(nn), zeros(nn),
    zeros(nf), zeros(nf), zeros(nf), zeros(nf), zeros(nf), zeros(nlayers, nf),
    zeros(nn), zeros(nn, nf), zeros(nn), zeros(nn), zeros(nn), zeros(nn), zeros(nn), zeros(nn), zeros(nn, nf),
    zeros(nn), zeros(nn), zeros(nn))

"""
    LineOutput(nx, nf)

A line's output fields at the end of its step in a multi-line run, kept because the next line
overwrites the shared arrays: node fields `v` (columns as `_LINE_NODE_VARS`), `qbx`, `qsx` and the
scalars `s` (runup x, z, qotf, r2p, r1p, r13, rkappa, potf, runup_swl). NaN landward of the last node the
window computed.
"""
struct LineOutput
    v::Matrix{Float64}
    qbx::Matrix{Float64}
    qsx::Matrix{Float64}
    s::Vector{Float64}
end
LineOutput(nx::Int, nf::Int) = LineOutput(fill(NaN, nx, 9), fill(NaN, nx, nf), fill(NaN, nx, nf), fill(NaN, 9))

"""
    CshoreState

Mutable simulation state, allocated by `initialize_state(config)`. Arrays are (nn,), (nn, nl) per line or
(nn, nf) per fraction; `bed_mass` is (nn, nlayers, nf).
"""
mutable struct CshoreState
    xb::Vector{Float64}
    zb::Matrix{Float64}
    fb2::Matrix{Float64}
    zb_hard::Matrix{Float64}
    swldep::Matrix{Float64}
    bslope::Matrix{Float64}
    jmax::Vector{Int}
    jswl::Vector{Int}

    hrms::Vector{Float64}
    sigma::Vector{Float64}
    h::Vector{Float64}
    wsetup::Vector{Float64}
    sigsta::Vector{Float64}

    wkp::Float64
    cp::Vector{Float64}
    wn::Vector{Float64}
    wkp_arr::Vector{Float64}
    wt::Vector{Float64}
    stheta::Vector{Float64}
    ctheta::Vector{Float64}
    wkpsin::Float64
    fsx::Float64; fsy::Float64; fe::Float64
    qwx::Float64; qwy::Float64

    gbx::Vector{Float64}
    gby::Vector{Float64}
    gf::Vector{Float64}

    qbreak::Vector{Float64}
    dbsta::Vector{Float64}
    abreak::Vector{Float64}

    ursell::Vector{Float64}
    skewness::Vector{Float64}
    asymmetry::Vector{Float64}
    biphase::Vector{Float64}

    sxxsta::Vector{Float64}; tbxsta::Vector{Float64}
    sxysta::Vector{Float64}; tbysta::Vector{Float64}
    twxsta::Float64
    twysta::Float64
    efsta::Vector{Float64};  dfsta::Vector{Float64}
    dvegsta::Vector{Float64}

    umean::Vector{Float64}; ustd::Vector{Float64}; usta::Vector{Float64}
    vmean::Vector{Float64}; vstd::Vector{Float64}; vsta::Vector{Float64}

    gw_eta::Matrix{Float64}
    theta::Matrix{Float64}
    wpm_derived::Float64
    dt_window::Float64

    xr::Float64; zr::Float64; ssp::Float64; jr::Int

    rbzero::Float64
    rbeta::Vector{Float64}; rq::Vector{Float64}
    rx::Vector{Float64}; ry::Vector{Float64}; re::Vector{Float64}

    ps::Matrix{Float64}
    vs::Matrix{Float64}
    pb::Matrix{Float64}
    gslope::Vector{Float64}
    aslope::Vector{Float64}
    qbx::Matrix{Float64}
    qb_mag::Matrix{Float64}
    qby::Matrix{Float64}
    qsx::Matrix{Float64}
    qsy::Matrix{Float64}
    q::Matrix{Float64}
    q_total::Vector{Float64}
    qby_total::Vector{Float64}

    vbx::Matrix{Float64}
    vsx::Matrix{Float64}
    vby::Matrix{Float64}
    vsy::Matrix{Float64}
    vy::Matrix{Float64}
    dzx::Matrix{Float64}

    delt::Float64
    nsub::Int
    nsub_by::Vector{Int}
    delzb::Matrix{Float64}

    zp::Matrix{Float64}
    hp::Matrix{Float64}
    upmean::Vector{Float64}
    upstd::Vector{Float64}
    dpsta::Vector{Float64}
    qp::Vector{Float64}
    upmwd::Vector{Float64}

    edike::Matrix{Float64}
    zb0::Matrix{Float64}
    dsta::Vector{Float64}
    dsum::Vector{Float64}
    bsf::Vector{Float64}
    dfswd::Vector{Float64}
    grsd::Matrix{Float64}
    grsr::Matrix{Float64}
    grsrd::Matrix{Float64}
    grs1::Matrix{Float64}
    grs2::Matrix{Float64}
    grs3::Matrix{Float64}
    grs4::Matrix{Float64}
    grs5::Matrix{Float64}
    fba3::Matrix{Float64}
    epclay::Matrix{Float64}
    zp0_clay::Matrix{Float64}
    rclay::Matrix{Float64}
    fclay::Matrix{Float64}
    eroson_initialized::Vector{Bool}

    vegh::Matrix{Float64}
    vegzd::Matrix{Float64}
    vegzr::Matrix{Float64}
    uproot::Matrix{Float64}

    detady_now::Float64
    dswldt_now::Float64
    qtide::Vector{Float64}

    vbc_now::Float64
    icurrent_solved::Vector{Bool}

    qae::Vector{Float64}
    qae_k::Matrix{Float64}
    ust::Vector{Float64}
    ust_threshold::Matrix{Float64}
    ae_dz::Vector{Float64}
    ae_loss_landward::Float64
    ae_loss_seaward::Float64
    ae_t_last_wet::Vector{Float64}
    ae_moisture::Vector{Float64}

    tau_perturbation::Vector{Float64}
    lee_zone::Vector{Bool}

    ae_supply_limited::Float64
    ae_floor_trips::Int
    ae_export_k::Vector{Float64}
    ae_vegrho::Vector{Float64}
    ae_biomass::Matrix{Float64}

    vmean_prev::Vector{Float64}

    qo::Vector{Float64}
    qotf::Float64; sprate::Float64; slpot::Float64
    jcrest::Vector{Int}
    rcrest::Vector{Float64}
    jcrest_out::Vector{Int}
    rcrest_out::Vector{Float64}

    swland::Vector{Float64}
    jsl::Int; jsl1::Int
    ioflow::Int

    zw::Float64
    qd::Float64; qm::Float64
    jxw::Int; jx2::Int
    nopond::Int
    wd_save::Vector{Float64}

    veg_fmin::Vector{Float64}; veg_fmax::Vector{Float64}; veg_fnum::Vector{Float64}

    pwet::Vector{Float64}
    uswd::Vector{Float64}; hwd::Vector{Float64}; sigwd::Vector{Float64}
    umeawd::Vector{Float64}; ustdwd::Vector{Float64}
    vmeawd::Vector{Float64}; vstdwd::Vector{Float64}
    hewd::Vector{Float64}; uewd::Vector{Float64}; qewd::Vector{Float64}
    h1::Float64
    jwd::Int; jdry::Int
    r13::Float64; r2p::Float64; r1p::Float64; rkappa::Float64; potf::Float64
    runup_swl::Float64
    sed_export_seaward::Float64
    sed_export_landward::Float64
    sed_export_washload::Float64
    hardbottom_injected::Float64
    bed_supply_shortfall::Float64

    bed_mass::Array{Float64,3}
    thlyr::Matrix{Float64}
    concentration::Matrix{Float64}
    pickup_fractions::Matrix{Float64}
    active_frac::Matrix{Float64}
    reservoir_frac::Matrix{Float64}
    buried_mass::Matrix{Float64}
    frozen_mass::Matrix{Float64}

    ws_fractions::Vector{Float64}
    gsd50s_fractions::Vector{Float64}
    tadapt_fractions::Vector{Float64}
    theta_cr_fractions::Vector{Float64}
    hiding::Matrix{Float64}

    tsqo::Vector{Float64}; tsqbx::Vector{Float64}; tsqsx::Vector{Float64}
    iteqo::Int

    time::Float64
    itime::Int

    supply_factor_applied::Bool
    wall_exposed::Bool
    igmild_now::Bool
    swash_still::Bool
    march_abort::Int
    zmesh::Vector{Float64}
    zbston::Vector{Float64}
    zpston::Vector{Float64}
    hpston::Vector{Float64}
    vdsand::Vector{Float64}
    bottom_zb::Vector{Vector{Float64}}

    thermal::Union{Nothing, ThermalState}

    exner_ws::ExnerWorkspace

    dxf::Vector{Float64}
    dxc::Vector{Float64}


    dzb_debt::Matrix{Float64}
    umean_wave::Vector{Float64}
    ustd_wave::Vector{Float64}
    cur_line::Int
    line_bed_mass::Vector{Array{Float64,3}}
    line_reservoir_frac::Vector{Matrix{Float64}}
    line_buried_mass::Vector{Matrix{Float64}}
    line_frozen_mass::Vector{Matrix{Float64}}
    line_budget::Matrix{Float64}
    por_sep::Bool
    hp_por::Matrix{Float64}
    zpor::Matrix{Float64}
    ztop_por::Matrix{Float64}
    line_out::Vector{LineOutput}
end

"""
    initialize_state(config::CshoreConfig)

Allocate the state and bring it to the initial condition: bathymetry on the grid, derived constants, bed
slope, vegetation bounds, thermal state. The clock starts at the first forcing time (0 in the default mode).
"""
initialize_state(config::CshoreConfig) = _with_numerics(() -> _initialize_state(config), config)

function _initialize_state(config::CshoreConfig)
    validate(config)
    (_ponding(config) && has_porous(config.user) && !config.user.solver.fortran_numerics) && throw(ArgumentError(
        "ponding (IPOND=1) over a porous layer (IPERM=1) runs in the default mode (mode = :cshore_f) only"))
    t0 = first(config.user.forcing.time)
    (config.user.mode === :cshore_f && t0 != 0.0) && throw(ArgumentError(
        "mode = :cshore_f: the forcing starts at t = $t0 s, but cshore.f stops when the start time is not " *
        "zero (INPUT 1883); shift the forcing times to start at 0, or use mode = :extended"))
    nn = config.grid.nn
    nl = config.grid.nl
    nf = nfractions(multifraction(config.user))
    nlayers = config.user.initial.composition.nlayers

    zeros_nn() = zeros(Float64, nn)
    zeros_nn_nl() = zeros(Float64, nn, nl)
    zeros_nn_nf() = zeros(Float64, nn, nf)

    state = CshoreState(
        zeros_nn(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        fill(-Inf, nn, nl),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros(Int, nl),
        zeros(Int, nl),

        zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(),

        0.0, zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(),
        zeros_nn(), zeros_nn(),
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,

        zeros_nn(), zeros_nn(), zeros_nn(),

        zeros_nn(), zeros_nn(), zeros_nn(),

        zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(),

        zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(),
        0.0, 0.0,
        zeros_nn(), zeros_nn(), zeros_nn(),

        zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(),

        zeros_nn_nl(),
        zeros_nn_nl(),
        0.0,
        0.0,

        0.0, 0.0, 0.0, 0,

        0.0, zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(),

        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn(),
        zeros_nn(),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn(),
        zeros_nn(),

        zeros_nn_nl(), zeros_nn_nl(), zeros_nn_nl(),
        zeros_nn_nl(), zeros_nn_nl(), zeros_nn_nl(),

        0.0, 0, zeros(Int, 7), zeros_nn_nl(),

        zeros_nn_nl(), zeros_nn_nl(),
        zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(),

        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn(),
        zeros_nn(),
        zeros_nn(),
        zeros_nn(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        fill(false, nl),

        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),
        zeros_nn_nl(),

        0.0,
        0.0,
        zeros_nn(),

        0.0,
        falses(nl),

        zeros_nn(),
        zeros_nn_nf(),
        zeros_nn(),
        zeros_nn_nf(),
        zeros_nn(),
        0.0,
        0.0,
        fill(-Inf, nn),
        zeros_nn(),
        ones(Float64, nn),
        falses(nn),
        0.0,
        0,
        zeros(Float64, nf),
        Float64[],
        zeros(Float64, 0, 0),

        zeros_nn(),

        zeros(Float64, nl), 0.0, 0.0, 0.0, zeros(Int, nl), zeros(Float64, nl),
        zeros(Int, nl), zeros(Float64, nl),
        Float64[], 0, 0, 0,
        0.0, 0.0, 0.0, 0, 0, 1,
        fill(NaN, 8),
        Float64[], Float64[], Float64[],

        zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(),
        zeros_nn(), zeros_nn(), zeros_nn(), zeros_nn(),
        zeros_nn(), zeros_nn(), zeros_nn(),
        0.0, 0, 0,
        0.0, 0.0, 0.0, 0.0, 0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,

        zeros(Float64, nn, nlayers, nf),
        fill(config.user.initial.composition.layer_thickness, nn, nlayers),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn_nf(),
        zeros_nn_nf(),

        zeros(Float64, nf), zeros(Float64, nf),
        zeros(Float64, nf), zeros(Float64, nf),
        zeros_nn_nf() .+ 1.0,

        zeros(Float64, nl), zeros(Float64, nl), zeros(Float64, nl), 1,

        Float64(first(config.user.forcing.time)), 0,

        false,
        false,
        false,
        false,
        0,
        fill(-Inf, nn),
        zeros(nn), zeros(nn), zeros(nn), zeros(nn),
        [Float64[] for _ in 1:nl],

        nothing,

        ExnerWorkspace(nn, nf, nlayers),

        fill(config.grid.dx, nn),
        fill(config.grid.dx, nn),

        zeros_nn_nl(),
        zeros_nn(),
        zeros_nn(),
        1,
        Array{Float64,3}[],
        Matrix{Float64}[],
        Matrix{Float64}[],
        Matrix{Float64}[],
        zeros(4, nl),
        porous_separate(config.user),
        zeros_nn_nl(),
        fill(-Inf, nn, nl),
        fill(Inf, nn, nl),
        LineOutput[],
    )

    s =sediment(config.user).sg
    for k in 1:nf
        d_k = config.user.initial.composition.grain_sizes[k]
        state.ws_fractions[k]       = fall_velocity(d_k, config)
        state.theta_cr_fractions[k] = critical_shields(d_k, config)
        state.gsd50s_fractions[k]   = (s - 1) * GRAV * d_k * state.theta_cr_fractions[k]
        state.tadapt_fractions[k]   = 1.0
    end

    begin
        apply_initial_bathymetry!(state, config)
        compute_derived_constants!(state, config)
        for l in 1:config.grid.nl
            compute_bed_slope!(state, config, l; consume = false)
        end
        initialize_vegetation_bounds!(state, config)
        _init_aeolian_vegetation!(state, config)
        if thermal_config(config.user) !== nothing
            nf > 1 && _column_sync_cover!(state, config, 1)
            state.thermal = initialize_thermal_state(thermal_config(config.user), state; swl_init = config.boundary.swlbc[1])
            for l in 1:config.grid.nl
                jmax = state.jmax[l]
                @inbounds for j in 1:jmax
                    state.zb_hard[j, l] = state.zb[j, l] - state.thermal.ALT[j]
                end
            end
        end
        for l in 1:config.grid.nl
            _update_hp_from_hardbottom!(state, l)
        end
    end
    if state.por_sep
        for l in 1:config.grid.nl
            _update_hp_por!(state, l)
        end
    end
    if nl > 1
        nx = maximum(state.jmax)
        state.line_out = [_line_output!(LineOutput(nx, nf), state, l, config.user.hydro.transmission) for l in 1:nl]
    end

    return state
end

"""
    generate_grid_nodes(grid::GridConfig, x0, xN) -> Vector{Float64}

Cross-shore node coordinates on [x0, xN]: `x0 + (j-1)*dx` on a uniform grid; on a telescoping grid spacing
`dx_fine` inside [refine_x0, refine_x1], `dx` beyond `transition_length` outside it, a linear ramp in between.
"""
function generate_grid_nodes(grid::GridConfig, x0::Float64, xN::Float64)
    dx = grid.dx
    if !is_telescoping(grid)
        nnodes = floor(Int, (xN - x0) / dx) + 1
        return Float64[x0 + (j - 1) * dx for j in 1:nnodes]
    end
    dxf  = grid.dx_fine
    xr0  = grid.refine_x0
    xr1  = grid.refine_x1
    Lt   = grid.transition_length
    spacing = function (x::Float64)
        if xr0 <= x <= xr1
            return dxf
        end
        d = x < xr0 ? (xr0 - x) : (x - xr1)
        (Lt <= 0.0 || d >= Lt) && return dx
        return dxf + (dx - dxf) * (d / Lt)
    end
    xs = Float64[x0]
    x = x0
    tol = 1e-9 * max(1.0, abs(xN))
    while true
        h = spacing(x)
        h = spacing(x + 0.5 * h)
        xnext = x + h
        xnext > xN + tol && break
        push!(xs, xnext)
        x = xnext
    end
    return xs
end

"""
    _fill_grid_spacing!(state, config, nnodes)

Populate `state.dxf` / `state.dxc`; entries beyond `nnodes` keep the background dx.
"""
function _fill_grid_spacing!(state::CshoreState, config::CshoreConfig, nnodes::Int)
    dx = config.grid.dx
    if !is_telescoping(config.grid)
        fill!(state.dxf, dx)
        fill!(state.dxc, dx)
        return nothing
    end
    fill!(state.dxf, dx)
    fill!(state.dxc, dx)
    @inbounds for j in 1:(nnodes - 1)
        state.dxf[j] = state.xb[j + 1] - state.xb[j]
    end
    if nnodes >= 2
        state.dxf[nnodes] = state.dxf[nnodes - 1]
        state.dxc[1] = state.dxf[1]
        @inbounds for j in 2:(nnodes - 1)
            state.dxc[j] = 0.5 * (state.dxf[j - 1] + state.dxf[j])
        end
        state.dxc[nnodes] = state.dxf[nnodes - 1]
    end
    return nothing
end

"""
    apply_initial_bathymetry!(state, config)

Interpolate `config.bathymetry` onto the model grid (`state.xb`, `zb`, `fb2`, floors); FORTRAN SUBROUTINE BOTTOM.
"""
function apply_initial_bathymetry!(state::CshoreState, config::CshoreConfig)
    dx = config.grid.dx
    nl = config.grid.nl
    bi = config.bathymetry

    has_hardbottom = !isempty(bi.zhinp)
    fortran_floor = config.user.solver.fortran_numerics
    nnodes = 0; nnodes_max = 0
    for l in 1:nl
        np_l = bi.nbinp[l]
        x_in = @view bi.xbinp[1:np_l, l]
        z_in = @view bi.zbinp[1:np_l, l]
        f_in = @view bi.fbinp[1:np_l, l]
        zh_in = has_hardbottom ? (@view bi.zhinp[1:np_l, l]) : nothing
        own_pts = has_hardbottom && !isempty(bi.nfloor)
        xf_in = own_pts ? (@view bi.xfloor[1:bi.nfloor[l], l]) : nothing
        zf_in = own_pts ? (@view bi.zfloor[1:bi.nfloor[l], l]) : nothing
        ic0 = config.user.initial
        level = ic0.hardbottom_z isa Float64 &&
                (l == 1 || isempty(ic0.lines) || ic0.lines[l].hardbottom_z === nothing)
        fill_cover = (fortran_floor || level) ? Inf : FLOOR_FILL_COVER
        smooth_zb = config.user.initial.smooth_bottom
        smooth_zp = has_hardbottom && (smooth_zb || fortran_floor)
        if smooth_zp && any(==(-Inf), zh_in)
            throw(ArgumentError("InitialConditions(smooth_bottom = true) box-smooths the floor (FORTRAN BOTTOM), " *
                                "which cannot average -Inf (no floor): give a finite fill below the profile instead"))
        end

        x0 = x_in[1]
        xN = x_in[end]
        xnodes = generate_grid_nodes(config.grid, x0, xN)
        nnodes = length(xnodes)
        nnodes ≤ config.grid.nn ||
            error("Initial bathymetry requires $nnodes nodes but grid.nn=$(config.grid.nn)")

        for j in 1:nnodes
            xj = xnodes[j]
            state.xb[j] = xj
            state.zb[j, l] = interp1(x_in, z_in, xj)
            state.fb2[j, l] = 0.5 * (config.user.initial.segment_inputs ?
                                     segment_value(x_in, f_in, xj) : interp1(x_in, f_in, xj))
            if has_hardbottom
                zh = own_pts ? segment_interp(xf_in, zf_in, xj) :
                     floor_interp(x_in, zh_in, z_in, xj, state.zb[j, l], fill_cover)
                (zh == -Inf && !fortran_floor) && (zh = state.zb[j, l] - FLOOR_NONE_COVER)
                if state.zb[j, l] < zh && !smooth_zp
                    state.zb[j, l] = zh
                end
                state.zb_hard[j, l] = zh
            end
        end
        if state.por_sep
            p = porous(config.user)
            npp = p.npinp[l]
            xp = view(p.xpinp, 1:npp, l); zpp = view(p.zpinp, 1:npp, l)
            topv = isempty(p.ztop) ? nothing : view(p.ztop, 1:npp, l)
            @inbounds for j in 1:nnodes
                if topv === nothing
                    state.zpor[j, l] = interp1(xp, zpp, xnodes[j])
                    state.ztop_por[j, l] = Inf
                else
                    state.zpor[j, l] = layer_bottom_interp(xp, topv, zpp, xnodes[j])
                    state.ztop_por[j, l] = interp1(xp, topv, xnodes[j])
                end
            end
        end
        state.jmax[l] = nnodes
        nnodes_max = max(nnodes_max, nnodes)
        if smooth_zb || smooth_zp
            npt = 1 + _nint(window_hrms_max(config) / config.grid.dx)
            smooth_zb && smooth_boxcar!(view(state.zb, 1:nnodes, l), npt)
            if has_hardbottom
                smooth_boxcar!(view(state.zb_hard, 1:nnodes, l), npt)
                any(state.zb[j, l] < state.zb_hard[j, l] for j in 1:nnodes) &&
                    (state.bottom_zb[l] = state.zb[1:nnodes, l])
                @inbounds for j in 1:nnodes
                    state.zb[j, l] < state.zb_hard[j, l] && (state.zb[j, l] = state.zb_hard[j, l])
                end
            end
        end
        st_cfg = config.user.structures
        if st_cfg !== nothing && st_cfg.wire_mesh !== nothing
            wm = st_cfg.wire_mesh
            @inbounds for j in 1:nnodes
                flag = segment_value(x_in, view(wm, 1:length(x_in)), state.xb[j])
                zpre = isempty(state.bottom_zb[l]) ? state.zb[j, l] : state.bottom_zb[l][j]
                state.zmesh[j] = flag > 0.0 ? zpre : state.zb_hard[j, l]
            end
        end
        if st_cfg !== nothing && st_cfg.stone_on_sand
            @inbounds for j in 1:nnodes
                state.zbston[j] = state.zb[j, l]
                state.zpston[j] = state.zb_hard[j, l]
                state.hpston[j] = max(state.zb[j, l] - state.zb_hard[j, l], 0.0)
            end
        end
    end

    _fill_grid_spacing!(state, config, nnodes_max)

    init_bed_mass!(state, config)
    if config.grid.nl > 1
        state.line_bed_mass = [copy(state.bed_mass) for _ in 1:config.grid.nl]
        state.line_reservoir_frac = [copy(state.reservoir_frac) for _ in 1:config.grid.nl]
        state.line_buried_mass = [copy(state.buried_mass) for _ in 1:config.grid.nl]
        state.line_frozen_mass = [copy(state.frozen_mass) for _ in 1:config.grid.nl]
        _bind_line!(state, 1)
    end

    (config.user.hydro.transmission || _ponding(config)) && _init_watran_pond!(state, config)
    _init_veg_spectrum!(state, config)

    @inbounds for l in 1:config.grid.nl, j in 1:state.jmax[l]
        state.zb0[j, l] = state.zb[j, l]
    end
    if has_clay(config.user) && config.user.bed.clay !== nothing
        bi = config.bathymetry
        ci = config.user.bed.clay
        sporo1 = sediment(config.user).sporo1
        for l in 1:config.grid.nl
            np_l = bi.nbinp[l]
            x_in = @view bi.xbinp[1:np_l, l]
            has_por = porous(config.user) !== nothing && size(porous(config.user).zpinp, 1) > 0
            if has_por
                np_por = porous(config.user).npinp[l]
                xp_in = @view porous(config.user).xpinp[1:np_por, l]
                zp_in = @view porous(config.user).zpinp[1:np_por, l]
            end
            np_ci = size(ci.rcinp, 1)
            rc_in = @view ci.rcinp[1:np_ci, l]
            fc_in = @view ci.fcinp[1:np_ci, l]
            seg = size(ci.xpinp, 1) > 0
            xc_in = seg ? view(ci.xpinp, 1:size(ci.xpinp, 1), l) : x_in
            clay_at(v, xj) = seg ? segment_value(xc_in, v, xj) : interp1(x_in, v, xj)
            for j in 1:state.jmax[l]
                xj = state.xb[j]
                zp_j = has_por ? interp1(xp_in, zp_in, xj) : state.zb_hard[j, l]
                state.zp0_clay[j, l] = zp_j
                state.zp[j, l] = zp_j
                rcinp_j = clay_at(rc_in, xj)
                state.rclay[j, l] = rcinp_j > 0.0 ? GRAV / rcinp_j : 0.0
                fcinp_j = clay_at(fc_in, xj)
                state.fclay[j, l] = 1.0 - fcinp_j / max(sporo1, 1e-6)
            end
        end
    end
    if is_dike_mode(config.user) && dike(config.user) !== nothing
        bi = config.bathymetry
        di = dike(config.user)
        for l in 1:config.grid.nl
            np_l = bi.nbinp[l]
            x_in = @view bi.xbinp[1:np_l, l]
            np_di = size(di.gdinp, 1)
            gd_in = @view di.gdinp[1:np_di, l]
            gr_in = @view di.grinp[1:np_di, l]
            grd_in = @view di.grdinp[1:np_di, l]
            ip = config.user.initial.segment_inputs ? segment_value : interp1
            for j in 1:state.jmax[l]
                xj = state.xb[j]
                state.grsd[j, l]  = ip(x_in, gd_in, xj)
                state.grsr[j, l]  = ip(x_in, gr_in, xj)
                state.grsrd[j, l] = ip(x_in, grd_in, xj)
            end
        end
    end

    return state
end

"""
    init_bed_mass!(state, config)

Fill `bed_mass` (nn, nlayers, nf): mass = ρ_s · (1 − porosity) · layer_thickness · fraction.
"""
function init_bed_mass!(state::CshoreState, config::CshoreConfig)
    mf = multifraction(config.user)
    ρs = sediment(config.user).sg * 1000.0
    nlayers = mf.nlayers
    nf = nfractions(mf)
    base_mass = ρs * (1 - mf.porosity) * mf.layer_thickness

    has_spatial = size(mf.initial_fractions_spatial, 1) > 0

    if has_spatial
        bi = config.bathymetry
        for l in 1:config.grid.nl
            np_l = bi.nbinp[l]
            x_in = @view bi.xbinp[1:np_l, l]
            n_spatial = size(mf.initial_fractions_spatial, 1)
            for j in 1:state.jmax[l]
                xj = state.xb[j]
                for ilay in 1:nlayers
                    frac_sum = 0.0
                    for k in 1:nf
                        fk = if n_spatial == np_l
                            interp1(x_in, view(mf.initial_fractions_spatial, :, k), xj)
                        else
                            j ≤ n_spatial ? mf.initial_fractions_spatial[j, k] : mf.initial_fractions[k]
                        end
                        fk = max(fk, 0.0)
                        state.bed_mass[j, ilay, k] = base_mass * fk
                        frac_sum += fk
                    end
                    if frac_sum > 0 && abs(frac_sum - 1.0) > 1e-10
                        for k in 1:nf
                            state.bed_mass[j, ilay, k] *= 1.0 / frac_sum
                        end
                    end
                end
            end
        end
    else
        for l in 1:config.grid.nl
            for j in 1:state.jmax[l]
                for ilay in 1:nlayers
                    for k in 1:nf
                        state.bed_mass[j, ilay, k] = base_mass * mf.initial_fractions[k]
                    end
                end
            end
        end
    end
    nn = size(state.bed_mass, 1)
    for j in 1:nn, k in 1:nf
        state.reservoir_frac[j, k] = mf.initial_fractions[k]
    end
    for j in 1:nn
        s = 0.0
        for k in 1:nf
            s += state.bed_mass[j, nlayers, k]
        end
        if s > 0
            for k in 1:nf
                state.reservoir_frac[j, k] = state.bed_mass[j, nlayers, k] / s
            end
        end
    end
    return state
end

_ponding(config::CshoreConfig) = config.user.groundwater !== nothing && config.user.groundwater.ponding

"""
    _init_watran_pond!(state, config)

FORTRAN BOTTOM's initial crest (fixed bed: highest point of the raw profile, the most landward of equal
maxima; movable bed: of the smoothed profile), the landward SWL per window and the ponded level ZW = SWLBC(1).
"""
function _init_watran_pond!(state::CshoreState, config::CshoreConfig)
    bi = config.bathymetry
    for l in 1:config.grid.nl
        jm = state.jmax[l]
        np_l = bi.nbinp[l]
        zraw(j) = j == 1 ? bi.zbinp[1, l] : interp1(view(bi.xbinp, 1:np_l, l), view(bi.zbinp, 1:np_l, l), state.xb[j])
        state.rcrest[l] = zraw(1)
        state.jcrest[l] = 1
        if _ponding(config)
            continue
        elseif is_morphodynamic(config.user)
            state.rcrest[l] = state.zb[1, l]
            for j in 2:jm
                if state.zb[j, l] >= state.rcrest[l]
                    state.rcrest[l] = state.zb[j, l]; state.jcrest[l] = j
                end
            end
        else
            for j in 2:jm
                zj = zraw(j)
                if zj >= state.rcrest[l]
                    state.rcrest[l] = zj; state.jcrest[l] = j
                end
            end
        end
    end
    nw = length(config.boundary.swlbc)
    st = config.user.structures === nothing ? Structures() : config.user.structures
    wm = config.user.forcing.window_mean && !lab_units(config.user)
    state.swland = if st.landward_swl_mode == 1
        v = st.landward_swl
        [wm && i < length(v) ? 0.5 * (v[i] + v[i + 1]) : v[i] for i in 1:length(v)]
    else
        copy(config.boundary.swlbc)
    end
    state.zw = config.boundary.swlbc[1]
    state.nopond = 1
    return state
end

function _init_veg_spectrum!(state::CshoreState, config::CshoreConfig)
    vg = veg_drag(config.user)
    (vg === nothing || isempty(vg.freqmin)) && return state
    wm = config.user.forcing.window_mean && !lab_units(config.user)
    wmv(v) = [wm && i < length(v) ? 0.5 * (v[i] + v[i + 1]) : v[i] for i in 1:length(v)]
    state.veg_fmin = wmv(vg.freqmin); state.veg_fmax = wmv(vg.freqmax); state.veg_fnum = wmv(vg.freqnum)
    return state
end

"""
    _bind_line!(state, l)

Make line `l` the one being advanced: with several lines `bed_mass`, `reservoir_frac`, `buried_mass` and
`frozen_mass` are bound to its column (no copy).
"""
function _bind_line!(state::CshoreState, l::Int)
    state.cur_line = l
    if !isempty(state.line_bed_mass)
        state.bed_mass = state.line_bed_mass[l]
        state.reservoir_frac = state.line_reservoir_frac[l]
        state.buried_mass = state.line_buried_mass[l]
        state.frozen_mass = state.line_frozen_mass[l]
    end
    return state
end

"""
    _angle_on(state, config) -> Bool

Whether the current line runs the oblique-wave equations in the current BC window. FORTRAN mode follows
cshore.f (main 292-297): only when the window's wave angle differs from AGLINE(L), and off before the first window.
"""
function _angle_on(state::CshoreState, config::CshoreConfig)
    config.user.hydro.angle || return false
    config.user.solver.fortran_numerics || return true
    state.itime >= 1 || return false
    ag = config.bathymetry.agline
    a = isempty(ag) ? 0.0 : ag[min(state.cur_line, length(ag))]
    return config.boundary.wangbc[min(state.itime, length(config.boundary.wangbc))] != a
end
