# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
swash_patch.jl — Dynamic nested swash patch (SwashPatchConfig).

MOTIVATION
On steep bluff profiles (e.g. Tuktoyaktuk permafrost bluffs, ~23° faces) the
entire swash / thin-water zone — runup onto the face, the thin-water
transport taper, and the wall-cell flux divergence that digs a spurious
scour pit — is sub-grid even at dx = 1 m. This module adds an order of
magnitude of LOCAL resolution that moves with the waterline.

DESIGN
Each morphodynamic sub-step, AFTER the coarse wave march + wetdry + sedtra
have produced the coarse solution and the raw coarse pickup (Step 3 of
`compute_timestep!`), the patch:

1. Spans coarse cells [max(2, jr − n_before), min(jmax−1, jr + n_after)]
   around the wet-zone end `state.jr`.
2. Subdivides each coarse face spacing dxf[j] into `refine_factor` equal
   parts and linearly interpolates zb / zb_hard / fb2 / active_frac onto
   the fine nodes.
3. Re-runs the PRODUCTION kernels on a patch-local `CshoreState` (allocated
   once and reused): `transform_waves!` (with the coarse hrms / wsetup /
   roller flux imposed at the patch's seaward node via `hold_bc_setup` /
   `rq_bc`), `wetdry!` (with the coarse converged overtopping rate `qo`),
   the `tranwd!` wave↔swash blending, `sedtra!`, and the face-flux /
   raw-divergence part of `compute_timestep!` (`raw_pickup_only=true`,
   `delt_override=` the coarse sub-step Δt). Nothing is reimplemented —
   the fine solution is produced by exactly the same code as the coarse one.
4. Aggregates the fine per-fraction pickup back to coarse cells
   CONSERVATIVELY (overlap-weighted mean: Σ pickup_fine·w_overlap / dxc)
   and replaces the coarse raw pickup inside the patch interior with a
   linear blend taper over 2 coarse cells at each patch edge.

Everything downstream — pickup smoothing (Step 3b), zero-mean ADJUST,
hardbottom redistribute, the Exner bed update, thermal, diffusion — is
UNCHANGED and runs on the coarse grid.

WHAT IS REUSED VS PATCH-SPECIFIC
Reused verbatim (same functions, patch-local state):
  transform_waves!, _transform_waves_seaward_bc!, lwave!, dbreak!,
  wetdry!, tranwd!, sedtra! (all kernels), compute_timestep! Steps 1–3
  (face fluxes, face smoothing, face reflection with the FINE bed slope,
  hardbottom outflow limiter with the FINE hp, raw divergence),
  compute_bed_slope!, _locate_crest!, _update_hp_from_hardbottom!.
Patch-specific (this file): grid construction, bed/composition
  interpolation, boundary-condition transfer, conservative aggregation,
  edge blending.

DELIBERATE APPROXIMATIONS (documented per the design brief):
- The patch seaward BC imposes the coarse hrms / wsetup / rq at the patch
  start node; umean & ustd at the BC node are re-derived by the march from
  those (they are diagnostic functions of hrms/h/cp in the wet zone).
- `wetdry!` runs ONCE with the coarse converged `qo` instead of re-running
  the coarse `overtopping_rate!` fixed-point iteration on the patch.
- The patch crest (`jcrest`) is auto-detected INSIDE the patch. If the
  global profile crest lies landward of the patch, the patch uses its own
  highest node; the swash march normally terminates well before either.
- The face-reflection scaling (`config.face_reflect`) inside the patch
  uses the FINE bed slope at the fine wet limit (it runs inside the
  patch-local `compute_timestep!`); the coarse-grid reflection still
  applies to the coarse q_face outside the patch as before.
- IG coupling, groundwater, vegetation, porous flow, oblique waves, tides
  and imposed currents are NOT re-computed on the patch — configurations
  using them are rejected up-front in `validate(::CshoreConfig)`.
==============================================================================#

"""
    SwashPatchWorkspace

Reusable patch-local resources, built lazily on the first sub-step with an
active `SwashPatchConfig` and cached on `state.swash_patch_ws`.
"""
# Coarse cells of seaward spin-up margin: the patch march needs this many
# cells before its solution is trusted for pickup replacement (BC-transfer
# seam + endpoint-pinned smoothing at the patch's node 1).
const SWASH_PATCH_SPINUP = 5

mutable struct SwashPatchWorkspace
    config::CshoreConfig     # patch-local config (swash_patch=nothing)
    state::CshoreState       # patch-local state, nn = max fine nodes
    agg::Matrix{Float64}     # (max coarse cells, nf) aggregation scratch
    n_applied::Int           # diagnostics: sub-steps with patch applied
    n_skipped::Int           # diagnostics: sub-steps where patch was skipped
end

"""
    _make_patch_config(config) -> CshoreConfig

Derive the patch-local config from the parent: same physics/sediment/
boundary sub-configs, but a small telescoping-flagged grid (spacing comes
from the manually-filled `state.dxf`/`dxc`, the grid struct only carries
the `is_telescoping` flag and the node-count bound), a placeholder
bathymetry (the patch bed is filled directly each sub-step), and all
coarse-grid-only submodules (thermal, diffusion, aeolian, …) stripped.
`swash_patch = nothing` on the patch config prevents recursion.
"""
function _make_patch_config(config::CshoreConfig)
    sp = config.swash_patch
    n_coarse = sp.n_before + sp.n_after
    nn_fine = n_coarse * sp.refine_factor + 8
    grid = GridConfig(; dx=config.grid.dx, nn=nn_fine, nb=config.grid.nb, nl=1,
                        # dx_fine only flags is_telescoping (must be < dx);
                        # actual spacing is written into state.dxf/dxc.
                        dx_fine=config.grid.dx / (sp.refine_factor + 1),
                        refine_x0=0.0, refine_x1=1.0, transition_length=0.0)
    # Placeholder bathymetry — never interpolated (patch bed set directly).
    bathy = BathyInput(; xbinp=reshape([0.0, 1.0], 2, 1),
                         zbinp=reshape([0.0, 0.0], 2, 1),
                         fbinp=reshape([0.002, 0.002], 2, 1),
                         zhinp=zeros(0, 0), nbinp=[2], xs=[0.0],
                         yline=Float64[], dyline=Float64[], agline=zeros(1))
    overrides = Dict{Symbol,Any}(
        :grid => grid, :bathymetry => bathy,
        :swash_patch => nothing,     # no recursion
        # Coarse-grid-only submodules (run on the main grid as before):
        :aeolian => nothing, :windshear => nothing,
        :thermal => nothing, :thermal_bc => nothing, :snow => nothing,
        :diffusion => nothing, :vegetation => nothing,
        :groundwater => nothing, :ig => nothing,
        :tidal => nothing, :current => nothing, :cohesive => nothing,
    )
    kwargs = Dict{Symbol,Any}(
        f => get(overrides, f, getfield(config, f)) for f in fieldnames(CshoreConfig))
    return CshoreConfig(; kwargs...)
end

"""
    _get_patch_workspace!(state, config) -> SwashPatchWorkspace

Return the cached workspace, building it (config + state allocation +
derived constants) on first use.
"""
function _get_patch_workspace!(state::CshoreState, config::CshoreConfig)
    ws = state.swash_patch_ws
    ws isa SwashPatchWorkspace && return ws
    pc = _make_patch_config(config)
    ps = initialize_state(pc)
    compute_derived_constants!(ps, pc)   # rbzero, slpot wiring (iover=1)
    ps.jdecay_override = 1               # patch node 1 is NOT the offshore boundary
    sp = config.swash_patch
    nf = nfractions(config.multifraction)
    agg = zeros(sp.n_before + sp.n_after + 2, nf)
    ws = SwashPatchWorkspace(pc, ps, agg, 0, 0)
    state.swash_patch_ws = ws
    return ws
end

# Hydro / transport arrays that must not carry stale values between patch
# invocations (the patch geometry changes as jr moves).
function _reset_patch_arrays!(ps::CshoreState, n::Int)
    @inbounds for a in (ps.hrms, ps.sigma, ps.h, ps.wsetup, ps.sigsta,
                        ps.cp, ps.wn, ps.wkp_arr, ps.wt, ps.stheta, ps.ctheta,
                        ps.gbx, ps.gby, ps.gf,
                        ps.qbreak, ps.dbsta, ps.abreak,
                        ps.ursell, ps.skewness, ps.asymmetry, ps.biphase,
                        ps.sxxsta, ps.tbxsta, ps.sxysta, ps.tbysta,
                        ps.efsta, ps.dfsta, ps.dvegsta,
                        ps.umean, ps.ustd, ps.usta, ps.vmean, ps.vstd, ps.vsta,
                        ps.hrms_ig, ps.ustd_ig,
                        ps.rbeta, ps.rq, ps.rx, ps.ry, ps.re,
                        ps.gslope, ps.aslope, ps.q_total,
                        ps.pwet, ps.uswd, ps.hwd, ps.sigwd,
                        ps.umeawd, ps.ustdwd, ps.vmeawd, ps.vstdwd,
                        ps.hewd, ps.uewd, ps.qewd, ps.qp, ps.qtide,
                        ps.upmean, ps.upstd, ps.dpsta, ps.upmwd,
                        ps.vmean_prev)
        fill!(view(a, 1:n), 0.0)
    end
    @inbounds for a in (ps.ps, ps.vs, ps.pb, ps.qbx, ps.qby, ps.qsx, ps.qsy,
                        ps.q, ps.pickup_fractions, ps.concentration)
        fill!(view(a, 1:n, :), 0.0)
    end
    return nothing
end

"""
    _aggregate_patch_pickup!(agg, xf, pickup_fine, n_fine, xc, dxfc, dxcc,
                             j0, j1, nf)

Conservative restriction of the fine-grid per-fraction pickup (kg/m², a
per-bed-area density) onto the coarse cells `j0+1 … j1−1`:

    agg[row, k] = Σ_i pickup_fine[i, k] · overlap(fine cell i, coarse cell j)
                  / dxcc[j]

Fine cell i spans the node-midpoint interval [e_{i−1}, e_i] (clipped to the
patch boundary nodes at the ends); coarse cell j spans
[xc[j] − dxfc[j−1]/2, xc[j] + dxfc[j]/2]. The overlap weights make the
restriction exactly conservative: Σ_j agg[j,k]·dxcc[j] equals the fine-grid
mass Σ_i pickup_fine[i,k]·(fine cell width clipped to the coarse window).
"""
function _aggregate_patch_pickup!(agg::Matrix{Float64},
                                  xf::Vector{Float64},
                                  pickup_fine::AbstractMatrix{Float64},
                                  n_fine::Int,
                                  xc::Vector{Float64},
                                  dxfc::Vector{Float64},
                                  dxcc::Vector{Float64},
                                  j0::Int, j1::Int, nf::Int)
    n_rows = j1 - 1 - j0
    fill!(view(agg, 1:max(n_rows, 1), :), 0.0)
    tol = 1e-9 * max(dxfc[j0], 1.0)
    @inbounds begin
        ifine = 1
        for (row, j) in enumerate((j0 + 1):(j1 - 1))
            cl = xc[j] - 0.5 * dxfc[j - 1]
            cr = xc[j] + 0.5 * dxfc[j]
            while ifine <= n_fine
                el = ifine == 1      ? xf[1]      : 0.5 * (xf[ifine - 1] + xf[ifine])
                er = ifine == n_fine ? xf[n_fine] : 0.5 * (xf[ifine] + xf[ifine + 1])
                ov = min(er, cr) - max(el, cl)
                if ov > 0.0
                    for k in 1:nf
                        agg[row, k] += ov * pickup_fine[ifine, k]
                    end
                end
                # Fine cell extends past this coarse cell's right edge →
                # it also feeds the next coarse cell; don't consume it yet.
                er >= cr - tol && break
                ifine += 1
            end
            inv_dxc = 1.0 / dxcc[j]
            for k in 1:nf
                agg[row, k] *= inv_dxc
            end
        end
    end
    return agg
end

"""
    _apply_swash_patch_pickup!(state, config, l, delt) -> Nothing

Coarse-grid hook (called from `compute_timestep!` between the raw
divergence and the pickup smoothing): re-compute hydrodynamics + sediment
pickup on the fine moving patch and blend the conservatively-aggregated
result into `state.pickup_fractions` inside the patch interior.

Skips (leaving the coarse pickup untouched) when the patch cannot be
constructed safely: no wet zone near `jr`, patch too small at domain
edges, or a dry seaward BC node.
"""
function _apply_swash_patch_pickup!(state::CshoreState, config::CshoreConfig,
                                    l::Int, delt::Float64)
    sp = config.swash_patch
    jr = state.jr
    jmax_l = state.jmax[l]
    nf = size(state.pickup_fractions, 2)

    j0 = max(2, jr - sp.n_before)
    j1 = min(jmax_l - 1, jr + sp.n_after)

    ws = _get_patch_workspace!(state, config)
    if jr < 3 || (j1 - (j0 + SWASH_PATCH_SPINUP)) < 2 ||
       state.h[j0] <= config.eps1
        ws.n_skipped += 1
        return nothing
    end

    ps, pc = ws.state, ws.config
    R = sp.refine_factor
    n_fine = (j1 - j0) * R + 1
    if n_fine > length(ps.xb)
        ws.n_skipped += 1     # defensive; nn is sized for the max span
        return nothing
    end

    # ---- 1. Fine grid + bed / composition interpolation ------------------
    @inbounds begin
        i = 1
        for j in j0:(j1 - 1)
            xj   = state.xb[j]
            dxj  = state.dxf[j] / R
            zj   = state.zb[j, l];      dz  = state.zb[j + 1, l]      - zj
            fj   = state.fb2[j, l];     df  = state.fb2[j + 1, l]     - fj
            zhj  = state.zb_hard[j, l]
            zhjp = state.zb_hard[j + 1, l]
            hard_ok = isfinite(zhj) && isfinite(zhjp)
            for m in 0:(R - 1)
                t = m / R
                ps.xb[i]       = xj + m * dxj
                ps.zb[i, 1]    = zj + t * dz
                ps.fb2[i, 1]   = fj + t * df
                ps.zb_hard[i, 1] = hard_ok ? zhj + t * (zhjp - zhj) : -Inf
                for k in 1:nf
                    afj = state.active_frac[j, k]
                    ps.active_frac[i, k] =
                        afj + t * (state.active_frac[j + 1, k] - afj)
                end
                ps.dxf[i] = dxj
                i += 1
            end
        end
        ps.xb[n_fine]        = state.xb[j1]
        ps.zb[n_fine, 1]     = state.zb[j1, l]
        ps.fb2[n_fine, 1]    = state.fb2[j1, l]
        ps.zb_hard[n_fine, 1] = state.zb_hard[j1, l]
        for k in 1:nf
            ps.active_frac[n_fine, k] = state.active_frac[j1, k]
        end
        ps.dxf[n_fine] = ps.dxf[n_fine - 1]
        ps.dxc[1] = ps.dxf[1]
        for i2 in 2:(n_fine - 1)
            ps.dxc[i2] = 0.5 * (ps.dxf[i2 - 1] + ps.dxf[i2])
        end
        ps.dxc[n_fine] = ps.dxf[n_fine - 1]
    end
    ps.jmax[1] = n_fine
    # Full-extent reset: the patch length changes as jr moves, so clear the
    # whole (small) allocation rather than tracking the previous span.
    _reset_patch_arrays!(ps, length(ps.xb))

    # ---- 2. Per-sub-step scalars / SWL geometry ---------------------------
    wave = _current_wave_params(config, max(state.itime, 1))
    swl = wave.swl
    @inbounds begin
        ichk = false
        ps.jswl[1] = n_fine
        for i in 1:n_fine
            d = swl - ps.zb[i, 1]
            ps.swldep[i, 1] = d
            if !ichk && d < 0.0
                ps.jswl[1] = i
                ichk = true
            end
        end
    end
    ps.qo[1]   = state.qo[l]
    ps.ssp     = state.ssp
    ps.slpot   = state.slpot
    ps.twxsta  = state.twxsta
    ps.twysta  = state.twysta
    ps.itime   = state.itime
    ps.time    = state.time
    ps.qwx = 0.0; ps.qwy = 0.0

    # Crest node: MAP the coarse crest (which honors config.swash.rcrest /
    # the global-profile auto-detect) into patch indices rather than
    # re-detecting inside the patch — a patch-local "crest" on a bumpy
    # bluff top would flip wetdry!'s upslope/downslope logic relative to
    # the coarse solution. When the coarse crest lies landward of the
    # patch, every patch node is pre-crest (jcrest → last patch node);
    # seaward of the patch (unusual) → first node.
    jc = state.jcrest[l]
    ps.jcrest[1] = jc >= j1 ? n_fine :
                   jc <= j0 ? 1      : (jc - j0) * R + 1
    compute_bed_slope!(ps, pc, 1)
    # Endpoint slopes: compute_bed_slope! uses one-sided differences at the
    # patch boundary nodes, but those nodes are mid-profile on the coarse
    # grid (central differences there). Impose the coarse values so the
    # dbreak! steep-slope factor and the sedtra! slope corrections at the
    # patch edges match the coarse solution (removes a march-carried
    # offset that otherwise propagates through the whole patch).
    ps.bslope[1, 1]      = state.bslope[j0, l]
    ps.bslope[n_fine, 1] = state.bslope[j1, l]
    _update_hp_from_hardbottom!(ps, 1)

    # ---- 3. Seaward BC from the coarse solution at node j0 ----------------
    # hrms / wsetup (held through the march) / roller flux; tp & swl are the
    # BC-window values. umean/ustd at the BC node are re-derived by the
    # march from these (diagnostic functions of hrms/h/cp).
    # NB: transfer the PRE-ismooth march quantities (wsetup, hrms) — the
    # coarse node-to-node march recursion propagates the unsmoothed fields
    # (the ismooth 1-2-1 pass is applied only after the march completes),
    # so these reproduce the coarse march from j0 landward most faithfully.
    ps.wsetup[1] = state.wsetup[j0]
    ps.hrms[1]   = max(state.hrms[j0], 1e-5)
    patch_wave = WaveParams(; tp=wave.tp, hrms0=ps.hrms[1], angle=wave.angle,
                              swl=wave.swl, wkpo=wave.wkpo)
    rq_bc = config.options.iroll == 1 ? state.rq[j0] : 0.0

    # ---- 4. Fine wave march + swash + blending (production kernels) -------
    transform_waves!(ps, pc, patch_wave, 1; hold_bc_setup=true, rq_bc=rq_bc)
    if ps.jr < 2
        ws.n_skipped += 1
        return nothing
    end
    wetdry!(ps, pc, max(state.itime, 1), 1, 1)
    pjr, pjwd, pjdry = ps.jr, ps.jwd, ps.jdry
    if pjdry > pjr
        tranwd!(ps.h,     pjr, ps.hwd,    pjwd, pjdry)
        tranwd!(ps.sigma, pjr, ps.sigwd,  pjwd, pjdry)
        tranwd!(ps.umean, pjr, ps.umeawd, pjwd, pjdry)
        tranwd!(ps.ustd,  pjr, ps.ustdwd, pjwd, pjdry)
    end
    @inbounds for i in 1:min(pjwd, n_fine)
        ps.pwet[i] = 1.0
    end

    # ---- 5. Fine transport + raw pickup (production kernels) --------------
    sedtra!(ps, pc, 1)
    ps.supply_factor_applied = true
    compute_timestep!(ps, pc, 1, Inf;
                      delt_override=delt, raw_pickup_only=true)

    # ---- 6-exact. FLUX-SPACE splice (config.exact_mass) --------------------
    # Blending PICKUPS (divergences) cannot be exactly conservative: the
    # fine hydro legitimately disagrees with the coarse, so the spliced
    # divergence no longer telescopes. Blending FACE FLUXES is exact by
    # construction — whatever the blend weights, the divergence of a single
    # consistent face-flux array sums to the (zero) boundary fluxes. The
    # fine flux at each coarse-face position is sampled by linear
    # interpolation between the two nearest fine faces; the blended fluxes
    # are written back into the coarse q_face and the pickup of every cell
    # in the window is recomputed from the standard divergence.
    if config.exact_mass
        qf_c = state.exner_ws.q_face          # coarse faces (f between cells f, f+1)
        qf_f = ps.exner_ws.q_face             # fine faces
        js_e = j0 + SWASH_PATCH_SPINUP
        ρs = config.sediment.sg * 1000.0
        mass_per_m = ρs * (1.0 - config.multifraction.porosity)
        n_fine_faces = n_fine - 1
        @inbounds for j in j0:(j1 - 1)        # coarse face index range in window
            dmin = min(j - js_e, (j1 - 1) - j)
            w = dmin >= 3 ? 1.0 : (dmin <= 0 ? 0.0 : dmin / 3.0)
            w == 0.0 && continue
            # Fine-face position of coarse face j: local (R+1)/2 faces in.
            pos = (j - j0) * R + (R + 1) / 2
            f1 = clamp(floor(Int, pos), 1, n_fine_faces)
            f2 = min(f1 + 1, n_fine_faces)
            t = clamp(pos - f1, 0.0, 1.0)
            for k in 1:nf
                qfine = (1.0 - t) * qf_f[f1, k] + t * qf_f[f2, k]
                qf_c[j, k] = (1.0 - w) * qf_c[j, k] + w * qfine
            end
        end
        # Re-apply the supply limiters to the blended window faces: the fine
        # fluxes were limited against the PATCH workspace's interpolated
        # stock, not the coarse cells' hp/bed_mass, so a blended face can
        # over-draw a thin-cover coarse cell. Scaling faces is exactly
        # conservative (the downstream cell just receives less).
        #
        # supply-cap branch (2026): applies to ALL cells, not just thin-cover.
        # Outflow cap uses MIN(hp+debt, Σ bed_mass) — so ALT-only thermal
        # cells with large hp but nominal 3×0.1m substrate get capped at the
        # substrate limit. Also adds symmetric INFLOW cap so post-splice
        # coarse fluxes never over-fill a cell (Case-2 discard in
        # composition would otherwise mint mass silently).
        if config.options.isedav != 0
            nlayers_sp = size(state.bed_mass, 2)
            n_faces_c = state.jmax[l] - 1
            @inbounds for j in j0:j1
                hp_j = state.hp[j, l]
                # Substrate-based fallback: bounds hp at physical bed_mass.
                substrate_m = 0.0
                for il in 1:nlayers_sp, k in 1:nf
                    substrate_m += state.bed_mass[j, il, k]
                end
                substrate_hp = substrate_m / mass_per_m
                hp_eff = isfinite(hp_j) ? min(hp_j, substrate_hp) : substrate_hp
                hp_auth = max(0.0, hp_eff + state.dzb_debt[j, l])
                # OUTFLOW cap.
                out_tot = 0.0
                for k in 1:nf
                    if j <= n_faces_c && qf_c[j, k] > 0
                        out_tot += qf_c[j, k]
                    end
                    if j >= 2 && qf_c[j - 1, k] < 0
                        out_tot += -qf_c[j - 1, k]
                    end
                end
                if out_tot > 0
                    need = out_tot * delt / state.dxc[j]
                    if need > hp_auth
                        sc = hp_auth / need
                        for k in 1:nf
                            if j <= n_faces_c && qf_c[j, k] > 0
                                qf_c[j, k] *= sc
                            end
                            if j >= 2 && qf_c[j - 1, k] < 0
                                qf_c[j - 1, k] *= sc
                            end
                        end
                    end
                end
                # Per-fraction stock cap — UNCONDITIONAL (thin-cover gate
                # removed because Step-7 reservoir feed is off under
                # exact_mass, so per-fraction stock is bounded everywhere).
                for k in 1:nf
                    out_k = 0.0
                    if j <= n_faces_c && qf_c[j, k] > 0
                        out_k += qf_c[j, k]
                    end
                    if j >= 2 && qf_c[j - 1, k] < 0
                        out_k += -qf_c[j - 1, k]
                    end
                    out_k > 0 || continue
                    need_k = out_k * delt * mass_per_m / state.dxc[j]
                    avail_k = 0.0
                    for il in 1:nlayers_sp
                        avail_k += state.bed_mass[j, il, k]
                    end
                    if need_k > avail_k
                        sc = max(avail_k, 0.0) / need_k
                        if j <= n_faces_c && qf_c[j, k] > 0
                            qf_c[j, k] *= sc
                        end
                        if j >= 2 && qf_c[j - 1, k] < 0
                            qf_c[j - 1, k] *= sc
                        end
                    end
                end
            end

            # INFLOW cap — symmetric to the exner-time one. Multi-pass so
            # scaling at cell j doesn't leave stale accumulators at neighbors.
            for _sweep in 1:100    # bumped — extreme events need more sweeps to converge
                any_fire = false
                cell_in_sp  = zeros(Float64, state.jmax[l])
                cell_out_sp = zeros(Float64, state.jmax[l])
                for k in 1:nf, f in 1:n_faces_c
                    q = qf_c[f, k]
                    if q > 0
                        cell_in_sp[f + 1] += q; cell_out_sp[f] += q
                    elseif q < 0
                        cell_in_sp[f] += -q;    cell_out_sp[f + 1] += -q
                    end
                end
                for j in j0:j1
                    mx_c = 0.0
                    for k in 1:nf; mx_c += state.bed_mass[j, 1, k]; end
                    mx_c > 0 || continue
                    net_in = (cell_in_sp[j] - cell_out_sp[j]) *
                             delt * mass_per_m / state.dxc[j]
                    cap = nlayers_sp * mx_c
                    net_in > cap || continue
                    any_fire = true
                    excess = net_in - cap
                    gross_in = cell_in_sp[j] * delt * mass_per_m / state.dxc[j]
                    gross_in > 0 || continue
                    sc = max(0.0, (gross_in - excess) / gross_in)
                    for k in 1:nf
                        if j >= 2 && qf_c[j - 1, k] > 0
                            qf_c[j - 1, k] *= sc
                        end
                        if j <= n_faces_c && qf_c[j, k] < 0
                            qf_c[j, k] *= sc
                        end
                    end
                end
                any_fire || break
            end
        end
        # Recompute pickup over the window from the blended flux field.
        # Cells j0 and j1 mix one blended and one untouched face — still an
        # exact divergence of the single coarse face array. The recompute
        # range extends one cell past the window because the supply caps
        # above may scale faces j0-1's and j1's shared faces, changing the
        # divergence of cells j0-1 and j1+1 as well.
        jlo_r = max(1, j0 - 1); jhi_r = min(state.jmax[l], j1 + 1)
        @inbounds for k in 1:nf, j in jlo_r:jhi_r
            if j == 1
                state.pickup_fractions[1, k] =
                    qf_c[1, k] / state.dxc[1] * delt * mass_per_m
            elseif j == state.jmax[l]
                state.pickup_fractions[j, k] =
                    -qf_c[j - 1, k] / state.dxc[j] * delt * mass_per_m
            else
                state.pickup_fractions[j, k] =
                    (qf_c[j, k] - qf_c[j - 1, k]) / state.dxc[j] * delt * mass_per_m
            end
        end
        ws.n_applied += 1
        return nothing
    end

    # ---- 6. Conservative aggregation fine → coarse -------------------------
    # Fine cell i spans [e_{i-1}, e_i] with edges at node midpoints (patch
    # ends at the patch boundary nodes). Coarse cell j spans
    # [x_j − dxf[j−1]/2, x_j + dxf[j]/2]. pickup is kg/m² (per bed area), so
    # the conservative restriction is the overlap-length-weighted mean:
    #   agg[j,k] = Σ_i pickup_fine[i,k] · overlap(i,j) / dxc[j]
    agg = ws.agg
    _aggregate_patch_pickup!(agg, ps.xb, ps.pickup_fractions, n_fine,
                             state.xb, state.dxf, state.dxc, j0, j1, nf)

    if get(ENV, "CSHORE_SWASH_PATCH_DEBUG", "0") == "1"
        js_d = j0 + SWASH_PATCH_SPINUP
        worst = 0.0; jworst = 0; cw = 0.0; aw = 0.0
        for (row, j) in enumerate((j0 + 1):(j1 - 1))
            min(j - js_d, j1 - j) > 0 || continue   # only blended cells
            for k in 1:nf
                d = abs(agg[row, k] - state.pickup_fractions[j, k])
                if d > worst
                    worst = d; jworst = j
                    cw = state.pickup_fractions[j, k]; aw = agg[row, k]
                end
            end
        end
        worst > 1e-12 && @info "swash_patch debug" time=state.time jr j0 j1 jwd_p=ps.jwd jdry_p=ps.jdry jworst offset=jworst-jr coarse=cw agg=aw
    end

    # ---- 7. Blend into the coarse raw pickup ------------------------------
    # 2-cell linear taper at both edges of the replacement window, plus a
    # seaward SPIN-UP MARGIN: the first few patch cells carry the BC-
    # transfer / smoothing-boundary seam (one-sided bslope at the patch's
    # node 1, endpoint-pinned 1-2-1 smoothing), so the coarse pickup is
    # kept there and the fine pickup only blends in landward of
    # j0 + SWASH_PATCH_SPINUP.
    if get(ENV, "CSHORE_SWASH_PATCH_NOBLEND", "0") == "1"
        ws.n_applied += 1
        return nothing
    end
    js = j0 + SWASH_PATCH_SPINUP
    @inbounds for (row, j) in enumerate((j0 + 1):(j1 - 1))
        dmin = min(j - js, j1 - j)
        w = dmin >= 3 ? 1.0 : (dmin <= 0 ? 0.0 : dmin / 3.0)
        w == 0.0 && continue
        for k in 1:nf
            c = state.pickup_fractions[j, k]
            a = agg[row, k]
            # Round-off snap: when the fine-grid value agrees with the
            # coarse one below numerical significance (refine_factor=1, or
            # locally-converged patches), keep the coarse value bit-exact —
            # ulp-level blend perturbations are otherwise amplified by the
            # chaotic morphodynamic feedback over long runs.
            abs(a - c) <= 1e-8 * abs(c) + 1e-12 && continue
            state.pickup_fractions[j, k] = (1.0 - w) * c + w * a
        end
    end

    ws.n_applied += 1
    return nothing
end
