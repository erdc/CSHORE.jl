# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
exner.jl — Exner equation / morphodynamic bed update.

FLOW:
  sedtra!              → per-fraction transport rates `qbx[j,k]`, `qsx[j,k]`
  _apply_supply_factor! → single-application supply-factor guard
  compute_timestep!    → CFL-adaptive `delt` + per-fraction pickup (kg/m², erosion+)
  update_bed_composition! (in composition.jl) → Aeolis port of bed.update,
                          per-fraction mass balance via arrange_layers,
                          infinite-reservoir feed at deepest layer

Pickup convention (Aeolis — `aeolis/bed.py`):
  state.pickup_fractions[j, k] is in **kg/m² per sub-step**, signed with
  **positive = erosion** (mass removed from the active layer) and
  **negative = deposition** (mass added).

Notes:
- CFL dt criterion → `compute_timestep!`
- Per-fraction pickup `(q_prev - q_next) / (2·dx)` → computed here, then
  converted to kg/m² via `× dt × ρs·(1-n)` and sign-flipped to the Aeolis
  convention before being stored in `state.pickup_fractions`.
- FORTRAN's DELZBRW 2nd-order correction, SMOOTH, ADJUST, and limiter
  are NOT carried over — they were stability band-aids for a single-field
  update, and break per-fraction mass balance when applied naively.
==============================================================================#

"""
    ExnerStepResult(delt, iend)

Value returned by `compute_timestep!` — the adaptive sub-step that was
chosen and a flag indicating whether the BC time window has been consumed.
"""
Base.@kwdef struct ExnerStepResult
    delt::Float64
    iend::Bool
end

"""
    compute_timestep!(state, config, l, t_window_end) -> ExnerStepResult

Compute the adaptive CFL-limited sub-step `delt` for the current state and
populate `state.pickup_fractions[j,k]` with the per-fraction transport flux
divergence. Does **not** modify `bed_mass`, `zb`, or `delzb`. The caller
invokes `update_bed_composition!` to apply the per-fraction mass change.

The driver must call `_apply_supply_factor!` after `sedtra!` and before
this function, and set `state.supply_factor_applied = true`.
"""
function compute_timestep!(state::CshoreState, config::CshoreConfig, l::Int,
                            t_window_end::Float64;
                            delt_override::Union{Nothing,Float64}=nothing,
                            raw_pickup_only::Bool=false)
    state.supply_factor_applied ||
        error("supply factor was not applied before compute_timestep!. " *
              "The driver must set state.supply_factor_applied = true after sedtra!. " *
              "(BUG FIX #24: guard against missing supply factor application)")

    jmax_l = state.jmax[l]
    dx  = config.grid.dx          # coarse/background spacing (scalar)
    dxf = state.dxf               # face spacing (== dx on uniform grids)
    dxc = state.dxc               # cell width  (== dx on uniform grids)
    uniform = !is_telescoping(config.grid)
    # Reference spacing for grid-independent smoothing-length -> pass-count
    # conversions n = 2(L/dx_ref)^2. On telescoping grids we use the MEAN face
    # spacing over the domain (documented approximation: the pass count is a
    # global property of the 1-2-1 kernel, whose local footprint follows the
    # local spacing).
    dx_ref = uniform ? dx : sum(view(dxf, 1:(jmax_l - 1))) / (jmax_l - 1)

    q = view(state.q_total, 1:jmax_l)
    zb = view(state.zb, 1:jmax_l, l)

    # ---- Bed phase velocity CB -------------------------------------------
    cb = state.exner_ws.cb; fill!(cb, 0.0)
    cbmax = 0.004
    @inbounds if delt_override === nothing
    for j in 1:jmax_l
        dzbmax = 0.1 * dxc[j]     # local cell width (== 0.1*dx uniform, exact)
        if j == 1
            delq    = q[2] - q[1]
            delzb1  = zb[2] - zb[1]
        elseif j == jmax_l
            delq    = q[j] - q[j - 1]
            delzb1  = zb[j] - zb[j - 1]
        else
            delq    = q[j + 1] - q[j - 1]
            delzb1  = zb[j + 1] - zb[j - 1]
        end
        cb[j] = abs(delzb1) > dzbmax ? delq / delzb1 : 0.0
        dumc = abs(cb[j])
        if dumc > cbmax
            cbmax = dumc
        end
    end
    end # delt_override === nothing

    # ---- Adaptive dt --------------------------------------------------------
    # CFL uses the minimum face spacing over the domain (conservative on
    # telescoping grids; == dx exactly on uniform grids).
    # A swash-patch caller supplies the coarse-grid delt via `delt_override`
    # so the fine-grid pickup uses the SAME sub-step as the coarse Exner
    # update it replaces (the patch never controls the time stepping).
    local delt::Float64
    local iend::Bool
    if delt_override === nothing
        delt = minimum(view(dxf, 1:max(jmax_l - 1, 1))) / cbmax
        # Performance floor (config.min_substep_s): safe with the max_dzb
        # clamp + carry-over debt, which bank any single-step overshoot.
        if config.min_substep_s > 0.0 && delt < config.min_substep_s
            delt = config.min_substep_s
        end
        iend = false
        if state.time + delt ≥ t_window_end
            delt = t_window_end - state.time
            iend = true
        end
        state.delt = delt
    else
        delt = delt_override
        iend = false
    end

    # ==================================================================
    # Face-centered finite-volume Exner update.
    #
    # The FV scheme is locally mass-conservative by construction: each
    # face flux appears with opposite sign at the two cells it
    # separates, so the global Σ pickup over the interior telescopes
    # to (boundary face flux in) − (boundary face flux out).
    # Hardbottom constraints are enforced by clamping OUTFLOW face
    # fluxes at each source cell based on available sand above the
    # thaw front.
    #
    # Sign convention:
    #   • q_node[j, k] = (qbx + qsx) / sporo1 at cell j (m²/s),
    #     positive = landward (toward increasing x).
    #   • q_face[j+1/2, k] = 0.5·(q_node[j, k] + q_node[j+1, k])
    #     is the flux through the face between cells j and j+1,
    #     same sign convention.
    #   • For q_face[j+1/2, k] > 0, SAND LEAVES cell j → pickup[j] ↑.
    #     For q_face[j+1/2, k] < 0, sand enters cell j → pickup[j] ↓.
    #   • Boundary faces j=1/2 and j=jmax+1/2 are pinned to zero
    #     (closed domain).
    # ==================================================================
    ρs = config.sediment.sg * 1000.0
    one_minus_n = 1.0 - config.multifraction.porosity
    mass_per_m = ρs * one_minus_n

    nf = size(state.qbx, 2)
    fill!(view(state.pickup_fractions, 1:jmax_l, :), 0.0)
    if nf ≥ 1
        sporo1 = config.sediment.sporo1

        # --- Step 1: Compute face fluxes for every fraction --------------
        # q_face[f, k] for f=1..n_faces lives between cells f and f+1.
        # The exterior faces (left of cell 1 and right of cell jmax)
        # are implicitly zero — a closed-domain BC.
        #
        # The decay-padding flat-extrapolation in sedtra! is only meant
        # to stabilize the wave solver. Face fluxes outside the wave-
        # active zone are zeroed so they contribute no divergence to
        # boundary cells.
        n_faces = jmax_l - 1
        q_face = state.exner_ws.q_face
        @inbounds for k in 1:nf, f in 1:n_faces
            q_face[f, k] = 0.0
        end

        # Asymmetric boundary conditions:
        #
        #   • SEAWARD BOUNDARY (x=0): open. Face fluxes in the
        #     decay-padding region (faces 1..jdecay-1) are set to
        #     `q_face[jdecay]` — the wave-active flux value at the
        #     edge of the active zone. This gives the flat-extrap
        #     region zero divergence (constant q) and eliminates the
        #     step discontinuity at the jdecay face. Physically, this
        #     represents an unlimited offshore sand reservoir.
        #
        #   • LANDWARD BOUNDARY (x=L): closed. Face fluxes past the
        #     runup node (faces jr..n_faces) are zero. This prevents
        #     the dry upland from receiving wave-driven transport.
        decayl_m = min(state.xb[state.jswl[l]] / 4.0,
                        2.0 * state.wt[1] * state.cp[1])
        # Guard against NaN/Inf in cp[1] on fine grids (see transport.jl).
        # Length -> node-count conversion: legacy round() semantics on uniform
        # grids (bit-identity); coordinate lookup on telescoping grids.
        jdecay = if state.jdecay_override > 0
            # Swash-patch mode: no seaward decay padding (node 1 is a
            # mid-profile BC node, not the offshore boundary).
            state.jdecay_override
        elseif uniform
            max(1, round(Int, (isfinite(decayl_m) ? decayl_m : 2.0) / dx))
        else
            dl = isfinite(decayl_m) ? decayl_m : 2.0
            max(1, searchsortedlast(view(state.xb, 1:jmax_l), state.xb[1] + dl))
        end
        jr_l = state.jr

        # Step 1a: Compute face fluxes from the wave-active zone through the
        # swash zone. Whenever an active swash zone exists (state.jdry > jr,
        # state.jwd > 0), extend the face-flux domain to jdry so the Exner
        # equation sees the swash transport divergence — sedtra! + tranwd!
        # have already populated the swash bedload / suspended flux fields
        # regardless of iover (commit 2cec344 decoupled the two). Previously
        # this gate was `iover == 1`, which silently discarded swash
        # transport divergence on the default iover=0 path, freezing the
        # upper-swash bed.
        f_lo = jdecay
        f_hi_base = jr_l - 1
        if state.jdry > jr_l && state.jwd > 0
            f_hi_base = state.jdry - 1
        end
        f_hi = min(n_faces, f_hi_base)
        @inbounds for k in 1:nf
            for f in f_lo:f_hi
                q_here = (state.qbx[f, k]     + state.qsx[f, k])     / sporo1
                q_next = (state.qbx[f + 1, k] + state.qsx[f + 1, k]) / sporo1
                q_face[f, k] = 0.5 * (q_here + q_next)
            end
        end

        # Step 1b: Seaward boundary condition.
        #
        #   FIELD (ilab=0): open BC — extend q_face[jdecay] leftward
        #   through the decay-padding region so the flat-extrapolated
        #   zone has zero divergence and there is no artificial step at
        #   the active-zone edge.
        #
        #   LAB (ilab=1): closed BC — seaward face fluxes stay at zero.
        #   A laboratory flume is a closed system; no sediment crosses
        #   the offshore boundary.
        if f_lo > 1 && f_lo <= n_faces
            if config.options.ilab == 0
                # Field: open seaward BC
                @inbounds for k in 1:nf
                    q_edge = q_face[f_lo, k]
                    for f in 1:(f_lo - 1)
                        q_face[f, k] = q_edge
                    end
                end
            end
            # Lab (ilab=1): faces 1..f_lo-1 remain zero — closed BC.
        end

        # Step 1c: Landward closed BC — faces past the runup node
        # stay at zero (already initialized). Nothing to do.

        # --- Smoothing pass on face fluxes (1-2-1 stencil) ----------------
        # Damps short-wavelength Gibbs oscillation that the explicit
        # central-difference divergence can excite near sharp features
        # (bar crest, surf-zone edge). Applied to interior faces only;
        # boundary-adjacent faces are left alone so the conservation
        # invariant at j=1 and j=jmax stays exact.
        #
        # Three passes instead of one because a single 1-2-1 pass is
        # marginally sub-critical for the ±195-m/cell oscillation mode
        # that develops at the seaward edge of a long-duration
        # multifraction simulation. Three passes is still O(dx²)
        # accurate and mass-conservative, just with a stronger
        # high-frequency kill.
        # Optional disable for f06999d face-flux smoother (and its wet-zone /
        # closed-BC gating). Set ENV["CSHORE_DISABLE_FACE_SMOOTHER"] = "1"
        # to skip this pass entirely. Useful for bisecting regressions
        # that look like upper-swash transport suppression.
        face_smoother_on = get(ENV, "CSHORE_DISABLE_FACE_SMOOTHER", "0") != "1"
        n_face_smooth = smoothing_passes(
            config.multifraction.face_flux_smoothing_length, dx_ref,
            config.multifraction.n_face_flux_smooth)
        if face_smoother_on && n_face_smooth > 0 && nf >= 1 && n_faces >= 3
            tmp = state.exner_ws.tmp_face
            # Wet-zone gating with Neumann substitution at the swash edge:
            # smoothing still fires on every interior face, but when one of
            # its 1-2-1 neighbours is "dry" (flanking cells both dry, i.e.
            # both pwet < pw_thresh) we substitute tmp[f] in place of the
            # dry neighbour's value. This preserves the oscillation-
            # suppressing stencil in the wet swash zone without smearing
            # zero-valued dry-side fluxes into the active band.
            pw_thresh = 0.01
            face_wet = Vector{Bool}(undef, n_faces)
            # Face-wet test: OR-rule (max). A face is eligible for smoothing
            # if either bounding cell is wet — this keeps the wet swash
            # edge under the smoothing kernel where it gets the damping
            # that prevents grid-scale oscillations from causing scour.
            @inbounds for f in 1:n_faces
                pw_l = (f >= 1)            ? state.pwet[f]     : 0.0
                pw_r = (f + 1 <= jmax_l)   ? state.pwet[f + 1] : 0.0
                face_wet[f] = (max(pw_l, pw_r) > pw_thresh)
            end

            # The CLOSED-BC boundary faces (landward of the active swash
            # zone) must stay at exactly zero so Σ pickup over the wet
            # cells telescopes correctly. Step 1c initialised them to 0,
            # but the OR-rule above would happily smooth them with the
            # last wet face's flux, producing a leak past the swash edge
            # and a corresponding mass injection. We mark them and skip
            # them in the smoothing loop. The neighbouring wet face still
            # *reads* their zero value through the kernel — that's what
            # provides the desired damping at the swash edge.
            #
            # f_hi is the last face that received an active flux value
            # from Step 1a (= jdry-1 if iover=1 active, jr_l-1 otherwise).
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
                        # Don't pollute closed-BC boundary faces — they
                        # must stay at the exactly-zero value that Step 1c
                        # set, so the bed-mass conservation Σ pickup = 0
                        # holds.
                        face_is_landward_bc[f] && continue
                        # Substitution rules:
                        #   - active wet face (not landward BC): read its
                        #     smoothed value tmp[f±1].
                        #   - landward BC face (0-pinned): use Neumann
                        #     SELF-substitution tmp[f]. This keeps the
                        #     kernel weights summing to 1 (no artificial
                        #     edge damping that would distort the swash-
                        #     leading-edge transport pattern), while still
                        #     leaving the boundary face value untouched
                        #     at its 0 closed-BC value.
                        #   - dry interior face: Neumann self.
                        # NB: never name these `l` / `r` — they shadow the
                        # outer `l::Int` line-index parameter and break
                        # state.hp[j, l] indexing with isedav != 0.
                        q_l = (face_wet[f - 1] && !face_is_landward_bc[f - 1]) ?
                              tmp[f - 1] : tmp[f]
                        q_r = (face_wet[f + 1] && !face_is_landward_bc[f + 1]) ?
                              tmp[f + 1] : tmp[f]
                        q_face[f, k] = 0.25 * q_l + 0.5 * tmp[f] + 0.25 * q_r
                    end
                end
            end
        end

        # --- Reflection at steep faces (config.face_reflect) --------------
        # Scales the FACE FLUXES near a steep dry face by (1 − Kr²), Kr from
        # surf similarity (Battjes 1974):
        #   ξ = tanβ_face / sqrt(Hrms/L0),  Kr = min(coef·ξ², kr_max).
        # A steep scarp re-radiates most incident energy, so only (1 − Kr²)
        # of the transport capacity survives near the wall. Applied to q_face
        # BEFORE the divergence → mass-conservative by construction
        # (telescoping). Influence tapers over n_influence faces seaward.
        # See FaceReflectConfig. nothing = off (original behavior).
        fr_cfg = config.face_reflect
        if fr_cfg !== nothing
            jr_refl = state.jr
            if jr_refl >= 2 && jr_refl < jmax_l - 1
                tanb = 0.0
                @inbounds for j in jr_refl:min(jr_refl + 3, jmax_l - 1)
                    s = (state.zb[j + 1, l] - state.zb[j, l]) / dxf[j]
                    tanb = max(tanb, s)
                end
                if tanb > fr_cfg.slope_thresh
                    tp_now = config.boundary.tpbc[clamp(state.itime, 1,
                                 length(config.boundary.tpbc))]
                    L0 = 9.81 * tp_now^2 / (2π)
                    hr_wall = max(state.hrms[jr_refl], 1e-3)
                    xi = tanb / sqrt(hr_wall / L0)
                    kr = min(fr_cfg.coef * xi^2, fr_cfg.kr_max)
                    fac_base = 1.0 - kr^2
                    n_infl = fr_cfg.n_influence
                    @inbounds for m in 0:(n_infl - 1)
                        f = jr_refl - m           # face f = between cells f, f+1
                        (f >= 1 && f <= n_faces) || continue
                        wgt = 1.0 - m / n_infl    # 1 at wall face → 0 seaward
                        fac = 1.0 - wgt * (1.0 - fac_base)
                        for k in 1:nf
                            q_face[f, k] *= fac
                        end
                    end
                end
            end
        end

        # --- Cap-as-timestep refinement (config.dzb_dt_control) -----------
        # Fold max_dzb_per_step into the sub-step: delt ≤ cap / max bed-
        # change rate, computed from the assembled (pre-authorizer) face-
        # flux divergence. With the cap in delt, the composition-layer
        # clip+debt path should never bind (debt ≈ 0) and shrinking the
        # cap is genuine dt-refinement with a continuum limit — unlike
        # clip-and-bank, whose deferred repayments are sequence-dependent.
        # Runs BEFORE the Step-2 authorizers, which scale q_face using the
        # final delt. Skipped for the swash-patch caller (delt_override):
        # the patch must reuse the coarse-grid sub-step.
        if config.dzb_dt_control && delt_override === nothing &&
           isfinite(config.max_dzb_per_step)
            max_rate = 0.0
            @inbounds for j in 1:jmax_l
                div_j = 0.0
                for k in 1:nf
                    qR = j <= n_faces ? q_face[j, k] : 0.0
                    qL = j >= 2      ? q_face[j - 1, k] : 0.0
                    div_j += qR - qL
                end
                r = abs(div_j) / dxc[j]        # bed-change rate (m/s)
                r > max_rate && (max_rate = r)
            end
            if max_rate > 0.0
                delt_cap = config.max_dzb_per_step / max_rate
                # min_substep_s performance floor still wins (the clip+debt
                # safety net absorbs the overshoot in that regime).
                if config.min_substep_s > 0.0 && delt_cap < config.min_substep_s
                    delt_cap = config.min_substep_s
                end
                if delt_cap < delt
                    delt = delt_cap
                    iend = false
                    if state.time + delt ≥ t_window_end
                        delt = t_window_end - state.time
                        iend = true
                    end
                    state.delt = delt
                end
            end
        end

        # --- Step 2: Hardbottom limiter on outflow face fluxes -----------
        # For each cell j, compute the total mass that would leave
        # through its two faces in the current sub-step. If that exceeds
        # the available sand above the hardbottom, scale down ALL the
        # cell's outflowing face fluxes (per-fraction and per-face)
        # by a common factor so the cell can't over-erode.
        #
        # Each face's source cell is unambiguous given the sign of its
        # total transport (summed over fractions):
        #   q_face[f, k] > 0 → source = cell f (left of face)
        #   q_face[f, k] < 0 → source = cell f+1 (right of face)
        # We limit per fraction so mixed-sign fraction distributions
        # (coarse landward, fines seaward) stay physical.
        #
        # No-op when isedav == 0 (hp = +Inf everywhere).
        if config.options.isedav != 0
            # Accumulate outflow (in kg/m, per cell) over both faces.
            # The limit is on total bed mass above the hardbottom, not
            # per fraction; fractions are then scaled uniformly (composition preserved).
            cell_out = state.exner_ws.cell_out; fill!(cell_out, 0.0)
            @inbounds for k in 1:nf
                for f in 1:n_faces
                    q = q_face[f, k]
                    if q > 0
                        # Outflow from cell f
                        cell_out[f] += q
                    elseif q < 0
                        # Outflow from cell f+1
                        cell_out[f + 1] += -q
                    end
                end
            end
            # `cell_out[j]` is in m²/s (outflow transport rate).
            # Convert to the EROSION DEPTH it implies during `delt`:
            # depth = q·dt / dxc[j] (m), compared against the available
            # thickness hp[j] (m). The historical form omitted the /dxc —
            # dimensionally an implicit 1 m cell width — which at dx=5
            # let 5× the available sand leave before the limiter fired,
            # forcing the downstream hp-cap/ADJUST/redistribute cascade
            # (and its mass drift) to do the real enforcement.
            # Substrate cap for exact_mass without a hardbottom (Option A,
            # supply-cap branch — 2026). When zb_hard = -Inf the legacy
            # convention treats sediment as an infinite reservoir (hp = Inf,
            # authorizer skipped), which lets runaway erosion mint mass at
            # the Step-7 reservoir feed. In exact_mass we instead cap outflow
            # at the physical bed_mass thickness so face fluxes never over-
            # draw the actual substrate. See composition.jl:489 for the paired
            # gate that disables the reservoir feed under the same condition.
            nlayers_bm = size(state.bed_mass, 2)
            @inbounds for j in 1:jmax_l
                hp_j = state.hp[j, l]
                if hp_j == Inf
                    if config.exact_mass
                        substrate_m = 0.0
                        for il in 1:nlayers_bm, kbm in 1:nf
                            substrate_m += state.bed_mass[j, il, kbm]
                        end
                        hp_j = substrate_m / mass_per_m
                    else
                        continue   # legacy: no constraint
                    end
                end
                mass_out = cell_out[j] * delt * mass_per_m / dxc[j]
                # exact_mass: authorize against hp NET of pending dzb_debt.
                # The max_dzb limiter applies erosion lazily (banked as
                # negative debt) while zb — and therefore hp — hasn't
                # dropped yet, so successive sub-steps would re-authorize
                # outflow the cell has already committed. That over-issue
                # is what the floor guard later forgives (= minted mass).
                hp_auth = config.exact_mass ?
                          max(0.0, hp_j + state.dzb_debt[j, l]) : hp_j
                mass_avail = hp_auth * mass_per_m
                if mass_out > mass_avail && mass_out > 0
                    scale = mass_avail / mass_out
                    # Scale every OUTFLOWING face flux from this cell.
                    for k in 1:nf
                        if j <= n_faces
                            # Right face of cell j is face index j (f=j)
                            if q_face[j, k] > 0
                                q_face[j, k] *= scale
                            end
                        end
                        if j >= 2
                            # Left face of cell j is face index j-1
                            if q_face[j - 1, k] < 0
                                q_face[j - 1, k] *= scale
                            end
                        end
                    end
                end
            end

            # (No inflow authorizer: earlier supply-cap revisions capped
            # inflow at the nlayers×mx Case-2 threshold, but the per-cell
            # projection is structurally non-convergent — scaling cell j's
            # inflow re-raises its neighbor's net inflow indefinitely.
            # The Case-2 deposit swallowing is instead fixed conservatively
            # in composition.jl via `dm_extra`: the composition bookkeeping
            # proceeds unchanged and the swallowed deposit is credited back
            # to the Step-9 zb update.)

            # exact_mass: PER-FRACTION outflow limiter.
            # The total-hp scaling above bounds geometric availability, but
            # a single fraction can still over-draw its own bed stock —
            # downstream that fires the composition-layer geom-guard/Pass-3
            # cascade, which repairs dm[j] locally and MINTS mass. Capping
            # the fraction's outflow at the face level is exactly
            # conservative (the downstream cell just receives less).
            #
            # Restricted to cells within one layer_thickness of the
            # hardbottom — elsewhere the Step-7 deep-reservoir feed keeps
            # per-fraction stock effectively unbounded (moving-window
            # bookkeeping; see composition.jl Step 7).
            if config.exact_mass
                nlayers_hb = size(state.bed_mass, 2)
                layer_h_hb = config.multifraction.layer_thickness
                @inbounds for j in 1:jmax_l
                    hp_j = state.hp[j, l]
                    (isfinite(hp_j) && hp_j < layer_h_hb) || continue
                    for k in 1:nf
                        out_k = 0.0
                        if j <= n_faces && q_face[j, k] > 0
                            out_k += q_face[j, k]
                        end
                        if j >= 2 && q_face[j - 1, k] < 0
                            out_k += -q_face[j - 1, k]
                        end
                        out_k > 0 || continue
                        need_k = out_k * delt * mass_per_m / dxc[j]
                        avail_k = 0.0
                        for il in 1:nlayers_hb
                            avail_k += state.bed_mass[j, il, k]
                        end
                        if need_k > avail_k
                            sc = max(avail_k, 0.0) / need_k
                            if j <= n_faces && q_face[j, k] > 0
                                q_face[j, k] *= sc
                            end
                            if j >= 2 && q_face[j - 1, k] < 0
                                q_face[j - 1, k] *= sc
                            end
                        end
                    end
                end
            end
        end

        # --- Step 3: Divergence of face fluxes → pickup ------------------
        # Legacy: Neumann BC at the boundary cells — ghost exterior face
        # flux equals the adjacent interior-edge face flux, so
        # pickup[1] = pickup[jmax] = 0 exactly. This is an OPEN boundary:
        # whatever crosses face 1 exchanges with an implicit infinite
        # reservoir, so Σ pickup ≠ 0 by that amount (the zero-mean ADJUST
        # later forces Σ = 0 anyway, smearing the exchange over the domain).
        #
        # exact_mass: CLOSED boundary — the ghost exterior fluxes are zero
        # and the boundary cells receive their true divergence. The seaward
        # cell becomes an explicit reservoir (its bed rises/falls with the
        # padding through-flux) and Σ pickup telescopes to zero EXACTLY.
        # OPEN seaward boundary under exact_mass: instead of pinning the
        # exterior face at j=1/2 to zero (closed), let it carry the
        # first interior face flux (zero-gradient extrapolation), so
        # sediment moving seaward actually LEAVES the domain. The budget
        # stays exact — the departing volume is accumulated in
        # state.sed_export_seaward rather than being silently dropped —
        # giving machine-precision accounting WITH physical export.
        # Open seaward face with exact accounting: conservative scheme +
        # open boundary. (Under :original the openness comes from skipping
        # the ADJUST instead — no exterior-face change needed.)
        open_seaward = config.sediment_scheme === :conservative &&
                       config.seaward_sediment === :open
        @inbounds for k in 1:nf
            if open_seaward
                # exterior face = q_face[1] -> zero divergence at cell 1
                state.pickup_fractions[1, k] = 0.0
                state.pickup_fractions[jmax_l, k] =
                    -q_face[n_faces, k] / dxc[jmax_l] * delt * mass_per_m
                # Volume flux through a face is q_face*delt (m³/m): q_face
                # already carries the /sporo1 conversion from sedtra!, and
                # pickup/mass_per_m returns bulk bed thickness, so no extra
                # porosity factor belongs here. q>0 is landward, so seaward
                # export is -q_face[1] (negative values = import).
                state.sed_export_seaward += -q_face[1, k] * delt
            elseif config.exact_mass
                state.pickup_fractions[1, k] =
                    q_face[1, k] / dxc[1] * delt * mass_per_m
                state.pickup_fractions[jmax_l, k] =
                    -q_face[n_faces, k] / dxc[jmax_l] * delt * mass_per_m
            else
                # Boundary cells: Neumann (zero divergence)
                state.pickup_fractions[1, k] = 0.0
                state.pickup_fractions[jmax_l, k] = 0.0
            end
            # Interior cells: standard two-face divergence
            for j in 2:(jmax_l - 1)
                div_j = (q_face[j, k] - q_face[j - 1, k]) / dxc[j]
                state.pickup_fractions[j, k] = div_j * delt * mass_per_m
            end
        end

        # (Reflection-at-steep-faces scaling now applied to q_face upstream,
        #  before Step 2 — mass-conservative by construction.)


        # Mass-ledger stage probes (CSHORE_MASS_LEDGER=1): Σpickup·dxc/mpm at
        # each pipeline stage, to localize non-conservation.
        _pk_vol() = begin
            s = 0.0
            @inbounds for j in 1:jmax_l, k in 1:nf
                s -= state.pickup_fractions[j, k] * state.dxc[j]
            end
            s / mass_per_m
        end
        _ledger_on() && _ledger_add!("pk_raw", _pk_vol())
        # --- Swash-patch early exit / hook --------------------------------
        # raw_pickup_only=true (patch-local call): the fine-grid pickup is
        # complete after the raw divergence — the smoothing / ADJUST /
        # hardbottom-redistribute machinery runs exactly once, on the COARSE
        # grid, after the patch pickup has been blended in.
        if raw_pickup_only
            state.supply_factor_applied = false
            return ExnerStepResult(delt=delt, iend=iend)
        end
        # Coarse-grid call with an active swash patch: re-compute the wave
        # march + wetdry + sedtra on a fine local grid around state.jr and
        # replace the raw pickup inside the patch interior (conservative
        # aggregation, 2-cell blend taper). Everything downstream (Step 3b
        # smoothing, ADJUST, hardbottom redistribute, Exner/thermal/
        # diffusion) is unchanged and runs on the coarse grid.
        _prev_pk = _ledger_on() ? _pk_vol() : 0.0
        if config.swash_patch !== nothing
            _apply_swash_patch_pickup!(state, config, l, delt)
        end

        _ledger_on() && _ledger_add!("pk_after_patch", _pk_vol() - _prev_pk)
        _prev_pk = _ledger_on() ? _pk_vol() : 0.0
        # --- Step 3b: Smooth pickup field --------------------------------
        # 1-2-1 passes on the pickup field kill the 2Δx mode that the
        # divergence stencil can re-introduce after the face-flux
        # smoothing. Globally mass-conservative under uniform smoothing,
        # but locally non-conservative when per-cell hardbottom limits
        # apply (isedav != 0). Two mitigations:
        #
        #   1. SKIP cells whose hp budget is too small to accept a typical
        #      kernel push. Their pickup stays at the Step-2 face-flux-
        #      limited value (which IS within budget by construction),
        #      and neighbours use Neumann self-substitution when the
        #      kernel would otherwise read the skipped cell. Mass-
        #      conservation: the kernel weights tmp[j-1] and tmp[j+1]
        #      each get an extra 0.25 weight when the inactive cell is
        #      Neumann-sub'd on their respective sides, exactly
        #      compensating for the missing tmp[j] contribution
        #      elsewhere — Σ is preserved.
        #   2. RUN the per-cell redistribute machinery between passes,
        #      to catch any small residual violations that slip past
        #      mitigation 1.
        # Skip Step 3b entirely via MultifractionConfig(pickup_smoother=false)
        # (env CSHORE_DISABLE_PICKUP_SMOOTHER=1 kept as a legacy override).
        # Useful for diagnosing whether smoothing is over-spreading
        # concentrated pickup at the swash edge / bluff toe.
        pickup_smoother_on = config.multifraction.pickup_smoother &&
            get(ENV, "CSHORE_DISABLE_PICKUP_SMOOTHER", "0") != "1"
        n_pickup_smooth = smoothing_passes(
            config.multifraction.pickup_smoothing_length, dx_ref,
            config.multifraction.n_pickup_smooth)
        if pickup_smoother_on && n_pickup_smooth > 0 && jmax_l >= 3
            tmp2 = state.exner_ws.tmp_pick
            pw_thresh = 0.01

            # Per-cell smoothing weight w[j] ∈ [0, 1]. A weight of 1 is
            # standard 1-2-1 smoothing; 0 disables smoothing for that
            # cell entirely. Linearly interpolated between two hp
            # thresholds:
            #   hp ≥ hp_full  → w = 1 (full smoothing)
            #   hp ≤ hp_none  → w = 0 (no smoothing)
            #   in between    → w = (hp − hp_none) / (hp_full − hp_none)
            #
            # The kernel uses FACE-SHARED weights min(w_j, w_{j±1}) so
            # adjacent cells exchange the SAME amount of mass across
            # their shared face — this is what preserves global Σ in the
            # presence of varying smoothing strength. The hard-skip
            # version of this fix (w binary 0/1) created an abrupt
            # discontinuity in smoothing strength at the swash edge that
            # produced visible edge artefacts; the soft transition fixes
            # those while still keeping smoothing weak enough at low-hp
            # cells that violation rates stay manageable.
            hp_full = 1e-2          # 1 cm — full smoothing above this
            hp_none = 1e-3          # 1 mm — no smoothing below this
            w = state.exner_ws.w
            # IMPORTANT: do NOT gate smoothing on `pwet`. The OLD reference
            # code applies the 1-2-1 pickup smoothing unconditionally to
            # every cell, and that's how erosion DIFFUSES from wet cells
            # past the runup limit into the adjacent dry bluff cells.
            # Without this dry-side spreading, the wet/dry interface gets
            # pinned by an accretion sink (positive face-flux divergence
            # at j=jr, no offsetting smoothing) and the bluff fails to
            # retreat under sustained storm forcing — observed as the
            # "saturating retreat" failure mode. Hardbottom-aware
            # downweighting (hp < hp_full → reduced w) is preserved to
            # avoid over-eroding thin-sediment-cover nodes.
            @inbounds for j in 1:jmax_l
                if config.options.isedav == 0
                    w[j] = 1.0
                    continue
                end
                hp_j = state.hp[j, l]
                if !isfinite(hp_j) || hp_j >= hp_full
                    w[j] = 1.0
                elseif hp_j <= hp_none
                    w[j] = 0.0
                else
                    w[j] = (hp_j - hp_none) / (hp_full - hp_none)
                end
            end

            # --- Optional wet-gating (MultifractionConfig.pickup_wetgate) --
            # Zero the smoother weight for DRY cells (pwet < pw_thresh) beyond
            # a small buffer past the landward-most wet cell. Keeps the
            # legitimate few-cell interface regularization in the wet/swash
            # zone but blocks the (unphysical) spreading of pickup into the
            # dry bluff face. (env CSHORE_PICKUP_WETGATE=1 kept as a legacy
            # override.) Default false = original behavior.
            if config.multifraction.pickup_wetgate ||
               get(ENV, "CSHORE_PICKUP_WETGATE", "0") == "1"
                wetgate_buffer = 2
                jwet_max = 0
                @inbounds for j in 1:jmax_l
                    if state.pwet[j] >= pw_thresh
                        jwet_max = j
                    end
                end
                cutoff = jwet_max + wetgate_buffer
                @inbounds for j in 1:jmax_l
                    if j > cutoff
                        w[j] = 0.0
                    end
                end
            end

            # Smooth all fractions in lockstep PER PASS so the per-cell
            # hardbottom-aware redistribute (which sees the TOTAL across
            # fractions) can run after each pass.
            #
            # MASS CONSERVATION ON NON-UNIFORM GRIDS: pickup is a DENSITY
            # (kg/m² per sub-step). The 1-2-1 kernel conserves Σ(values),
            # but the physically conserved quantity is Σ(pickup·dxc). On a
            # uniform grid these coincide; across telescoping dx-transitions
            # exchanging density between cells of different widths
            # creates/destroys sediment (measured: +100…+590 m³/m over
            # 0.75 yr at dx_fine=1…0.25). Fix: on non-uniform grids the
            # kernel operates on MASS per cell (pickup·dxc) and converts
            # back. The uniform path is kept verbatim for bit-identity.
            nonuni_smooth = is_telescoping(config.grid)
            for pass in 1:n_pickup_smooth
                @inbounds for k in 1:nf
                    if nonuni_smooth
                        for j in 1:jmax_l
                            tmp2[j] = state.pickup_fractions[j, k] * state.dxc[j]
                        end
                    else
                        for j in 1:jmax_l
                            tmp2[j] = state.pickup_fractions[j, k]
                        end
                    end
                    for j in 2:(jmax_l - 1)
                        # Skip entirely-no-smooth cells. For partial-w
                        # cells we still apply the kernel — just with
                        # face-shared weights.
                        w[j] > 0.0 || continue
                        # Face-shared kernel weights — guarantees that
                        # the mass cell j sends across its left face
                        # equals the mass cell j-1 receives. Σ is
                        # preserved under varying w_j.
                        wL = min(w[j], w[j - 1])
                        wR = min(w[j], w[j + 1])
                        # Kernel: (1 − 0.25 wL − 0.25 wR) on self,
                        # 0.25 wL on left, 0.25 wR on right. Sums to 1.
                        smoothed =
                            (1.0 - 0.25 * wL - 0.25 * wR) * tmp2[j] +
                            0.25 * wL * tmp2[j - 1] +
                            0.25 * wR * tmp2[j + 1]
                        state.pickup_fractions[j, k] = nonuni_smooth ?
                            smoothed / state.dxc[j] : smoothed
                    end
                end
                # Catch the residual after each pass.
                if config.options.isedav != 0 &&
                   get(ENV, "CSHORE_DISABLE_HARDBOTTOM_REDISTRIBUTE", "0") != "1"
                    _redistribute_pickup_for_hardbottom!(state, config, l, delt,
                                                          mass_per_m, jmax_l, nf)
                end
            end
        end

        _ledger_on() && _ledger_add!("pk_after_smooth", _pk_vol() - _prev_pk)
        _prev_pk = _ledger_on() ? _pk_vol() : 0.0

        # --- Step 3c: hp-budget cap on NET divergence ---------------------
        # Step 2 caps each cell's OUTFLOW faces, but net erosion at a cell
        # also arrives through gradients of NEIGHBOUR fluxes across its
        # shared faces. At hp≈0 cells (scour floor / frozen substrate) that
        # digs below the hardbottom and the end-of-substep clamp lifts zb
        # back — injecting mass (ledger-measured: +6,780 m³/m per 12 yr at
        # the −2 m floor). Cap each cell's TOTAL positive pickup at its hp
        # budget; the mass-weighted ADJUST (Step 4) restores the global Σ.
        # exact_mass: SKIPPED — the cap breaks Σ pickup and relies on the
        # ADJUST to re-close it; over-erosion at hp≈0 cells is instead
        # forgiven by the floor guard in update_bed_composition! (Step 9),
        # which under exact_mass is a rounding-scale backstop because the
        # depth-correct Step 2 face limiter already bounds outflow.
        if config.options.isedav != 0 && !config.exact_mass
            @inbounds for j in 2:(jmax_l - 1)
                hpj = state.hp[j, l]
                isfinite(hpj) || continue
                budget = max(hpj, 0.0) * mass_per_m
                tot = 0.0
                for k in 1:nf
                    pjk = state.pickup_fractions[j, k]
                    pjk > 0.0 && (tot += pjk)
                end
                if tot > budget
                    sc = budget / max(tot, 1e-300)
                    for k in 1:nf
                        if state.pickup_fractions[j, k] > 0.0
                            state.pickup_fractions[j, k] *= sc
                        end
                    end
                end
            end
        end
        _ledger_on() && _ledger_add!("pk_after_hpcap", _pk_vol() - _prev_pk)
        _prev_pk = _ledger_on() ? _pk_vol() : 0.0
        # --- Step 4: Zero-mean ADJUST over nonzero-pickup cells ----------
        # Enforces Σ pickup = 0 by subtracting the per-fraction mean
        # from cells whose pickup is not identically zero. Zero-pickup
        # cells (flat-extrapolated regions) are excluded so the
        # correction doesn't create phantom erosion in physically
        # inactive zones.
        # On non-uniform grids the conserved quantity is Σ(pickup·dxc), so
        # the subtracted mean must be MASS-weighted: m̄ = Σ(p·dxc)/Σ(dxc)
        # over the nonzero cells; then Σ((p−m̄)·dxc) = 0 exactly. Uniform
        # path unchanged (bit-identity).
        # exact_mass: SKIPPED — Σ pickup is already exactly zero by
        # construction (closed boundaries + pure flux divergence), so the
        # ADJUST would only smear boundary/patch through-flux over the
        # domain as phantom erosion/deposition.
        eps_pk = 1e-30
        min_cells_for_adjust = 50  # skip ADJUST on tiny domains
        nonuni_adj = is_telescoping(config.grid)
        # Gated by config.mass_adjust (false => open seaward boundary)
        # and skipped entirely under exact_mass (already closed).
        @inbounds for k in ((config.exact_mass || !config.mass_adjust) ? (1:0) : (1:nf))
            s = 0.0
            wsum = 0.0
            cnt = 0
            for j in 2:(jmax_l - 1)
                if abs(state.pickup_fractions[j, k]) < eps_pk
                    continue
                end
                if nonuni_adj
                    s += state.pickup_fractions[j, k] * state.dxc[j]
                    wsum += state.dxc[j]
                else
                    s += state.pickup_fractions[j, k]
                end
                cnt += 1
            end
            if cnt >= min_cells_for_adjust
                mean_k = nonuni_adj ? s / wsum : s / cnt
                if mean_k != 0.0
                    for j in 2:(jmax_l - 1)
                        if abs(state.pickup_fractions[j, k]) < eps_pk
                            continue
                        end
                        state.pickup_fractions[j, k] -= mean_k
                    end
                end
            end
        end

        _ledger_on() && _ledger_add!("pk_after_adjust", _pk_vol() - _prev_pk)
        _prev_pk = _ledger_on() ? _pk_vol() : 0.0
        # --- Step 5: Hardbottom-aware redistribution (when isedav != 0) ---
        # The face-flux limiter at Step 2 enforces per-cell hardbottom on
        # the RAW divergence. But the subsequent 1-2-1 smoothing of pickup
        # (Step 3b) and the ADJUST (Step 4) are globally mass-conservative
        # but NOT locally hardbottom-aware: they can push individual
        # cells' net erosion above their hp budget. We re-clamp per cell
        # and redistribute the spillover to nearest wet neighbors that
        # have spare capacity, preserving Σ pickup and per-fraction sign.
        # Iterates until no cell violates the constraint or we hit a
        # safety cap (3 passes — 1-2-1's footprint converges fast).
        # exact_mass: redistribute + final ADJUST skipped — nothing upstream
        # (no smoothing, no hp-cap, no Step-4 ADJUST) has perturbed the
        # face-limited divergence, so there is nothing to re-clamp; the
        # composition floor guard remains as a rounding-scale backstop.
        if config.options.isedav != 0 && !config.exact_mass &&
           get(ENV, "CSHORE_DISABLE_HARDBOTTOM_REDISTRIBUTE", "0") != "1"
            _redistribute_pickup_for_hardbottom!(state, config, l, delt,
                                                  mass_per_m, jmax_l, nf)

            # --- Step 6: Final exact ADJUST after redistribute -----------
            # The redistribute "restore-original" rescue path (when both
            # neighbours are saturated) is locally Σ-preserving by
            # construction, but tiny floating-point residuals can build
            # up across many BC sub-steps and many cells, manifesting
            # as a small profile-wide mass-balance drift over long runs.
            # One more pass of the zero-mean ADJUST (same machinery as
            # Step 4) wipes the residual exactly. Cheap.
            # MASS CONSERVATION ON NON-UNIFORM GRIDS: like Step 4, this final
            # wipe must zero Σ(pickup·dxc), not Σ(pickup) — the count-mean
            # version re-breaks mass across telescoping dx-transitions
            # (measured: +652 m³/m per 0.75 yr — THE dominant telescoped
            # leak; it undid the mass-weighted Step 4 one screen up).
            # Also gated by mass_adjust: with an open seaward boundary the
            # net flux is physical and must NOT be wiped.
            @inbounds for k in (config.mass_adjust ? (1:nf) : (1:0))
                s2 = 0.0
                w2 = 0.0
                cnt2 = 0
                for j in 2:(jmax_l - 1)
                    if abs(state.pickup_fractions[j, k]) < eps_pk
                        continue
                    end
                    if nonuni_adj
                        s2 += state.pickup_fractions[j, k] * state.dxc[j]
                        w2 += state.dxc[j]
                    else
                        s2 += state.pickup_fractions[j, k]
                    end
                    cnt2 += 1
                end
                if cnt2 >= min_cells_for_adjust && s2 != 0.0
                    mean2_k = nonuni_adj ? s2 / w2 : s2 / cnt2
                    for j in 2:(jmax_l - 1)
                        if abs(state.pickup_fractions[j, k]) < eps_pk
                            continue
                        end
                        state.pickup_fractions[j, k] -= mean2_k
                    end
                end
            end
        end

        # The combination of Step 2 (face-flux limit) + Step 5
        # (post-smoothing redistribution) guarantees:
        #   (a) mass conservation across any interior cell pair,
        #   (b) no cell can erode past its available sand above the hardbottom,
        #   (c) the global Σ pickup equals the net boundary-face flux (zero
        #       for pinned boundaries).
    end

    # Reset supply-factor flag — the caller must re-apply supply factor
    # before the next sub-step.
    state.supply_factor_applied = false

    _ledger_on() && _ledger_add!("pk_final", _pk_vol())
        return ExnerStepResult(delt=delt, iend=iend)
end

"""
    _redistribute_pickup_for_hardbottom!(state, config, l, delt, mass_per_m,
                                          jmax_l, nf)

Iterative per-cell hardbottom-aware redistribution of `pickup_fractions`.

For each cell whose total per-fraction erosion exceeds the available sand
above the hardbottom (`hp[j] * mass_per_m / delt`), scale down each cell's
**positive (erosional)** per-fraction picks uniformly, then deposit the
spilled mass into the nearest wet neighbours (j-1 and j+1) that have spare
capacity, preserving per-fraction sign. Cells with `hp = +Inf` (no
hardbottom) are unconstrained.

The procedure preserves:
  - Σ_j pickup_fractions[j, k] for each fraction k (no mass lost or gained),
  - per-cell `Σ_k pickup_fractions[j, k] * delt ≤ hp[j] * mass_per_m`,
  - the depositional (negative) per-fraction values at every cell (only
    erosional values are scaled).

Iterates up to `max_passes`; a 1-2-1 smoothing footprint typically
converges in 1-2 passes so the cap is mostly defensive.
"""
function _redistribute_pickup_for_hardbottom!(state::CshoreState,
                                                config::CshoreConfig,
                                                l::Int, delt::Float64,
                                                mass_per_m::Float64,
                                                jmax_l::Int, nf::Int)
    # MASS CONSERVATION ON NON-UNIFORM GRIDS: this routine's abort/rescue path
    # (restore the donor cell's original over-budget pickup and let the
    # end-of-substep hardbottom clamp lift zb back up) injects a bounded amount
    # of mass PER CALL. On coarse grids it fires rarely; on telescoping grids
    # the fine-cell pit saturates its neighbourhood so the rescue fires every
    # smoothing pass (~2(L/dx̄)² passes/substep), and the bounded injection ×
    # pass count runs away (measured +563 m³/m over 0.75 yr at dx_fine=0.5).
    # The hardbottom CLAMP alone keeps zb ≥ zb_hard, so redistribution is not
    # required for the invariant — skip it on telescoping grids until a
    # conservative rescue is implemented. Bisection: disabling it here closes
    # mass from +569 → +6 m³/m with retreat physics intact. Uniform grids
    # unchanged.
    is_telescoping(config.grid) && return state

    pw_thresh   = 0.01
    max_passes  = 3
    eps_total   = 1e-30   # numeric noise floor

    # Track residual spillover for diagnostics — accumulated only when we
    # had to abort a redistribution (both neighbours saturated, restoring
    # original pickup). Reported as a single @info if non-zero so the user
    # can see whether mass conservation is being preserved.
    residual_total = 0.0
    n_residual_cells = 0

    for _pass in 1:max_passes
        any_violation = false

        @inbounds for j in 1:jmax_l
            hp_j = state.hp[j, l]
            isfinite(hp_j) || continue                  # hp = Inf → no constraint
            max_pickup_j = hp_j * mass_per_m / delt

            total_j  = 0.0
            sum_pos  = 0.0
            for k in 1:nf
                pjk = state.pickup_fractions[j, k]
                total_j += pjk
                if pjk > 0
                    sum_pos += pjk
                end
            end
            (total_j <= max_pickup_j) && continue       # under budget — fine
            (sum_pos <= eps_total)    && continue       # all-deposition cell, can't reduce
            any_violation = true

            sum_neg          = total_j - sum_pos
            new_sum_pos      = max_pickup_j - sum_neg
            new_sum_pos      = max(new_sum_pos, 0.0)
            scale_pos        = new_sum_pos / sum_pos    # in [0, 1)
            spilled_total    = sum_pos - new_sum_pos    # > 0

            # Snapshot the ORIGINAL pickup values for this cell — we'll
            # restore them if we can't fully redistribute the spillover.
            # This is the difference between mass-conserving (good) and
            # silent mass-creation (bad, the previous bug). Restoring
            # accepts a small over-erosion that the hardbottom-clamp
            # safety net will record (with bounded magnitude per warning),
            # but DOES NOT silently inject phantom mass into the bed.
            original_pickup_j = state.exner_ws.frac_a
            for k in 1:nf
                original_pickup_j[k] = state.pickup_fractions[j, k]
            end

            spilled = state.exner_ws.frac_b; fill!(spilled, 0.0)
            for k in 1:nf
                pjk = state.pickup_fractions[j, k]
                if pjk > 0
                    new_pjk = pjk * scale_pos
                    spilled[k] = pjk - new_pjk
                    state.pickup_fractions[j, k] = new_pjk
                end
            end

            # Distribute `spilled[k]` into the nearest wet neighbours
            # (j-1 first, then j+1) that have remaining capacity.
            for offset in (-1, +1)
                jn = j + offset
                (1 <= jn <= jmax_l) || continue
                state.pwet[jn] > pw_thresh || continue

                hp_n = state.hp[jn, l]
                if isfinite(hp_n)
                    total_n = 0.0
                    for k in 1:nf
                        total_n += state.pickup_fractions[jn, k]
                    end
                    cap_n = (hp_n * mass_per_m / delt) - total_n
                    cap_n <= 0 && continue   # neighbour also full
                else
                    cap_n = Inf
                end

                # Mass conservation on non-uniform grids: `spilled` is a
                # DENSITY in donor-cell units; moving it to a neighbour of
                # different width must scale by dxc[j]/dxc[jn] so the MASS
                # (density·dxc) is what transfers. Capacity is expressed in
                # receiver-density units → convert to donor units for the
                # accept bookkeeping. Uniform grids: scale_dx = 1 (verbatim).
                scale_dx = is_telescoping(config.grid) ?
                    state.dxc[j] / state.dxc[jn] : 1.0
                cap_donor = isfinite(cap_n) ? cap_n / scale_dx : Inf

                spilled_remaining = sum(spilled)
                spilled_remaining > eps_total || break
                accepted = min(cap_donor, spilled_remaining)
                share = accepted / spilled_remaining
                for k in 1:nf
                    if spilled[k] > 0
                        delta = spilled[k] * share
                        state.pickup_fractions[jn, k] += delta * scale_dx
                        spilled[k] -= delta
                    end
                end
            end

            # Mass-conservation rescue: if any spillover remains (both
            # neighbours saturated), RESTORE the original pickup at cell j
            # rather than silently leak. The cell will over-erode by
            # `spilled_total`; the hardbottom-clamp at the end of the
            # sub-step will adjust zb back up to zb_hard with a bounded,
            # logged mass-injection. That's a much smaller and bounded
            # consequence than the unbounded mass creation we'd have if
            # we kept the reduced pickup with the spillover unredistributed.
            spilled_left = 0.0
            for k in 1:nf
                spilled_left += spilled[k]
            end
            if spilled_left > eps_total
                for k in 1:nf
                    state.pickup_fractions[j, k] = original_pickup_j[k]
                end
                residual_total += spilled_left
                n_residual_cells += 1
            end
        end

        any_violation || break
    end

    # Diagnostics suppressed in normal runs. Re-enable by setting
    # ENV["CSHORE_VERBOSE_REDISTRIBUTE"] = "1" before launching, useful
    # only when debugging mass-balance issues.
    if n_residual_cells > 0 && get(ENV, "CSHORE_VERBOSE_REDISTRIBUTE", "0") == "1"
        # Diagnostic only — uses background dx (approximate on telescoping grids)
        approx_mass_kg = residual_total * delt * config.grid.dx
        @info "redistribute: rescue path (original pickup restored — clamp will adjust zb)" n_cells=n_residual_cells approx_residual_mass_kg=approx_mass_kg
    end
    return state
end

"""
    apply_hardbottom_clamp!(state, config, l)

Safety-net clamp after the morphodynamic sub-step: enforces
`zb[j, l] ≥ zb_hard[j, l]` at every node. The primary supply-limitation
mechanism is the per-fraction BRF multiplier inside `_transport_kernel`
(which drives transport → 0 as `hp → 0`), so in a well-behaved run this
function should almost never actually move `zb`. It exists to catch
rounding overshoots and to keep downstream diagnostics (which read `zb`
directly) internally consistent with the hardbottom invariant.

Per-fraction `bed_mass` is **not** modified: the Aeolis rolling stack
is a fixed-thickness representation that tracks the composition of the
active zone rather than the absolute sand thickness above a datum, so
the hardbottom constraint only needs to touch `zb`. When `zb` hits the
clamp, the BRF reads `hp = 0` on the next sub-step and transport stops.

Active when any node on line `l` has a finite `zb_hard`.
"""
function apply_hardbottom_clamp!(state::CshoreState, config::CshoreConfig, l::Int)
    config.options.isedav == 0 && return state
    jmax_l = state.jmax[l]

    # The face-limited FV Exner SHOULD prevent zb from dropping below zb_hard
    # by construction (Step 2 in compute_timestep!). However, the subsequent
    # 1-2-1 smoothing of `pickup_fractions` (Step 3b) and the zero-mean ADJUST
    # (Step 4) are GLOBALLY mass-conservative but NOT LOCALLY hardbottom-
    # aware: smoothing diffuses pickup mass into cells whose hardbottom
    # budget was already saturated, producing micrometer-scale overshoots
    # that this function snaps back. The injection is small per event but
    # accumulates across many cells / sub-steps under multifraction +
    # thermal runs. We tally it so the user can monitor magnitude.
    #
    # Warning threshold is set at the model's effective vertical resolution:
    # below 10 µm the overshoot is rounding-scale and not worth a per-event
    # warning. Above 1 mm it's a genuine algorithmic failure worth seeing.
    warn_threshold = 1e-5     # 10 µm
    big_threshold  = 1e-3     # 1 mm — always warn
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
            # Volume of sediment created by lifting zb back to zb_hard.
            state.hardbottom_injected += depth_below * state.dxc[j]
            if depth_below > max_d
                max_d = depth_below
            end
            # Only emit a per-event warning for unusually large overshoots.
            if depth_below > big_threshold
                @warn "apply_hardbottom_clamp!: zb dropped $(depth_below) m below zb_hard at j=$j (limiter missed a case?)"
            end
            state.zb[j, l] = zh
            d = 0.0
            # Forgive any banked erosion debt at a cell the clamp had to
            # lift: the debt refers to sediment below the floor that does
            # not exist, and re-applying it next sub-step would re-dig the
            # hole (debt→dig→clamp pump — see the floor guard in
            # update_bed_composition! Step 9).
            # exact_mass: debt is BANKED, not forgiven — cancelling it here
            # mints mass (the faces already exported it) and defeats the
            # hp+debt authorization in the Step-2 limiter.
            if !config.exact_mass && state.dzb_debt[j, l] < 0.0
                state.dzb_debt[j, l] = 0.0
            end
        end
        state.hp[j, l] = d
    end

    # Per-call summary suppressed in normal runs. Re-enable by setting
    # ENV["CSHORE_VERBOSE_CLAMP"] = "1" before launching, useful only
    # when debugging mass-balance issues.
    if n_clamped > 0 && max_d > warn_threshold &&
       get(ENV, "CSHORE_VERBOSE_CLAMP", "0") == "1"
        ρs   = config.sediment.sg * 1000.0
        sand_frac = 1.0 - config.multifraction.porosity
        mass_inj = sum_d * config.grid.dx * ρs * sand_frac
        @info "apply_hardbottom_clamp! summary" n_clamped max_d_m=max_d sum_d_m=sum_d approx_mass_injected_kg_per_m=mass_inj
    end
    return state
end
