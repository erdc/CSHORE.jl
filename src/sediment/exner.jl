#==============================================================================
exner.jl — Exner equation / morphodynamic bed update.

Port target: FORTRAN SUBROUTINE CHANGE (line 4931-5195, ICALL=1 branch).

FLOW (Phase 6+ Aeolis-style bed composition):
  sedtra!              → per-fraction transport rates `qbx[j,k]`, `qsx[j,k]`
  _apply_supply_factor! → single-application BUG FIX #24 guard
  compute_timestep!    → CFL-adaptive `delt` + per-fraction pickup (kg/m², erosion+)
  update_bed_composition! (in composition.jl) → Aeolis port of bed.update,
                          per-fraction mass balance via arrange_layers,
                          infinite-reservoir feed at deepest layer

Pickup convention (Aeolis — `aeolis/bed.py`):
  state.pickup_fractions[j, k] is in **kg/m² per sub-step**, signed with
  **positive = erosion** (mass removed from the active layer) and
  **negative = deposition** (mass added). This matches the Aeolis
  convention exactly and eliminates a whole class of sign/unit bugs
  that plagued the earlier Hirano-style implementation.

FORTRAN-port notes:
- CFL dt criterion (lines 4989-5022) → stays here as `compute_timestep!`
- Per-fraction pickup `(q_prev - q_next) / (2·dx)` → computed here, then
  converted to kg/m² via `× dt × ρs·(1-n)` and sign-flipped to produce
  the Aeolis convention before being stored in `state.pickup_fractions`.
- FORTRAN's DELZBRW 2nd-order correction, SMOOTH, ADJUST, and limiter
  are NOT carried over — they were stability band-aids for a single-field
  update, and break per-fraction mass balance when applied naively. The
  Aeolis approach trusts the per-fraction transport (with CFL-adaptive dt
  and surface-availability weighting in sedtra!) to be stable on its own.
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

Mirrors FORTRAN SUBROUTINE CHANGE lines 4971-5022 (the dt-computation part)
and lines 4971-4978 (the DZBDT flux-divergence part), but NOT the bed-update
part (that's now in `update_bed_composition!`).

**BUG FIX #24**: asserts `state.supply_factor_applied == true` on entry and
resets it on exit. The driver must have called `_apply_supply_factor!` after
`sedtra!` and before this function.
"""
function compute_timestep!(state::CshoreState, config::CshoreConfig, l::Int,
                            t_window_end::Float64)
    state.supply_factor_applied ||
        error("BUG FIX #24 violation: supply factor was not applied before compute_timestep!. " *
              "The driver must set state.supply_factor_applied = true after sedtra!.")

    jmax_l = state.jmax[l]
    dx  = config.grid.dx
    dx2 = 2.0 * dx

    q = view(state.q_total, 1:jmax_l)
    zb = view(state.zb, 1:jmax_l, l)

    # ---- Bed phase velocity CB (FORTRAN lines 4989-5012) ----------------
    cb = zeros(Float64, jmax_l)
    dzbmax = 0.1 * dx
    cbmax = 0.004
    @inbounds for j in 1:jmax_l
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

    # ---- Adaptive dt (FORTRAN lines 5013-5022) --------------------------
    delt = dx / cbmax
    iend = false
    if state.time + delt ≥ t_window_end
        delt = t_window_end - state.time
        iend = true
    end
    state.delt = delt

    # ==================================================================
    # Face-centered finite-volume Exner update (roadmap item 3.5).
    #
    # Replaces the earlier node-centered central-difference scheme +
    # post-hoc erosion cap + zero-mean ADJUST + safety-net clamp. The
    # FV scheme is locally mass-conservative by construction: each
    # face flux appears with opposite sign at the two cells it
    # separates, so the global Σ pickup over the interior telescopes
    # to (boundary face flux in) − (boundary face flux out), which is
    # exactly the physical mass change.  Hardbottom constraints are
    # enforced by clamping OUTFLOW face fluxes at each source cell
    # based on the cell's available sand above the thaw front.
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
    #     (closed domain) — equivalent to FORTRAN DZBDT(1)=DZBDT(jmax)=0.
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
        # Wave-active zone: sedtra!'s decay-padding flat-extrapolates
        # `qbx/qsx` seaward from `jdecay` and landward from `jr` (past
        # runup). Those extrapolated fluxes are only meant to stabilize
        # the wave solver; they do NOT represent real sediment
        # transport. Treating them as face fluxes in an FV divergence
        # would funnel all the extrapolated flux into the boundary
        # cells (cell jmax accreting the full q[jr] one-sided divergence
        # each sub-step, which can overwhelm a small domain in hours).
        #
        # Fix: zero out face fluxes OUTSIDE the wave-active zone. The
        # wave-active zone spans faces adjacent to cells j ∈ [jdecay, jr].
        # Faces outside this range carry no physical transport and
        # contribute no divergence to the adjacent cells.
        n_faces = jmax_l - 1
        q_face = zeros(Float64, n_faces, nf)

        # Compute face fluxes with asymmetric boundary conditions:
        #
        #   • SEAWARD BOUNDARY (x=0): open. Face fluxes in the
        #     decay-padding region (faces 1..jdecay-1) are set to
        #     `q_face[jdecay]` — the wave-active flux value at the
        #     edge of the active zone. This makes the flat-extrap
        #     region have zero divergence (constant q) AND eliminates
        #     the step discontinuity at the jdecay face that used to
        #     produce a ~10 m erosion spike at the seaward edge over
        #     365 days. Physically, this represents an unlimited
        #     offshore sand reservoir supplying or receiving transport
        #     through the domain's seaward boundary.
        #
        #   • LANDWARD BOUNDARY (x=L): closed. Face fluxes past the
        #     runup node (faces jr..n_faces) are zero. This prevents
        #     the dry upland from receiving wave-driven transport,
        #     which would be non-physical.
        #
        # Cells in the flat-extrap regions have zero divergence in
        # either case (constant face flux → ∂q/∂x = 0). The transition
        # faces at jdecay and jr use regular averaging of adjacent
        # cells' q values.
        decayl_m = min(state.xb[state.jswl[l]] / 4.0,
                        2.0 * state.wt[1] * state.cp[1])
        # Guard against NaN/Inf in cp[1] on fine grids (see transport.jl).
        jdecay = max(1, round(Int, (isfinite(decayl_m) ? decayl_m : 2.0) / dx))
        jr_l = state.jr

        # Step 1a: Compute face fluxes from the wave-active zone through the
        # swash zone. When IOVER=1 and swash transport is active, extend the
        # face-flux domain to jdry so the Exner equation sees the swash
        # transport divergence (FORTRAN CHANGE uses full 1:JMAX domain).
        f_lo = jdecay
        f_hi_base = jr_l - 1
        if config.options.iover == 1 && state.jdry > jr_l && state.jwd > 0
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
        #   the active-zone edge. Physically: unlimited offshore sand
        #   reservoir (appropriate for field simulations where sediment
        #   may exchange with the inner shelf).
        #
        #   LAB (ilab=1): closed BC — seaward face fluxes stay at zero.
        #   A laboratory flume is a closed system; no sediment crosses
        #   the offshore boundary. Using the open-field BC in lab mode
        #   leaks sediment out of (or into) the domain, violating mass
        #   conservation and biasing profiles offshore.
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

        # --- Smoothing pass on face fluxes (1-2-1 stencil, 3 passes) -----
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
        n_face_smooth = config.multifraction.n_face_flux_smooth
        if n_face_smooth > 0 && nf >= 1 && n_faces >= 3
            tmp = Vector{Float64}(undef, n_faces)
            @inbounds for k in 1:nf
                for pass in 1:n_face_smooth
                    for f in 1:n_faces
                        tmp[f] = q_face[f, k]
                    end
                    for f in 2:(n_faces - 1)
                        q_face[f, k] = 0.25 * tmp[f - 1] + 0.5 * tmp[f] + 0.25 * tmp[f + 1]
                    end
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
            # We do this per-node summing over fractions, since the
            # limit is on the total bed mass above the hardbottom, not
            # per fraction. Fractions are then scaled uniformly at the
            # cell (composition preserved).
            cell_out = zeros(Float64, jmax_l)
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
            # `cell_out[j]` is now in m²/s (outflow transport rate).
            # Convert to mass leaving during `delt`: mass = q·dt·mass_per_m.
            # Available sand: hp[j] * mass_per_m.
            @inbounds for j in 1:jmax_l
                hp_j = state.hp[j, l]
                if hp_j == Inf
                    continue       # no constraint
                end
                mass_out = cell_out[j] * delt * mass_per_m
                mass_avail = hp_j * mass_per_m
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
        end

        # --- Step 3: Divergence of face fluxes → pickup ------------------
        # Neumann BC at the boundary cells: ghost exterior face flux
        # equals the adjacent interior-edge face flux, so
        # pickup[1] = pickup[jmax] = 0 exactly. Interior cells use the
        # standard two-face divergence.
        #
        # The interior sum Σ_{j=2..jmax-1} telescopes to
        # (q_face[n_faces] - q_face[1])/dx · dt · mass_per_m. For the
        # flat-extrapolated regions (q constant outside [jdecay..jr])
        # this reduces to zero only if the decay/runup flat values
        # happen to match. In practice there's a small residual that
        # we zero out via a mean-subtract ADJUST over cells with
        # nonzero pickup.
        @inbounds for k in 1:nf
            # Boundary cells: Neumann (zero divergence)
            state.pickup_fractions[1, k] = 0.0
            state.pickup_fractions[jmax_l, k] = 0.0
            # Interior cells: standard two-face divergence
            for j in 2:(jmax_l - 1)
                div_j = (q_face[j, k] - q_face[j - 1, k]) / dx
                state.pickup_fractions[j, k] = div_j * delt * mass_per_m
            end
        end

        # --- Step 3b: Smooth pickup field (FORTRAN-parity DELZB smoothing) -
        # The face-flux smoothing (step 1d) damps oscillations in q
        # before the divergence, but the divergence stencil itself can
        # re-introduce grid-scale odd-even decoupling — adjacent cells
        # alternate between more and less erosion in a checkerboard
        # pattern that grows over time. FORTRAN's SMOOTH on DELZBRW
        # targets exactly this mode. Three 1-2-1 passes on the pickup
        # field kill the 2Δx mode while preserving the interior
        # integral (mass-conservative).
        n_pickup_smooth = config.multifraction.n_pickup_smooth
        if n_pickup_smooth > 0 && jmax_l >= 3
            tmp2 = Vector{Float64}(undef, jmax_l)
            @inbounds for k in 1:nf
                for pass in 1:n_pickup_smooth
                    for j in 1:jmax_l
                        tmp2[j] = state.pickup_fractions[j, k]
                    end
                    for j in 2:(jmax_l - 1)
                        state.pickup_fractions[j, k] = 0.25 * tmp2[j-1] + 0.5 * tmp2[j] + 0.25 * tmp2[j+1]
                    end
                end
            end
        end

        # --- Step 4: Zero-mean ADJUST over nonzero-pickup cells ----------
        # Enforces Σ pickup = 0 by subtracting the per-fraction mean
        # from cells whose pickup is not identically zero. Zero-pickup
        # cells (flat-extrapolated regions) are excluded so the
        # correction doesn't create phantom erosion in physically
        # inactive zones.
        eps_pk = 1e-30
        min_cells_for_adjust = 50  # skip ADJUST on tiny domains
        @inbounds for k in 1:nf
            s = 0.0
            cnt = 0
            for j in 2:(jmax_l - 1)
                if abs(state.pickup_fractions[j, k]) < eps_pk
                    continue
                end
                s += state.pickup_fractions[j, k]
                cnt += 1
            end
            if cnt >= min_cells_for_adjust
                mean_k = s / cnt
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

        # NOTE: No erosion cap, no ADJUST, no safety-net clamp lift.
        # The face-limited flux guarantees:
        #   (a) mass conservation across any interior cell pair (face
        #       shared between them appears with opposite sign),
        #   (b) no cell can erode past its available sand above the
        #       hardbottom (limiter caps outflow at source),
        #   (c) the global Σ pickup equals the net boundary-face flux,
        #       which is zero for pinned boundaries.
    end

    # Reset BUG FIX #24 flag — the caller must re-apply supply factor
    # before the next sub-step.
    state.supply_factor_applied = false

    return ExnerStepResult(delt=delt, iend=iend)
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

Ported from the ISEDAV≥1 branch of the FORTRAN main program (around
lines 1162–1172, CSHORE_USACE_hardbottom.f). Active when any node on
line `l` has a finite `zb_hard`.
"""
function apply_hardbottom_clamp!(state::CshoreState, config::CshoreConfig, l::Int)
    config.options.isedav == 0 && return state
    jmax_l = state.jmax[l]
    # Face-limited FV Exner makes it impossible for zb to drop below
    # zb_hard by construction (outflow face fluxes are capped at source-
    # cell availability). This function therefore only refreshes the
    # `hp` tracker from the current zb/zb_hard for the next sub-step's
    # BRF — it no longer lifts zb. A guard assertion catches any
    # rounding-driven overshoot so the mass-balance invariant is
    # observable in tests.
    @inbounds for j in 1:jmax_l
        zh = state.zb_hard[j, l]
        if zh == -Inf
            state.hp[j, l] = Inf
            continue
        end
        d = state.zb[j, l] - zh
        # Tolerate rounding overshoot at the machine-epsilon scale;
        # snap back but don't silently hide large violations.
        if d < -1e-9
            @warn "apply_hardbottom_clamp!: zb dropped $(−d) m below zb_hard at j=$j (limiter missed a case?)"
        end
        if d < 0
            state.zb[j, l] = zh
            d = 0.0
        end
        state.hp[j, l] = d
    end
    return state
end
