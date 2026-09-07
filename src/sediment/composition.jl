# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
composition.jl — Per-fraction bed composition (Aeolis-style active layer).

This module is a direct port of the bed-composition update from Aeolis
(https://github.com/openearth/aeolis-python, `aeolis/bed.py :: update` +
`prevent_negative_mass` + `arrange_layers`), adapted for 1D CSHORE.

## Design

Aeolis tracks `mass[node, layer, fraction]` in kg/m² as the authoritative
representation of the bed. All layers have **fixed equal target mass**
`m_target = ρ_s·(1-n)·layer_thickness`. The update in a single sub-step is:

1. `pickup[j, k]` is delivered by the sediment-transport step in **kg/m²
   units, signed, positive for erosion**. This is the Aeolis convention
   and it eliminates a whole class of sign/unit bugs.

2. Total exchange per node: `dm[j] = -sum(pickup[j, :])`. Positive `dm`
   means net deposition; negative means net erosion.

3. `prevent_negative_mass!`: handles two pathological cases BEFORE any
   mass moves between layers:
     - Case 1: a net-deposition cell has some fractions being eroded.
       Rather than letting those fractions go negative in the active
       layer, we swap them out with an equal mass of the depositing
       fractions up-front, so `arrange_layers` only sees well-behaved
       per-fraction mass flow.
     - Case 2: deposition exceeds a single layer's mass capacity. Fill
       top layers whole-layer-at-a-time and shuffle existing sediment
       down by full layers, until the remaining deposit is sub-layer-
       sized. Then `arrange_layers` handles it normally.

4. Apply pickup to layer 1: `mass[j, 1, :] -= pickup[j, :]`.

5. `arrange_layers`: walk from layer 1 downward. At each layer
   interface, move `dm * d[source]` mass where `d[source]` is the
   composition of the SOURCE layer (erosion → source is deeper;
   deposition → source is shallower). This keeps each layer's total
   mass fixed at `m_target` by construction.

6. Feed the deepest layer from an infinite reservoir with the initial
   `grain_dist` composition when the bed is eroding. Without this,
   layer 3 would slowly empty on average and eventually underflow.

7. Bed elevation: `dz = dm / (ρ_s·(1-n))`, then `zb += dz`.
==============================================================================#

# ----------------------------------------------------------------------------
# Diagnostic counters (active when ENV["CSHORE_TRACK_MASS"] = "1").
# Mutated in place by update_bed_composition! and the helpers it calls.
# Read by external diagnostic scripts (see local_debug/track_mass.jl).
# Zero overhead when the env var is unset: the gating happens once via
# `MASS_DEBUG_ON[]` and the increments are skipped entirely.
# ----------------------------------------------------------------------------
const MASS_DEBUG_ON = Ref(false)

mutable struct MassDebugCounters
    n_clamp_fired::Int           # Step 8: how many (j, layer, k) entered with neg
    m_clamp_unrecovered::Float64 # Step 8: total kg created by unrecovered deficits
    m_step5_active_removed::Float64  # Step 5: total kg removed from active layer
    m_step7_reservoir::Float64   # Step 7: total kg added by reservoir feed
    n_thin_cover_nodes::Int      # nodes where cover < layer_thickness this call
end
MassDebugCounters() = MassDebugCounters(0, 0.0, 0.0, 0.0, 0)
const MASS_DEBUG_COUNTERS = MassDebugCounters()

"""
    enable_mass_debug!(on::Bool=true)

Turn on/off the diagnostic counters in `MASS_DEBUG_COUNTERS`. The
counters are accumulated across every `update_bed_composition!` call
until reset. See `reset_mass_debug!`.
"""
function enable_mass_debug!(on::Bool=true)
    MASS_DEBUG_ON[] = on
    return nothing
end

function reset_mass_debug!()
    c = MASS_DEBUG_COUNTERS
    c.n_clamp_fired = 0
    c.m_clamp_unrecovered = 0.0
    c.m_step5_active_removed = 0.0
    c.m_step7_reservoir = 0.0
    c.n_thin_cover_nodes = 0
    return nothing
end

"""
    _normalize_by_fraction(m::AbstractArray{Float64})

For a `(nf,)` or `(nlayers, nf)` slice, divide each fraction by the sum
over fractions, returning a distribution that sums to 1 along the
fraction axis. Zero-sum slices return an all-zero distribution (NOT
uniform) — downstream code handles the zero-mass case.
"""
function _normalize_frac(m::AbstractVector{Float64})
    s = sum(m)
    nf = length(m)
    out = similar(m)
    if s > 0
        @inbounds for k in 1:nf
            out[k] = m[k] / s
        end
    else
        fill!(out, 0.0)
    end
    return out
end

"""
    prevent_negative_mass!(m, dm, pickup, nf, nlayers, jmax)

Port of Aeolis `bed.prevent_negative_mass`.

Handles two cases that would otherwise cause negative mass in the active
layer. Modifies `m`, `dm`, `pickup` in place.

**Case 1** — net-deposition cell with some erosional fractions:
  If `dm[j] > 0` but `pickup[j, k] > 0` for some k (that fraction is being
  eroded even though the cell is net-depositing), we swap out the eroding
  fraction for an equal mass of the depositing fractions before the
  pickup is applied. This keeps the active layer's per-fraction masses
  non-negative.

**Case 2** — deposition larger than a single layer mass:
  If `dm[j] > m_target` (the deposit is bigger than one full layer), we
  fill top layers whole-layer-at-a-time with the fresh deposit and shift
  existing sediment down by full layers. After this, the remaining
  `dm[j]` is sub-layer-sized and `arrange_layers!` handles it normally.

`pickup` sign convention (Aeolis): **positive = erosion**, negative = deposition.
"""
function prevent_negative_mass!(
    m::Array{Float64,3},
    dm::Vector{Float64},
    pickup::Matrix{Float64},
    jmax::Int,
    nlayers::Int,
    nf::Int;
    dm_extra::Union{Nothing,Vector{Float64}} = nothing,
)
    ero = zeros(nf)
    dep = zeros(nf)
    ddep = zeros(nf)

    @inbounds for j in 1:jmax
        # -------- Case 1 --------
        if dm[j] > 0
            # Split pickup into erosional / depositional components (per fraction)
            erog = 0.0
            for k in 1:nf
                ero[k] = max(0.0, pickup[j, k])
                dep[k] = -min(0.0, pickup[j, k])    # depositional magnitude (positive)
                erog += ero[k]
            end
            if erog > 0
                # Normalized deposition distribution for swap
                dep_sum = 0.0
                for k in 1:nf
                    dep_sum += dep[k]
                end
                if dep_sum > 0
                    for k in 1:nf
                        ddep[k] = erog * (dep[k] / dep_sum)
                    end
                    # Rewrite pickup: eroding fractions cancelled, depositing
                    # fractions reduced by `ddep` (net deposition unchanged).
                    new_dm = 0.0
                    for k in 1:nf
                        pickup[j, k] = -dep[k] + ddep[k]
                        new_dm -= pickup[j, k]
                    end
                    dm[j] = new_dm
                    # Adjust layer-1 mass to reflect the swap: remove erosional
                    # fractions outright and add the swap-equivalent depositional
                    # mass (so the fraction composition is already updated before
                    # the pickup loop below).
                    for k in 1:nf
                        m[j, 1, k] -= (ero[k] - ddep[k])
                    end
                end
            end
        end

        # -------- Case 2 --------
        # Deposition larger than one full layer mass. Fill top layers with
        # fresh deposit and shift existing sediment down whole-layers,
        # until remaining deposit is sub-layer-sized.
        #
        # supply-cap branch (2026): Case 2 reduces dm[j] by the whole-layer
        # fills and zeroes the leftover — composition bookkeeping that also
        # silently removes that deposit from the zb update (the bed never
        # rises by the swallowed mass → the dominant exact_mass drift,
        # −27 m³/m over the Line 5 23-yr hindcast). When `dm_extra` is
        # provided, the swallowed amount is recorded there instead of being
        # lost; update_bed_composition! adds it back at the Step-9 zb update
        # (through the max_dzb/debt machinery, which is conservative).
        dm_before_case2 = dm[j]
        if dm[j] > 0
            mx = 0.0
            for k in 1:nf
                mx += m[j, 1, k]
            end
            if mx > 0
                # Clamp before Int conversion: dm[j]/mx can be a large finite
                # number when mx is near-zero, causing floor(Int,...) overflow.
                n_full = floor(Int, clamp(dm[j] / mx, 0.0, Float64(nlayers)))
                if n_full > 0
                    # Fresh-deposit distribution (from the depositional part of pickup)
                    pk_sum = 0.0
                    for k in 1:nf
                        pk_sum += max(0.0, -pickup[j, k])   # total deposit magnitude
                    end
                    if pk_sum > 0
                        d_dep = similar(ero)
                        for k in 1:nf
                            d_dep[k] = max(0.0, -pickup[j, k]) / pk_sum
                        end
                        # Fill `n_full` top layers with fresh deposit, shifting
                        # existing sediment down one slot per filled layer.
                        n_fill = min(n_full, nlayers)
                        for i in 1:n_fill
                            # Shift: move layer (i..nlayers-1) down by one slot.
                            # This means bed_mass[j, end, :] is discarded
                            # (or rather, it overflows off the bottom of the stack).
                            for il in nlayers:-1:(i+1)
                                for k in 1:nf
                                    m[j, il, k] = m[j, il-1, k]
                                end
                            end
                            # Fill the now-empty layer i with fresh deposit
                            # (of mass mx, using the deposit composition).
                            for k in 1:nf
                                m[j, i, k] = mx * d_dep[k]
                            end
                            # Subtract the filled mass from pickup (pickup was
                            # negative; we're removing deposit magnitude so it
                            # becomes less negative). Subtract `mx * d_dep[k]`
                            # from the MAGNITUDE of each depositional pickup
                            # entry.
                            for k in 1:nf
                                if pickup[j, k] < 0
                                    pickup[j, k] += mx * d_dep[k]
                                end
                            end
                        end
                        # If all layers got filled, discard any leftover deposit
                        if n_full ≥ nlayers
                            for k in 1:nf
                                pickup[j, k] = 0.0
                            end
                        end
                        # Recompute dm after the shifts
                        new_dm = 0.0
                        for k in 1:nf
                            new_dm -= pickup[j, k]
                        end
                        dm[j] = new_dm
                    end
                end
            end
        end
        # Bank whatever Case 2 swallowed so the zb update stays conservative.
        if dm_extra !== nothing
            swallowed = dm_before_case2 - dm[j]
            if swallowed != 0.0
                dm_extra[j] += swallowed
            end
        end
    end
    return nothing
end

"""
    arrange_layers!(m, dm, d, nlayers, jmax, nf)

Port of Aeolis `bed.arrange_layers`.

Walks the layer stack from top to bottom. At each interface between
layer `i-1` and layer `i`, moves `dm * d[source_layer]` kg/m² of
sediment, where `source_layer` depends on the sign of `dm`:

  - **Erosion** (`dm < 0`): source is the deeper layer `i`. Mass flows
    upward from `i` into `i-1`. The weighting is `d[j, i, :]`
    (composition of the deeper layer).
  - **Deposition** (`dm > 0`): source is the shallower layer `i-1`. Mass
    flows downward from `i-1` into `i`. The weighting is `d[j, i-1, :]`.

In both cases, the amount moved is exactly `dm[j]` in total, so the
receiving layer gains exactly what the donating layer loses. Per-fraction
mass is conserved by construction because the same `dm * d` weighting is
used on both sides of the exchange.

After the loop, the deepest layer has NOT been closed: for deposition
cells, the deepest layer has "lost" `dm * d[deepest]` without any
replacement (as the bed grows taller, the deepest layer effectively gets
pushed out of the domain). For erosion cells, the deepest layer has
gained nothing (mass keeps coming from below). The `update_bed_composition!`
caller handles both edge cases.

Arguments:
- `m`     — `(jmax, nlayers, nf)` bed mass array (modified in place)
- `dm`    — `(jmax,)` net deposition per node (positive = deposition)
- `d`     — `(jmax, nlayers, nf)` normalized layer compositions (pre-computed)
- `nlayers`, `jmax`, `nf` — dimensions
"""
function arrange_layers!(
    m::Array{Float64,3},
    dm::Vector{Float64},
    d::Array{Float64,3},
    jmax::Int,
    nlayers::Int,
    nf::Int,
)
    @inbounds for j in 1:jmax
        dmj = dm[j]
        if dmj < 0
            # Erosion: source is the deeper layer. Mass flows upward.
            for i in 2:nlayers
                for k in 1:nf
                    movement = dmj * d[j, i, k]
                    m[j, i - 1, k] -= movement   # gains (subtracting negative)
                    m[j, i, k]     += movement   # loses (adding negative)
                end
            end
            # The deepest layer has lost `|dm| * d[nlayers, :]` mass via the
            # last iteration. `update_bed_composition!` refills it from the
            # initial-grain-dist reservoir afterward.
        elseif dmj > 0
            # Deposition: source is the shallower layer. Mass flows down.
            for i in 2:nlayers
                for k in 1:nf
                    movement = dmj * d[j, i - 1, k]
                    m[j, i - 1, k] -= movement   # loses
                    m[j, i, k]     += movement   # gains
                end
            end
            # The deepest layer has gained `dm * d[nlayers-1, :]` on the
            # last iteration. Drain that excess by subtracting `dm * d[nlayers, :]`
            # from it — prevents the deepest layer from inflating without bound.
            for k in 1:nf
                m[j, nlayers, k] -= dmj * d[j, nlayers, k]
            end
        end
    end
    return nothing
end

"""
    update_bed_composition!(state, config, l, dt)

Main per-sub-step update of the multifraction bed state. Direct port of
Aeolis `bed.update`.

Sequence:
  1. Read per-fraction `pickup[j, k]` (kg/m², signed, positive=erosion)
     from `state.pickup_fractions`.
  2. Compute total exchange per node `dm[j] = -sum_k pickup[j, k]`.
  3. Call `prevent_negative_mass!` to handle pathological mixed-sign and
     over-deposition cells BEFORE any layer shuffling.
  4. Snapshot normalized layer compositions `d[j, l, k]`.
  5. Apply pickup to the active layer: `m[j, 1, k] -= pickup[j, k]`.
  6. Call `arrange_layers!` to shuffle mass through the layer stack.
  7. For erosion cells, feed the deepest layer from an infinite reservoir
     with the initial grain-size distribution (Aeolis line 320).
  8. Clean up any residual tiny negatives (rounding only).
  9. Apply the net bed-elevation change: `zb += dm / (ρ_s·(1-n))`.
 10. Accumulate per-line transport volumes for output.

The only per-sub-step state this function mutates is `state.bed_mass`,
`state.zb`, `state.delzb`, `state.vbx`, `state.vsx`. It does NOT touch
wave/hydro arrays.
"""
function update_bed_composition!(state::CshoreState, config::CshoreConfig,
                                   l::Int, dt::Float64)
    jmax_l = state.jmax[l]
    nf = size(state.bed_mass, 3)
    nlayers = size(state.bed_mass, 2)

    # -------- 1. Read pickup --------
    # `state.pickup_fractions[j, k]` is in kg/m² per step with
    # erosion positive (Aeolis convention).
    pickup = Matrix{Float64}(undef, jmax_l, nf)
    @inbounds for k in 1:nf, j in 1:jmax_l
        pickup[j, k] = state.pickup_fractions[j, k]
    end

    # Boundary cells (j=1 and j=jmax) receive one-sided divergences from the
    # face-centered FV scheme in `compute_timestep!`, which enforces the
    # closed-domain BC via an implicitly zero exterior face. This gives
    # Σ pickup = 0 exactly via telescoping.

    # -------- 2. Net exchange per node --------
    dm = Vector{Float64}(undef, jmax_l)
    @inbounds for j in 1:jmax_l
        s = 0.0
        for k in 1:nf
            s += pickup[j, k]
        end
        dm[j] = -s
    end
    if _ledger_on()
        mpm0 = config.sediment.sg * 1000.0 * (1.0 - config.multifraction.porosity)
        s0 = 0.0
        @inbounds for j in 1:jmax_l; s0 += dm[j] * state.dxc[j]; end
        _ledger_add!("bed_dm_entry", s0 / mpm0)   # should be ~0 (Σ pickup = 0)
    end

    # Sub-view into state.bed_mass — we mutate it directly.
    m = view(state.bed_mass, 1:jmax_l, :, :)

    # -------- 2b. Geometric guard — supply-limit pickup at thin-cover nodes --
    # When `(zb − zb_hard) < layer_thickness`, the rolling-stack invariant is
    # geometrically broken: buried layers are nearly empty, so the standard
    # arrange_layers / reservoir-feed mechanism can't honour an erosion
    # request that exceeds what's physically present. Pre-clamp pickup so
    # the rolling-stack machinery never sees an over-erosion request, and
    # propagate the supply limit into dm[j] so the zb update reflects it.
    # No-op for nodes without hardbottom (zb_hard ≤ -1e29 → cover = +Inf).
    # Disable via ENV["CSHORE_DISABLE_GEOMETRIC_GUARD"] = "1" for A/B testing.
    m_arr = state.bed_mass    # full (nn, nlayers, nf)
    layer_h = config.multifraction.layer_thickness
    geom_guard_on = get(ENV, "CSHORE_DISABLE_GEOMETRIC_GUARD", "0") != "1"
    @inbounds for j in 1:jmax_l
        geom_guard_on || break
        zh = state.zb_hard[j]
        if zh > -1e29 && (state.zb[j, l] - zh) < layer_h
            for k in 1:nf
                if pickup[j, k] > 0.0
                    avail = 0.0
                    for il in 1:nlayers
                        avail += m_arr[j, il, k]
                    end
                    if pickup[j, k] > avail
                        excess = pickup[j, k] - avail
                        pickup[j, k] = avail
                        dm[j] += excess   # less negative → smaller zb drop
                        _ledger_on() && _ledger_add!("bed_geom_guard",
                            excess * state.dxc[j] /
                            (config.sediment.sg * 1000.0 * (1.0 - config.multifraction.porosity)))
                    end
                end
            end
        end
    end

    # -------- 3. Prevent negative mass BEFORE shuffling --------
    # exact_mass: dm_extra banks the deposit Case 2 swallows from dm so the
    # Step-9 zb update can restore it (zb-volume conservation).
    dm_extra = config.exact_mass ? zeros(jmax_l) : nothing
    if _ledger_on()
        mpm_l = config.sediment.sg * 1000.0 * (1.0 - config.multifraction.porosity)
        s_before = 0.0
        @inbounds for j in 1:jmax_l; s_before += dm[j] * state.dxc[j]; end
        prevent_negative_mass!(m_arr, dm, pickup, jmax_l, nlayers, nf; dm_extra)
        s_after = 0.0
        @inbounds for j in 1:jmax_l; s_after += dm[j] * state.dxc[j]; end
        abs(s_after - s_before) > 0.0 &&
            _ledger_add!("bed_prevneg", (s_after - s_before) / mpm_l)
        if dm_extra !== nothing
            s_extra = 0.0
            @inbounds for j in 1:jmax_l; s_extra += dm_extra[j] * state.dxc[j]; end
            abs(s_extra) > 0.0 && _ledger_add!("bed_case2_restored", s_extra / mpm_l)
        end
    else
        prevent_negative_mass!(m_arr, dm, pickup, jmax_l, nlayers, nf; dm_extra)
    end

    # -------- 4. Snapshot per-layer normalized compositions --------
    # d[j, layer, k] = bed_mass[j, layer, k] / sum_k(bed_mass[j, layer, :])
    d = zeros(jmax_l, nlayers, nf)
    @inbounds for j in 1:jmax_l, il in 1:nlayers
        s = 0.0
        for k in 1:nf
            s += m_arr[j, il, k]
        end
        if s > 0
            for k in 1:nf
                d[j, il, k] = m_arr[j, il, k] / s
            end
        end
        # If s == 0 (empty layer), d stays zero — arrange_layers! will then
        # try to pull from that layer, which yields zero. The fallback is the
        # deepest-layer reservoir feed (step 7).
    end

    # -------- 5. Apply pickup to the active layer --------
    @inbounds for k in 1:nf, j in 1:jmax_l
        m_arr[j, 1, k] -= pickup[j, k]
    end
    if MASS_DEBUG_ON[]
        s5 = 0.0
        @inbounds for k in 1:nf, j in 1:jmax_l
            s5 += pickup[j, k]
        end
        MASS_DEBUG_COUNTERS.m_step5_active_removed += s5
    end

    # -------- 6. Arrange mass through the layer stack --------
    # We pass views restricted to 1:jmax_l so the helper doesn't iterate past
    # the active domain.
    m_sub = Array{Float64,3}(undef, jmax_l, nlayers, nf)
    @inbounds for k in 1:nf, il in 1:nlayers, j in 1:jmax_l
        m_sub[j, il, k] = m_arr[j, il, k]
    end
    arrange_layers!(m_sub, dm, d, jmax_l, nlayers, nf)
    @inbounds for k in 1:nf, il in 1:nlayers, j in 1:jmax_l
        m_arr[j, il, k] = m_sub[j, il, k]
    end

    # -------- 7. Feed deepest layer from infinite reservoir on erosion --------
    # For erosion cells, add back `-dm * initial_fractions[k]` to the deepest
    # layer so it doesn't drain (Aeolis convention).
    #
    # supply-cap note (2026): this feed is MOVING-WINDOW bookkeeping, not
    # mass minting — the tracked nlayers×layer_h stack slides down with the
    # eroding surface, and the feed represents substrate entering the window
    # from below (the exact symmetric of the Case-2 bottom-layer overflow on
    # deposition, where old content leaves the window). It never touches
    # dm/zb, so it cannot cause zb-volume drift. An earlier supply-cap
    # revision gated it off under exact_mass; that starved per-fraction
    # stocks and over-constrained transport. Kept unconditional.
    init_frac = config.multifraction.initial_fractions
    @inbounds for j in 1:jmax_l
        if dm[j] < 0   # erosion cell
            for k in 1:nf
                # `-dm * initial_frac` is positive → adds mass to deepest layer
                m_arr[j, nlayers, k] -= dm[j] * init_frac[k]
            end
            if MASS_DEBUG_ON[]
                MASS_DEBUG_COUNTERS.m_step7_reservoir += -dm[j]
            end
        end
    end

    # Diagnostic: count thin-cover nodes (cover above hardbottom < one layer
    # thickness). These are the geometry where the rolling stack runs out of
    # buried sediment to rotate against — the suspected leak site.
    if MASS_DEBUG_ON[]
        layer_h = config.multifraction.layer_thickness
        thin = 0
        @inbounds for j in 1:jmax_l
            zh = state.zb_hard[j]
            if zh > -1e29 && (state.zb[j, l] - zh) < layer_h
                thin += 1
            end
        end
        MASS_DEBUG_COUNTERS.n_thin_cover_nodes += thin
    end

    # -------- 8. Hard non-negative clamp --------
    # After arrange_layers + reservoir feed, force all bed_mass ≥ 0.
    # Large negatives can arise when selective per-fraction erosion at
    # the bluff toe exceeds the available mass in that fraction (common
    # with thermal permafrost + multifraction). Borrowing from deeper
    # layers within the same fraction, or zeroing if exhausted.
    # Mass-strict version: zeroing a negative `m[j, il, k]` adds `deficit` kg
    # to the node's total. We MUST debit that same magnitude back to keep
    # the per-node total invariant. Three passes:
    #
    #   pass 1: borrow same fraction `k` from deeper layers (preserves
    #           per-fraction composition where possible)
    #   pass 2: borrow ANY fraction from ANY (layer, fraction) at this
    #           node that still has positive mass (preserves total mass,
    #           accepts a small composition shift — this is "we ran out
    #           of fraction k so we drew on the reservoir instead")
    #   pass 3: if even pass 2 can't cover the deficit, the entire node
    #           is exhausted → reduce `dm[j]` so the zb update in Step 9
    #           reflects that the erosion was supply-limited.
    @inbounds for j in 1:jmax_l
        for k in 1:nf
            for il in 1:nlayers
                if m_arr[j, il, k] < 0.0
                    deficit = -m_arr[j, il, k]
                    if MASS_DEBUG_ON[]
                        MASS_DEBUG_COUNTERS.n_clamp_fired += 1
                    end
                    m_arr[j, il, k] = 0.0

                    # Pass 1 — same fraction, deeper layers
                    for il2 in (il+1):nlayers
                        avail = m_arr[j, il2, k]
                        if avail > 0.0
                            take = min(avail, deficit)
                            m_arr[j, il2, k] -= take
                            deficit -= take
                            if deficit ≤ 0.0; break; end
                        end
                    end

                    # Pass 2 — any fraction, any layer at this node
                    if deficit > 0.0
                        for k2 in 1:nf
                            for il2 in 1:nlayers
                                if k2 == k && il2 == il
                                    continue
                                end
                                avail = m_arr[j, il2, k2]
                                if avail > 0.0
                                    take = min(avail, deficit)
                                    m_arr[j, il2, k2] -= take
                                    deficit -= take
                                    if deficit ≤ 0.0; break; end
                                end
                            end
                            if deficit ≤ 0.0; break; end
                        end
                    end

                    # Pass 3 — node fully exhausted: reduce dm[j] so zb
                    # update reflects supply-limited erosion. `dm[j]` was
                    # negative (erosion); adding `deficit` makes it less
                    # negative → smaller zb drop → physically consistent
                    # with "the bookkeeping had no more sediment to give".
                    # Disable via ENV["CSHORE_DISABLE_CLAMP_PASS3"] = "1"
                    # for A/B testing. When off, an unrecovered deficit
                    # is mass-created (the pre-f09251c behavior).
                    if deficit > 0.0
                        if get(ENV, "CSHORE_DISABLE_CLAMP_PASS3", "0") != "1"
                            dm[j] += deficit
                            _ledger_on() && _ledger_add!("bed_pass3",
                                deficit * state.dxc[j] /
                                (config.sediment.sg * 1000.0 * (1.0 - config.multifraction.porosity)))
                        end
                        if MASS_DEBUG_ON[]
                            MASS_DEBUG_COUNTERS.m_clamp_unrecovered += deficit
                        end
                    end
                end
            end
        end
    end
    _clip_tiny_negatives!(m_arr, jmax_l, nlayers, nf)

    # -------- 9. Apply the net bed-elevation change --------
    ρs = config.sediment.sg * 1000.0
    one_minus_n = 1.0 - config.multifraction.porosity
    mass_per_m = ρs * one_minus_n
    # Hard per-step dzb limiter — bounds the runaway-scour numerical
    # instability that develops at the wet/dry interface (where
    # ∂q/∂x is unbounded as the active boundary advances cell-by-cell).
    # Without this clamp, a single cell can scour 10s–100s of meters
    # in one BC window, eating all the erosion budget that should be
    # spreading via diffusion. Set `max_dzb_per_step = Inf` in the
    # config to disable.
    max_dz = config.max_dzb_per_step
    @inbounds for j in 1:jmax_l
        # CARRY-OVER DEBT (mass consistency): dz withheld by the limiter is
        # banked in state.dzb_debt and re-applied in later sub-steps (still
        # ceiling-limited), so zb integrates exactly the pickup mass over
        # time. The previous "push mass back into the deepest layer"
        # bookkeeping double-counted: bed_mass kept the material while zb
        # never received it — measured as a spurious +22 m³/m (uniform) /
        # +113 m³/m (telescoped) elevation-volume drift per 0.75 yr, with
        # positive sign because erosion spikes clamp more often than
        # deposition (mass-ledger attribution, July 2026).
        # exact_mass: restore the deposit Case 2 swallowed (dm_extra) so zb
        # integrates the full pickup mass. Goes through the same max_dzb
        # clamp + debt banking as everything else — conservative.
        dm_j_eff = dm_extra === nothing ? dm[j] : dm[j] + dm_extra[j]
        dz_want = dm_j_eff / mass_per_m + state.dzb_debt[j, l]
        dz = dz_want
        if isfinite(max_dz) && max_dz > 0.0 && abs(dz_want) > max_dz
            dz = sign(dz_want) * max_dz
        end
        # FLOOR GUARD: never erode below the hardbottom, and FORGIVE the
        # below-floor part of the request instead of banking it. Banked
        # below-floor debt is unpayable (that sediment is frozen substrate),
        # and re-applying it every sub-step drives zb under zb_hard so the
        # end-of-substep clamp lifts it back — a perpetual debt→dig→clamp
        # pump measured at ±2000 m³/m/yr gross on the Tuk scour floor, whose
        # imperfect cancellation was the dominant mass drift (ledger, July
        # 2026). No-op where zb_hard = -Inf (floor_dz = -Inf).
        floor_dz = state.zb_hard[j, l] - state.zb[j, l]
        if dz < floor_dz
            if config.exact_mass
                # BANK, don't forgive: the face fluxes already exported this
                # sediment (Σ pickup = 0 accounted for it), so dropping the
                # request would mint mass. The remainder stays in dzb_debt;
                # the Step-2 limiter authorizes against hp+debt so it is
                # never re-issued, and it executes when the thaw floor
                # drops. dz_want is NOT reset.
                dz = floor_dz
            else
                _ledger_on() && _ledger_add!("bed_floor_forgive",
                    (floor_dz - dz) * state.dxc[j])
                dz = floor_dz
                dz_want = dz
            end
        end
        _ledger_on() && _ledger_add!("bed_dz_vs_dm",
            (dz - dm_j_eff / mass_per_m) * state.dxc[j])
        state.dzb_debt[j, l] = dz_want - dz
        state.delzb[j, l] = dz
        state.zb[j, l] += dz
    end

    # -------- 9b. Morphological diffusion (∂²z/∂x²) --------
    # Optional explicit linear diffusion of the bed elevation with coefficient
    # `config.morph_diffusion` (m²/s). Represents bedform-driven smoothing
    # (avalanching, wave-orbital agitation).  Mass-conservative on closed
    # domain (telescoping second difference).  Boundary nodes left untouched.
    #
    # Explicit-scheme CFL: D·dt/dx² < 0.5.  We cap the per-step coefficient
    # at 0.45 so even very large `morph_diffusion` settings stay stable —
    # at the cap, this applies the strongest stable explicit diffusion in
    # one step (a single 1-2-1 with weight 0.45 on neighbours).
    if config.morph_diffusion > 0.0 && jmax_l >= 3
        # Per-cell CFL coefficient from the local cell width (== config.grid.dx
        # on uniform grids, reproducing the legacy scalar coefficient exactly).
        # The 1-2-1-style second difference is kept as-is; its kernel width
        # follows the local grid spacing on telescoping grids.
        Ddt = config.morph_diffusion * dt
        dxc = state.dxc
        # Pre-compute increments using *current* zb (one explicit pass)
        delz_diff = Vector{Float64}(undef, jmax_l)
        delz_diff[1]      = 0.0
        delz_diff[jmax_l] = 0.0
        @inbounds for j in 2:(jmax_l - 1)
            coef = min(Ddt / (dxc[j] * dxc[j]), 0.45)
            delz_diff[j] = coef * (state.zb[j-1, l] - 2.0*state.zb[j, l] + state.zb[j+1, l])
        end
        @inbounds for j in 2:(jmax_l - 1)
            state.zb[j, l]    += delz_diff[j]
            state.delzb[j, l] += delz_diff[j]
        end
    end

    # -------- 10. Accumulate per-line transport volumes --------
    @inbounds for j in 1:jmax_l
        state.vbx[j, l] += dt * state.qbx[j, 1]
        state.vsx[j, l] += dt * state.qsx[j, 1]
    end

    return nothing
end

"""
    _clip_tiny_negatives!(m, jmax_l, nlayers, nf; tol_rel=1e-10)

Zero out floating-point rounding errors in `m[j, il, k]` that are
smaller in magnitude than `tol_rel × mean_positive_mass`. Larger
negatives are left alone so they become visible in test assertions.
"""
function _clip_tiny_negatives!(m::Array{Float64,3}, jmax_l::Int,
                               nlayers::Int, nf::Int; tol_rel::Float64=1e-10)
    pos_sum = 0.0; pos_cnt = 0
    @inbounds for k in 1:nf, il in 1:nlayers, j in 1:jmax_l
        v = m[j, il, k]
        if v > 0
            pos_sum += v
            pos_cnt += 1
        end
    end
    mean_pos = pos_cnt > 0 ? pos_sum / pos_cnt : 1.0
    thresh = tol_rel * mean_pos
    @inbounds for k in 1:nf, il in 1:nlayers, j in 1:jmax_l
        if m[j, il, k] < 0 && -m[j, il, k] < thresh
            m[j, il, k] = 0.0
        end
    end
    return nothing
end

"""
    bed_elevation_from_mass(state, config, j, l=1) -> Float64

Return the total bed thickness (m) at node `j`, summed over all layers
and fractions, divided by `ρs·(1-n)`. This is NOT the bed elevation
itself — `state.zb[j, l]` is the elevation, tracked separately.

Provided as a diagnostic for checking whether the mass and elevation
trackers stay in sync.
"""
function bed_elevation_from_mass(state::CshoreState, config::CshoreConfig,
                                  j::Int, l::Int=1)
    ρs = config.sediment.sg * 1000.0
    one_minus_n = 1.0 - config.multifraction.porosity
    total = 0.0
    nlayers = size(state.bed_mass, 2)
    nf = size(state.bed_mass, 3)
    @inbounds for ilay in 1:nlayers, k in 1:nf
        total += state.bed_mass[j, ilay, k]
    end
    return total / (ρs * one_minus_n)
end

"""
    active_layer_fractions!(state, config, l)

Compute `state.active_frac[j, k]` — the per-cell virtual active-layer
fraction used by `sedtra!` for `comp[k]` weighting.

Uses a Hirano-Ribberink style adaptive active layer:

    DOD(j)   = facDOD × Hrms(j)        (depth of disturbance)
    n_full   = floor(DOD / layer_thickness)
    frac     = (DOD − n_full·layer_thickness) / layer_thickness   ∈ [0,1)
    w_l      = 1       for l = 1..n_full
             = frac    for l = n_full+1  (partial)
             = 0       otherwise

    active_frac[j,k] = Σ_l w_l · m[j,l,k] / Σ_k Σ_l w_l · m[j,l,k]

This is a *virtual* blend — `bed_mass` storage is untouched. Where waves
are strong the active layer averages over several storage layers, which
damps the composition jumps that a single `arrange_layers!` shift would
otherwise inject into `comp[k]`. Where Hrms → 0 the blend collapses back
to layer 1.

For `nf == 1` the result is trivially `[1.0]`.
"""
function active_layer_fractions!(state::CshoreState, config::CshoreConfig, l::Int)
    mf = config.multifraction
    nf = size(state.bed_mass, 3)
    nlayers = size(state.bed_mass, 2)
    jmax_l = state.jmax[l]
    layer_h = mf.layer_thickness
    facDOD = mf.facDOD

    # Single-grain shortcut — degenerate to 1.0.
    if nf ≤ 1
        @inbounds for j in 1:jmax_l
            state.active_frac[j, 1] = 1.0
        end
        return nothing
    end

    @inbounds for j in 1:jmax_l
        DOD = facDOD * state.hrms[j]
        if DOD ≤ 0.0
            # Collapse to layer 1
            s = 0.0
            for k in 1:nf
                s += state.bed_mass[j, 1, k]
            end
            if s > 0
                for k in 1:nf
                    state.active_frac[j, k] = state.bed_mass[j, 1, k] / s
                end
            else
                for k in 1:nf
                    state.active_frac[j, k] = mf.initial_fractions[k]
                end
            end
            continue
        end

        n_full = isfinite(DOD) ? floor(Int, DOD / layer_h) : 0
        frac = (DOD - n_full * layer_h) / layer_h   # ∈ [0,1)
        # Clamp into storage.
        if n_full ≥ nlayers
            n_full = nlayers
            frac = 0.0
        end

        # Weighted mass over the virtual active layer.
        total_mass = 0.0
        for il in 1:n_full
            for k in 1:nf
                total_mass += state.bed_mass[j, il, k]
            end
        end
        if frac > 0 && (n_full + 1) ≤ nlayers
            for k in 1:nf
                total_mass += frac * state.bed_mass[j, n_full + 1, k]
            end
        end

        if total_mass > 0
            for k in 1:nf
                s = 0.0
                for il in 1:n_full
                    s += state.bed_mass[j, il, k]
                end
                if frac > 0 && (n_full + 1) ≤ nlayers
                    s += frac * state.bed_mass[j, n_full + 1, k]
                end
                state.active_frac[j, k] = s / total_mass
            end
        else
            # Empty stack — fall back to initial distribution.
            for k in 1:nf
                state.active_frac[j, k] = mf.initial_fractions[k]
            end
        end
    end
    return nothing
end

"""
    smooth_active_composition!(state, config, l)

Apply a mass-conserving 1-2-1 tridiagonal smooth to `state.active_frac`
along the cross-shore axis, per fraction, then renormalize each cell to
sum=1. Kills the short-wavelength composition noise that would otherwise
couple into the flux divergence in `sedtra!`.

Smoothing composition upstream (the source field) is cleaner than smoothing
fluxes downstream, because the fraction field is the origin of the
instability.
"""
function smooth_active_composition!(state::CshoreState, config::CshoreConfig, l::Int)
    nf = size(state.active_frac, 2)
    nf ≤ 1 && return nothing
    jmax_l = state.jmax[l]
    jmax_l ≥ 3 || return nothing
    # Unified smoothing convention: physical length wins over pass count.
    dx_ref = sum(view(state.dxf, 1:(jmax_l - 1))) / (jmax_l - 1)
    n_passes = smoothing_passes(config.multifraction.composition_smoothing_length,
                                dx_ref, config.multifraction.n_composition_smooth)
    n_passes ≤ 0 && return nothing

    @inbounds for k in 1:nf
        for _ in 1:n_passes
            smooth_tridiagonal!(view(state.active_frac, 1:jmax_l, k))
        end
    end

    # Renormalize each cell so fractions sum to 1 (smoothing can introduce
    # tiny drift, and the downstream code assumes sum=1).
    @inbounds for j in 1:jmax_l
        s = 0.0
        for k in 1:nf
            v = state.active_frac[j, k]
            if v < 0.0
                state.active_frac[j, k] = 0.0
            else
                s += v
            end
        end
        if s > 0
            inv_s = 1.0 / s
            for k in 1:nf
                state.active_frac[j, k] *= inv_s
            end
        end
    end
    return nothing
end

function mix_top_layer!(state::CshoreState, config::CshoreConfig, l::Int)
    mf = config.multifraction
    mf.process_mixtoplayer || return nothing
    nf = size(state.bed_mass, 3)
    nf ≤ 1 && return nothing   # single-grain — nothing to mix
    nlayers = size(state.bed_mass, 2)
    nlayers ≤ 1 && return nothing

    jmax_l = state.jmax[l]
    layer_h = mf.layer_thickness
    total_stack_h = nlayers * layer_h
    facDOD = mf.facDOD

    @inbounds for j in 1:jmax_l
        # Depth of disturbance = facDOD × Hrms at this node
        DOD = facDOD * state.hrms[j]
        DOD > 0 || continue

        # Determine how many layers are fully above DOD, and how much
        # of the n_mix-th layer is partially within the mixed zone.
        # Convention: layer 1 is active (top), layer nlayers is deepest.
        # Layer `il` spans depth [(il-1)*layer_h, il*layer_h] below surface.
        n_full = isfinite(DOD) ? floor(Int, DOD / layer_h) : 0
        if n_full == 0
            n_full = 1   # at least mix the top layer
        end
        n_mix = min(n_full, nlayers)

        # Linear blend between the per-layer mean and each layer's own
        # composition, with blend factor `f = min(1, total_thickness / DOD)`.
        # When DOD > total stack, f = 1 (full mixing).
        #    mass_new = mass_mean * f + mass_old * (1 - f)
        f = min(1.0, total_stack_h / DOD)

        # Compute per-fraction mean over top n_mix layers
        for k in 1:nf
            s = 0.0
            for il in 1:n_mix
                s += state.bed_mass[j, il, k]
            end
            mean_k = s / n_mix
            # Write the blend back to each mixed layer
            for il in 1:n_mix
                old = state.bed_mass[j, il, k]
                state.bed_mass[j, il, k] = mean_k * f + old * (1.0 - f)
            end
        end
        # Total per-layer mass is preserved because the sum of `mean_k * f
        # + old * (1-f)` over the mixed layers equals the sum of the
        # original masses over those layers.
    end
    return nothing
end
