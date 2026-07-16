# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

#==============================================================================
avalanche.jl — Underwater angle-of-repose enforcement.

Post-bed-update relaxation pass that limits the underwater bed slope to
±tanphi by redistributing mass across over-steep face pairs. Mass-conservative
and hardbottom-aware. Operates ONLY on cell pairs where BOTH cells are
underwater (swldep > 0); above-water slopes are left to the hillslope
diffusion module (which permits steep dry-land scarps at a slower relaxation
rate).

This is the mechanism most coastal morphodynamic models (XBeach, Delft3D)
call "avalanching" — when wave-driven excavation produces a face steeper than
the sediment's angle of repose, sand slumps down to relax the slope. CSHORE's
FORTRAN reference relies on the slope-corrected bedload formula to do this
implicitly, which works under realistic forcing but can fail under prolonged
constant-storm stress tests (e.g. the Tuktoyaktuk 14-day idealized bluff
diagnostic) where the wet-zone divergence concentrates erosion faster than
slope-corrected bedload can spread it.

Algorithm:
- Iterate face-by-face. For each face where |zb[j+1] - zb[j]| / dx > tanphi
  AND both cells have swldep > 0, redistribute mass between the two cells
  so the slope reaches exactly ±tanphi while preserving (zb[j] + zb[j+1]).
- Each fix may steepen an adjacent face, so iterate until no more violations
  or a max-sweep cap (defensive, should converge in O(scarp length / dx)
  iterations).
- Bed-mass bookkeeping mirrors `apply_hillslope_diffusion!` — surface layer
  fractions are adjusted proportionally to current composition.
==============================================================================#

@inline function _apply_avalanche_dz!(state::CshoreState, config::CshoreConfig,
                                       j::Int, l::Int, dz::Float64,
                                       mass_per_m::Float64, nf::Int)
    abs(dz) > 1e-15 || return
    state.zb[j, l] += dz
    total_surf = 0.0
    @inbounds for k in 1:nf
        total_surf += max(0.0, state.bed_mass[j, 1, k])
    end
    dm_total = dz * mass_per_m
    if total_surf > 0.0
        @inbounds for k in 1:nf
            frac_k = max(0.0, state.bed_mass[j, 1, k]) / total_surf
            state.bed_mass[j, 1, k] += dm_total * frac_k
            if state.bed_mass[j, 1, k] < 0.0
                state.bed_mass[j, 1, k] = 0.0
            end
        end
    elseif dm_total > 0.0
        @inbounds for k in 1:nf
            state.bed_mass[j, 1, k] +=
                dm_total * config.multifraction.initial_fractions[k]
        end
    end
    return
end

"""
    apply_underwater_avalanche!(state, config, l) -> nothing

Enforce |∂zb/∂x| ≤ tanphi on every cell face where both adjacent cells are
underwater (`swldep > 0`). Mass-conservative by construction (each fix moves
mass between the two cells without changing their sum). Hardbottom-aware:
faces where the avalanche would push either cell below `zb_hard` are skipped.

Set `config.avalanche.enabled = false` (or `tanphi ≤ 0`) to disable.
"""
function apply_underwater_avalanche!(state::CshoreState, config::CshoreConfig,
                                      l::Int)
    tanphi = config.sediment.tanphi
    tanphi > 0.0 || return nothing
    jmax = state.jmax[l]
    jmax >= 2 || return nothing

    dxf = state.dxf   # per-face spacing (== config.grid.dx on uniform grids)
    dxc = state.dxc   # cell widths
    uniform = !is_telescoping(config.grid)
    nf = size(state.bed_mass, 3)
    ρs = config.sediment.sg * 1000.0
    one_minus_n = 1.0 - config.multifraction.porosity
    mass_per_m = ρs * one_minus_n
    max_sweeps = 200

    for _sweep in 1:max_sweeps
        any_fix = false
        @inbounds for j in 1:(jmax - 1)
            jp1 = j + 1
            # Underwater gate — both cells must be below SWL.
            (state.swldep[j, l] > 0.0 && state.swldep[jp1, l] > 0.0) || continue
            max_face_dz = tanphi * dxf[j]   # per-face slope limit
            dz_face = state.zb[jp1, l] - state.zb[j, l]
            abs(dz_face) > max_face_dz || continue
            target_gap = sign(dz_face) * max_face_dz
            local zb_new_j, zb_new_jp1
            if uniform
                # Legacy symmetric split (bit-identical on uniform grids):
                # enforce slope = ±tanphi while preserving (zb[j] + zb[jp1])
                tot = state.zb[j, l] + state.zb[jp1, l]
                zb_new_j   = 0.5 * (tot - target_gap)
                zb_new_jp1 = 0.5 * (tot + target_gap)
            else
                # Volume-conserving split on non-uniform cells:
                # dz_j·dxc[j] + dz_jp1·dxc[jp1] = 0 with the gap forced to
                # target_gap. (Reduces to the symmetric split when dxc equal.)
                gap_change = target_gap - dz_face
                wsum = dxc[j] + dxc[jp1]
                zb_new_j   = state.zb[j, l]   - gap_change * dxc[jp1] / wsum
                zb_new_jp1 = state.zb[jp1, l] + gap_change * dxc[j]   / wsum
            end
            # Hardbottom guards — skip face if relaxation would breach either bed.
            zh_j   = state.zb_hard[j, l]
            zh_jp1 = state.zb_hard[jp1, l]
            if (zh_j   > -1e20 && zb_new_j   < zh_j)   ||
               (zh_jp1 > -1e20 && zb_new_jp1 < zh_jp1)
                continue
            end
            _apply_avalanche_dz!(state, config, j,   l, zb_new_j   - state.zb[j,   l], mass_per_m, nf)
            _apply_avalanche_dz!(state, config, jp1, l, zb_new_jp1 - state.zb[jp1, l], mass_per_m, nf)
            any_fix = true
        end
        any_fix || break
    end
    return nothing
end

"""
    apply_subaerial_avalanche!(state, config, l) -> nothing

Dry-slope angle-of-repose enforcement — the subaerial complement of
`apply_underwater_avalanche!`. Enforces |∂zb/∂x| ≤ `sediment.tanphi_dry`
on faces where AT LEAST ONE cell is above SWL (dry–dry faces on the bluff
and the mixed dry–wet face at the waterline, so failed material is delivered
into the swash where waves remove it). Same mass-conserving pairwise
relaxation and hardbottom guard as the underwater pass: only the thawed
layer above `zb_hard` can fail — the frozen core stands at any angle. This
is the discrete, thaw-gated slump/thermo-denudation response of an undercut
permafrost face.

Off when `tanphi_dry ≤ 0` (default — legacy behavior: dry slopes unlimited).
"""
function apply_subaerial_avalanche!(state::CshoreState, config::CshoreConfig,
                                     l::Int)
    tanphi_dry = config.sediment.tanphi_dry
    tanphi_dry > 0.0 || return nothing
    jmax = state.jmax[l]
    jmax >= 2 || return nothing

    dxf = state.dxf
    dxc = state.dxc
    uniform = !is_telescoping(config.grid)
    nf = size(state.bed_mass, 3)
    ρs = config.sediment.sg * 1000.0
    one_minus_n = 1.0 - config.multifraction.porosity
    mass_per_m = ρs * one_minus_n
    max_sweeps = 200

    for _sweep in 1:max_sweeps
        any_fix = false
        @inbounds for j in 1:(jmax - 1)
            jp1 = j + 1
            # Subaerial/mixed gate — complement of the underwater pass:
            # at least one cell above SWL.
            (state.swldep[j, l] > 0.0 && state.swldep[jp1, l] > 0.0) && continue
            max_face_dz = tanphi_dry * dxf[j]
            dz_face = state.zb[jp1, l] - state.zb[j, l]
            abs(dz_face) > max_face_dz || continue
            target_gap = sign(dz_face) * max_face_dz
            local zb_new_j, zb_new_jp1
            if uniform
                tot = state.zb[j, l] + state.zb[jp1, l]
                zb_new_j   = 0.5 * (tot - target_gap)
                zb_new_jp1 = 0.5 * (tot + target_gap)
            else
                gap_change = target_gap - dz_face
                wsum = dxc[j] + dxc[jp1]
                zb_new_j   = state.zb[j, l]   - gap_change * dxc[jp1] / wsum
                zb_new_jp1 = state.zb[jp1, l] + gap_change * dxc[j]   / wsum
            end
            # Hardbottom guards — the frozen core cannot fail.
            zh_j   = state.zb_hard[j, l]
            zh_jp1 = state.zb_hard[jp1, l]
            if (zh_j   > -1e20 && zb_new_j   < zh_j)   ||
               (zh_jp1 > -1e20 && zb_new_jp1 < zh_jp1)
                continue
            end
            _apply_avalanche_dz!(state, config, j,   l, zb_new_j   - state.zb[j,   l], mass_per_m, nf)
            _apply_avalanche_dz!(state, config, jp1, l, zb_new_jp1 - state.zb[jp1, l], mass_per_m, nf)
            any_fix = true
        end
        any_fix || break
    end
    return nothing
end
