# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    ProvenanceConfig

Source regions: `source_labels`, and `source_mask`, the source index (1..n_sources) of each grid node.
"""
struct ProvenanceConfig
    n_sources::Int
    source_labels::Vector{String}
    source_mask::Vector{Int}
end

function ProvenanceConfig(source_labels::Vector{String}, source_mask::Vector{Int})
    n = length(source_labels)
    n >= 1 || throw(ArgumentError("n_sources must be ≥ 1"))
    all(1 .<= source_mask .<= n) ||
        throw(ArgumentError("source_mask values must be in 1..$(n)"))
    return ProvenanceConfig(n, source_labels, source_mask)
end

"""
    ProvenanceState

Provenance ledger.
"""
mutable struct ProvenanceState
    bed_mass_src::Array{Float64, 3}
    bed_mass_src_sub::Array{Float64, 3}
    exported_src::Matrix{Float64}
    imported_src::Matrix{Float64}
end
ProvenanceState(bms::Array{Float64, 3}, sub::Array{Float64, 3}) =
    ProvenanceState(bms, sub, zeros(size(bms, 2), size(bms, 3)), zeros(size(bms, 2), size(bms, 3)))
ProvenanceState(bms::Array{Float64, 3}) = ProvenanceState(bms, zeros(size(bms)))

function _check_source_mask(prov_cfg::ProvenanceConfig, jmax::Int)
    length(prov_cfg.source_mask) >= jmax || throw(ArgumentError(
        "ProvenanceConfig.source_mask has $(length(prov_cfg.source_mask)) entries but the grid has $jmax nodes: " *
        "give one source per grid node (state.xb[1:$jmax], which includes any fine band)"))
    return nothing
end

"""
    init_provenance(prov_config, state, config) -> ProvenanceState

Initialize the ledger: all mass at node j belongs to source `source_mask[j]`. Needs a single line and
the finite-volume bed (`mode = :extended`): the default mode's cshore.f CHANGE moves `zb` without
`bed_mass`.

The ledger labels the window's surface layer (`bed_mass_src`) and the layers below it
(`bed_mass_src_sub`). Routed along their fluxes: the wave/current transport sub-steps, aeolian
transport and creep, with what they carry across a boundary in `exported_src` / `imported_src`.
Reconciled cell by cell (a gain takes the source mix of the neighbours that lost mass in the same
step, else the cell's own): avalanching, and the column changes that come from the floor (thaw,
refreezing, the buried and frozen stores, the substrate), whose sediment carries no source label.
"""
function init_provenance(prov_cfg::ProvenanceConfig,
                         state::CshoreState,
                         config::CshoreConfig)
    (config.user.mode === :cshore_f || config.user.solver.exner === :fortran_change) && throw(ArgumentError(
        "provenance follows bed_mass, which the default mode's cshore.f CHANGE does not move: " *
        "use mode = :extended with Solver exner = :finite_volume"))
    config.grid.nl == 1 || throw(ArgumentError(
        "provenance keeps one ledger and supports a single cross-shore line (this run has $(config.grid.nl))"))
    nn = config.grid.nn
    nf = nfractions(multifraction(config.user))
    ns = prov_cfg.n_sources
    jmax = state.jmax[1]
    _check_source_mask(prov_cfg, jmax)

    bed_mass_src = zeros(Float64, nn, nf, ns)
    bed_mass_sub = zeros(Float64, nn, nf, ns)
    nl = size(state.bed_mass, 2)

    @inbounds for j in 1:jmax
        s = prov_cfg.source_mask[j]
        for k in 1:nf
            bed_mass_src[j, k, s] = state.bed_mass[j, 1, k]
            for il in 2:nl
                bed_mass_sub[j, k, s] += state.bed_mass[j, il, k]
            end
        end
    end

    return ProvenanceState(bed_mass_src, bed_mass_sub)
end

"""
    step_provenance!(prov, prov_cfg, bed_mass_before, state, config, l;
                     route_transport=true, pickup=state.pickup_fractions, outlet=:seaward)

Update the ledger after one morphodynamic sub-step: route the transport along the face fluxes
recovered from `pickup` (kg/m², erosion positive; cells visited upstream → downstream, net exchange),
then reconcile the surface and buried boxes against the bed. The net pickup leaves (or enters) through
the `outlet` boundary, `:seaward` or `:landward`, and is booked in `exported_src` / `imported_src`.
`route_transport = false` skips the routing (for calls where `pickup` is stale).
"""
function step_provenance!(prov::ProvenanceState,
                           prov_cfg::ProvenanceConfig,
                           bed_mass_before::Matrix{Float64},
                           state::CshoreState,
                           config::CshoreConfig,
                           l::Int;
                           route_transport::Bool=true,
                           pickup::AbstractMatrix{Float64}=state.pickup_fractions,
                           outlet::Symbol=:seaward)
    outlet in (:seaward, :landward) || throw(ArgumentError("step_provenance!: outlet must be :seaward or :landward"))
    jmax = state.jmax[l]
    jmax < 3 && return nothing
    _check_source_mask(prov_cfg, jmax)
    nf  = size(state.bed_mass, 3)
    ns  = prov_cfg.n_sources
    bms = prov.bed_mass_src
    sub = prov.bed_mass_src_sub
    dxc = state.dxc
    nl  = size(state.bed_mass, 2)

    F     = zeros(Float64, jmax + 1)
    cout  = zeros(Float64, jmax, ns)
    inflw = zeros(Float64, jmax, ns)
    indeg = zeros(Int, jmax)
    queue = Int[]
    r1    = zeros(Float64, jmax)
    mixb  = zeros(Float64, ns)
    r2    = zeros(Float64, jmax)

    @inbounds for k in 1:nf
        if route_transport
            F[jmax+1] = 0.0
            if outlet === :landward
                g = 0.0
                for j in 1:jmax; F[jmax+1] += pickup[j, k] * dxc[j]; g += abs(pickup[j, k]) * dxc[j]; end
                abs(F[jmax+1]) <= 1e-12 * g && (F[jmax+1] = 0.0)
            end
            for j in jmax:-1:1
                F[j] = F[j+1] - pickup[j, k] * dxc[j]
            end
            if outlet === :landward
                F[1] = 0.0
            else
                abs(F[1]) <= 1e-12 * (1.0 + abs(F[2])) && (F[1] = 0.0)
            end
            fill!(indeg, 0); fill!(inflw, 0.0); fill!(cout, 0.0)
            for (jb, Fin) in ((1, F[1]), (jmax, -F[jmax+1]))
                Fin > 0.0 || continue
                _mixvec!(mixb, bms, sub, jb, k, ns, prov_cfg)
                for s in 1:ns
                    inflw[jb, s] += Fin * mixb[s]
                    prov.imported_src[k, s] += Fin * mixb[s]
                end
            end
            for j in 1:jmax
                (j > 1    && F[j]   >  1e-14) && (indeg[j] += 1)
                (j < jmax && F[j+1] < -1e-14) && (indeg[j] += 1)
            end
            empty!(queue); for j in 1:jmax; indeg[j] == 0 && push!(queue, j); end
            head = 1
            while head <= length(queue)
                j = queue[head]; head += 1
                I = 0.0; for s in 1:ns; I += inflw[j, s]; end
                O = (F[j+1] > 0 ? F[j+1] : 0.0) + (F[j] < 0 ? -F[j] : 0.0)
                btot = 0.0; for s in 1:ns; btot += bms[j, k, s]; end
                if O <= I
                    Isafe = max(I, 1e-300)
                    for s in 1:ns
                        cout[j, s] = I > 1e-14 ? inflw[j, s] / Isafe : 0.0
                        bms[j, k, s] += (I - O) * inflw[j, s] / Isafe / dxc[j]
                    end
                else
                    E = O - I
                    for s in 1:ns
                        bmix = btot > 1e-14 ? bms[j, k, s] / btot : _mix(sub, j, k, s, ns, prov_cfg)
                        cout[j, s] = (inflw[j, s] + E * bmix) / O
                        bms[j, k, s] = max(0.0, bms[j, k, s] - E * bmix / dxc[j])
                    end
                end
                if j < jmax && F[j+1] > 1e-14
                    for s in 1:ns; inflw[j+1, s] += F[j+1] * cout[j, s]; end
                    indeg[j+1] -= 1; indeg[j+1] == 0 && push!(queue, j+1)
                elseif j == jmax && F[jmax+1] > 0.0
                    for s in 1:ns; prov.exported_src[k, s] += F[jmax+1] * cout[jmax, s]; end
                end
                if j > 1 && F[j] < -1e-14
                    for s in 1:ns; inflw[j-1, s] += -F[j] * cout[j, s]; end
                    indeg[j-1] -= 1; indeg[j-1] == 0 && push!(queue, j-1)
                elseif j == 1 && F[1] < 0.0
                    for s in 1:ns; prov.exported_src[k, s] += -F[1] * cout[1, s]; end
                end
            end
        end

        for j in 1:jmax
            t1 = 0.0; t2 = 0.0
            for s in 1:ns; t1 += bms[j, k, s]; t2 += sub[j, k, s]; end
            a2 = 0.0; for il in 2:nl; a2 += state.bed_mass[j, il, k]; end
            r1[j] = state.bed_mass[j, 1, k] - t1
            r2[j] = a2 - t2
            if r1[j] > 1e-14 && r2[j] < -1e-14
                m = min(r1[j], -r2[j]); _move!(sub, bms, j, k, m, ns, prov_cfg, mixb)
                r1[j] -= m; r2[j] += m
            elseif r1[j] < -1e-14 && r2[j] > 1e-14
                m = min(-r1[j], r2[j]); _move!(bms, sub, j, k, m, ns, prov_cfg, mixb)
                r1[j] += m; r2[j] -= m
            end
        end
        for j in 1:jmax
            r1[j] < -1e-14 && _scale_out!(bms, j, k, -r1[j], ns)
            r2[j] < -1e-14 && _scale_out!(sub, j, k, -r2[j], ns)
        end
        for j in 1:jmax
            for (L, rr) in ((bms, r1[j]), (sub, r2[j]))
                rr > 1e-14 || continue
                lossL = j > 1    ? max(-(r1[j-1] + r2[j-1]), 0.0) : 0.0
                lossR = j < jmax ? max(-(r1[j+1] + r2[j+1]), 0.0) : 0.0
                if lossL + lossR > 1e-14
                    for (jn, w) in ((j - 1, lossL), (j + 1, lossR))
                        w > 0 || continue
                        share = rr * w / (lossL + lossR)
                        _mixvec!(mixb, bms, sub, jn, k, ns, prov_cfg)
                        for s in 1:ns; L[j, k, s] += share * mixb[s]; end
                    end
                else
                    _mixvec!(mixb, L, sub, j, k, ns, prov_cfg)
                    for s in 1:ns; L[j, k, s] += rr * mixb[s]; end
                end
            end
            for s in 1:ns
                bms[j, k, s] < 0.0 && (bms[j, k, s] = 0.0)
                sub[j, k, s] < 0.0 && (sub[j, k, s] = 0.0)
            end
        end
    end
    return nothing
end


@inline function _mix(A, B, j, k, s, ns, prov_cfg)
    ta = 0.0; for q in 1:ns; ta += A[j, k, q]; end
    ta > 1e-14 && return A[j, k, s] / ta
    tb = 0.0; for q in 1:ns; tb += B[j, k, q]; end
    tb > 1e-14 && return B[j, k, s] / tb
    return s == prov_cfg.source_mask[j] ? 1.0 : 0.0
end
@inline _mix(A, j, k, s, ns, prov_cfg) = _mix(A, A, j, k, s, ns, prov_cfg)
@inline function _mixvec!(buf, A, B, j, k, ns, prov_cfg)
    for s in 1:ns; buf[s] = _mix(A, B, j, k, s, ns, prov_cfg); end
    return buf
end
@inline function _move!(from, to, j, k, m, ns, prov_cfg, buf)
    _mixvec!(buf, from, to, j, k, ns, prov_cfg)
    for s in 1:ns
        x = m * buf[s]
        to[j, k, s] += x; from[j, k, s] = max(0.0, from[j, k, s] - x)
    end
end
@inline function _scale_out!(L, j, k, m, ns)
    t = 0.0; for s in 1:ns; t += L[j, k, s]; end
    t > 1e-14 || return
    f = max(0.0, 1.0 - m / t)
    for s in 1:ns; L[j, k, s] *= f; end
end

"""
    provenance_fractions(prov, j, k) -> Vector{Float64}

Source fractions of surface-layer fraction k at node j (sum 1, or all zero if empty).
"""
function provenance_fractions(prov::ProvenanceState, j::Int, k::Int)
    ns = size(prov.bed_mass_src, 3)
    total = 0.0
    for s in 1:ns
        total += prov.bed_mass_src[j, k, s]
    end
    fracs = Vector{Float64}(undef, ns)
    if total > 0
        for s in 1:ns
            fracs[s] = prov.bed_mass_src[j, k, s] / total
        end
    else
        fill!(fracs, 0.0)
    end
    return fracs
end
