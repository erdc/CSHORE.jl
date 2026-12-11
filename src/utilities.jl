# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).


"""
    trapz_integrate(y, dx) -> Float64

Trapezoidal integration with uniform spacing `dx`.
"""
function trapz_integrate(y::AbstractVector{Float64}, dx::Float64)
    n = length(y)
    n < 2 && return 0.0
    s = 0.0
    @inbounds for j in 1:n-1
        s += (y[j] + y[j+1])
    end
    return 0.5 * dx * s
end

"""
    smooth_tridiagonal!(v, nsmooth=1)

In-place smoothing `v[j] ← (v[j-1] + 2·v[j] + v[j+1])/4`, `nsmooth` passes; end nodes unchanged.
"""
function smooth_tridiagonal!(v::AbstractVector{Float64}, nsmooth::Int=1)
    n = length(v)
    n < 3 && return v
    tmp = similar(v)
    for _ in 1:nsmooth
        @inbounds begin
            tmp[1] = v[1]
            tmp[n] = v[n]
            for j in 2:n-1
                tmp[j] = 0.25 * (v[j-1] + 2 * v[j] + v[j+1])
            end
            copyto!(v, tmp)
        end
    end
    return v
end

"""
    extrapolate_boundary!(v)

Linearly extrapolate the two end nodes of `v` from the interior.
"""
function extrapolate_boundary!(v::AbstractVector{Float64})
    n = length(v)
    if n ≥ 3
        v[1] = 2 * v[2] - v[3]
        v[n] = 2 * v[n-1] - v[n-2]
    end
    return v
end

"""
    smooth_boxcar!(v, npt)

cshore.f `SMOOTH`: (2·npt+1)-point running mean, the window shrinking symmetrically at the ends.
"""
function smooth_boxcar!(v::AbstractVector{Float64}, npt::Int)
    n = length(v)
    (n < 2 || npt < 1) && return v
    raw = copy(v)
    @inbounds for j in 1:n
        jsta = j - npt; jend = j + npt
        if jsta < 1
            jsta = 1; jend = 2j - 1
        end
        if jend > n
            jsta = 2j - n; jend = n
        end
        s = 0.0
        for jj in jsta:jend; s += raw[jj]; end
        v[j] = s / (jend - jsta + 1)
    end
    return v
end

_nint(x::Real) = round(Int, x, RoundNearestTiesAway)

"""
    window_hrms_max(config)

The largest BC-window Hrms, cshore.f `maxval(HRMSBC)` (BOTTOM 2364): with window-mean field forcing the
last `hrmsbc` slot is the end-time value, not a window, and is left out.
"""
function window_hrms_max(config)
    h = config.boundary.hrmsbc
    n = (config.user.forcing.window_mean && !lab_units(config.user) && length(h) > 1) ? length(h) - 1 : length(h)
    return maximum(view(h, 1:n))
end

"""
    fortran_npt(config, itime, hrms1), fortran_npe(config, itime, hrms1)

cshore.f `NPT` (SMOOTH half-width) and `NPE` (EXTRAPO length): from the largest BC-window Hrms
(`window_hrms_max`, BOTTOM 2364-2365) in the first window, then from the window's offshore Hrms (main 1322-1327).
"""
function fortran_npt(config, itime::Integer, hrms1::Real)
    dx = config.grid.dx
    itime <= 1 && return 1 + _nint(window_hrms_max(config) / dx)
    n = 1 + _nint(hrms1 / dx)
    if is_morphodynamic(config.user) && has_porous(config.user) && hrms1 < 0.05
        n += _nint(hrms1 / dx)
    end
    return n
end
function fortran_npe(config, itime::Integer, hrms1::Real)
    dx2 = 2.0 * config.grid.dx
    itime <= 1 && return 1 + _nint(window_hrms_max(config) / dx2)
    return 1 + _nint(hrms1 / dx2)
end

"""
    smooth_field!(v, config, hrms1; itime = 0)

Smoother selected by `Solver.smoothing_operator`: `:tridiagonal` or `:fortran_boxcar`
(`hrms1` = the window's offshore Hrms).
"""
function smooth_field!(v::AbstractVector{Float64}, config, hrms1::Float64; itime::Int = 0)
    if config.user.solver.smoothing_operator === :fortran_boxcar
        return smooth_boxcar!(v, itime == 0 ? 1 + _nint(hrms1 / config.grid.dx) :
                                 fortran_npt(config, itime, hrms1))
    end
    return smooth_tridiagonal!(v)
end

"""
    extrapo_taper!(f, j1, j2, npe)

cshore.f `EXTRAPO`: taper `f` linearly from `f[j1-1]` to zero over `npe` nodes, then zero through `j2`.
"""
function extrapo_taper!(f::AbstractVector{Float64}, j1::Int, j2::Int, npe::Int)
    jj = j1 + npe
    if jj <= j2
        y = f[j1 - 1]
        dely = y / (npe + 1)
        @inbounds for j in 1:npe
            f[j1 - 1 + j] = y - dely * j
        end
        @inbounds f[jj:j2] .= 0.0
    elseif j1 <= j2
        @inbounds f[j1:j2] .= 0.0
    end
    return f
end

"""
    segment_value(x, v, xq) -> Float64

cshore.f BOTTOM mapping of a per-segment input (FBINP, VEGINP …): the value `v[K]` of the segment
with `x[K] < xq ≤ x[K+1]`.
"""
function segment_value(x::AbstractVector{<:Real}, v::AbstractVector{<:Real}, xq::Real)
    n = length(x)
    n == length(v) || throw(DimensionMismatch("x and v must be same length"))
    n ≤ 1 && return n == 0 ? 0.0 : Float64(v[1])
    xq ≤ x[1] && return Float64(v[1])
    xq > x[n] && return Float64(v[n - 1])
    lo, hi = 1, n
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        if x[mid] < xq
            lo = mid
        else
            hi = mid
        end
    end
    return Float64(v[lo])
end

"""
    segment_interp(x, y, xq) -> Float64

cshore.f BOTTOM linear interpolation of an input profile (ZBINP, ZPINP): along the segment with
`x[K] < xq ≤ x[K+1]`, `y[1]` at or seaward of `x[1]`, `y[end]` landward of `x[end]`.
"""
function segment_interp(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, xq::Real)
    n = length(x)
    n == length(y) || throw(DimensionMismatch("x and y must be same length"))
    n ≤ 1 && return n == 0 ? 0.0 : Float64(y[1])
    xq ≤ x[1] && return Float64(y[1])
    xq > x[n] && return Float64(y[n])
    lo, hi = 1, n
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        if x[mid] < xq
            lo = mid
        else
            hi = mid
        end
    end
    return Float64(y[lo] + (xq - x[lo]) * ((y[hi] - y[lo]) / (x[hi] - x[lo])))
end

"""
    interp1(x, y, xq) -> Float64

Linear interpolation of `y(x)` at `xq`, flat outside; `x` ascending.
"""
function interp1(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, xq::Real)
    n = length(x)
    n == length(y) || throw(DimensionMismatch("x and y must be same length"))
    if n == 0
        return 0.0
    elseif n == 1
        return Float64(y[1])
    end
    if xq ≤ x[1]
        return Float64(y[1])
    elseif xq ≥ x[n]
        return Float64(y[n])
    end
    lo, hi = 1, n
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        if x[mid] ≤ xq
            lo = mid
        else
            hi = mid
        end
    end
    x1, x2 = x[lo], x[hi]
    y1, y2 = y[lo], y[hi]
    t = (xq - x1) / (x2 - x1)
    return Float64(y1 + t * (y2 - y1))
end

"""
    FLOOR_FILL_COVER

Cover (m) beyond which a finite floor at an input point reads as "no floor" in `floor_interp`.
"""
const FLOOR_FILL_COVER = 10.0

"""
    FLOOR_NONE_COVER

Cover (m) given to a node without a floor when the run has floors elsewhere (`apply_initial_bathymetry!`).
"""
const FLOOR_NONE_COVER = 1000.0

"""
    floor_interp(x, h, z, xq, zq, fill_cover) -> Float64

Erosion floor at node `xq` (bed `zq`) from floors `h` at input points `x` (bed `z`). A point has no
floor when `h` is `-Inf` or `z - h > fill_cover`. Linear between two floors; at a structure edge the
node takes the nearer point (its cover on the floor side), the floor winning the midpoint.
"""
function floor_interp(x::AbstractVector{<:Real}, h::AbstractVector{<:Real},
                      z::AbstractVector{<:Real}, xq::Real, zq::Real, fill_cover::Real)
    n = length(x)
    (n == length(h) == length(z)) || throw(DimensionMismatch("x, h and z must be same length"))
    n == 0 && return -Inf
    n == 1 && return Float64(h[1])
    xq ≤ x[1] && return Float64(h[1])
    xq ≥ x[n] && return Float64(h[n])
    lo, hi = 1, n
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        if x[mid] ≤ xq
            lo = mid
        else
            hi = mid
        end
    end
    a, b = h[lo], h[hi]
    na = a == -Inf || z[lo] - a > fill_cover
    nb = b == -Inf || z[hi] - b > fill_cover
    if (!na && !nb) || (na && nb && isfinite(a) && isfinite(b))
        t = (xq - x[lo]) / (x[hi] - x[lo])
        return Float64(a + t * (b - a))
    end
    dlo = xq - x[lo]; dhi = x[hi] - xq
    i = if na == nb
        dlo <= dhi ? lo : hi
    elseif !na
        dlo <= dhi ? lo : hi
    else
        dhi <= dlo ? hi : lo
    end
    hv = h[i]
    (i == lo ? na : nb) && return Float64(hv)
    xq == x[i] && return Float64(hv)
    return Float64(zq - (z[i] - hv))
end

"""
    layer_bottom_interp(x, top, bot, xq) -> Float64

Bottom of a permeable layer at node `xq` from its `top` and `bot` at input points `x`. Linear,
except between a point with a layer (`top > bot`) and one without: the nearer point's thickness
under the interpolated top, the layer winning the midpoint (as `floor_interp`).
"""
function layer_bottom_interp(x::AbstractVector{<:Real}, top::AbstractVector{<:Real},
                             bot::AbstractVector{<:Real}, xq::Real)
    n = length(x)
    (n == length(top) == length(bot)) || throw(DimensionMismatch("x, top and bot must be same length"))
    (n <= 1 || xq <= x[1] || xq >= x[n]) && return interp1(x, bot, xq)
    lo, hi = 1, n
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        if x[mid] <= xq
            lo = mid
        else
            hi = mid
        end
    end
    la = top[lo] > bot[lo]; lb = top[hi] > bot[hi]
    la == lb && return interp1(x, bot, xq)
    dlo = xq - x[lo]; dhi = x[hi] - xq
    i = la ? (dlo <= dhi ? lo : hi) : (dhi <= dlo ? hi : lo)
    xq == x[i] && return Float64(bot[i])
    return Float64(interp1(x, top, xq) - (top[i] - bot[i]))
end

"""
    time_series_interp(t_in, v_in, t) -> Float64

Piecewise-constant lookup: `v_in[i]` for `t` in `[t_in[i], t_in[i+1])`, end values outside.
"""
function time_series_interp(t_in::AbstractVector{<:Real},
                            v_in::AbstractVector{<:Real},
                            t::Real)
    n = length(t_in)
    n == length(v_in) || throw(DimensionMismatch("t_in and v_in must match"))
    n == 0 && return 0.0
    if t ≤ t_in[1]
        return Float64(v_in[1])
    elseif t ≥ t_in[n]
        return Float64(v_in[n])
    end
    lo, hi = 1, n
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        if t_in[mid] ≤ t
            lo = mid
        else
            hi = mid
        end
    end
    return Float64(v_in[lo])
end

"""
    erfcc(x)

Complementary error function: `SpecialFunctions.erfc`, or `erfcc_nr` with
`Solver.fortran_numerics`.
"""
erfcc(x::Real) = _FORTRAN_NUM[] ? erfcc_nr(x) : erfc(x)

function erfcc_nr(x::Real)
    z = abs(x)
    t = 1.0 / (1.0 + 0.5 * z)
    r = t * exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 +
        t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 +
        t * (-1.13520398 + t * (1.48851587 +
        t * (-0.82215223 + t * 0.17087277)))))))))
    return x < 0 ? 2.0 - r : r
end

const MASS_LEDGER = Dict{String,Float64}()
const _LEDGER_ON = Ref{Int}(0)
const _LEDGER_LOCK = ReentrantLock()
@inline _ledger_on() = _LEDGER_ON[] == 1

const _NUMERICS_GATE = Threads.Condition()
const _NUMERICS_RUNS = Ref(0)
const _NUMERICS_KEY = Ref((false, false))
_numerics_key(config) = (config.user.solver.fortran_numerics, config.user.numerics.mass_ledger)

"""
    _with_numerics(f, config)

Call `f()` with `pif`, `erfcc` and the mass ledger set from `config` (`Solver.fortran_numerics`,
`Numerics.mass_ledger`). The flags are process-wide, so a call waits while calls with other settings
run; calls with the same settings run together. Nested calls in a task reuse the outer setting and
must not change it.
"""
function _with_numerics(f, config)
    key = _numerics_key(config)
    held = get(task_local_storage(), :cshore_numerics, nothing)
    if held !== nothing
        held == key && return f()
        throw(ArgumentError("a CSHORE run with fortran_numerics = $(held[1]), mass_ledger = $(held[2]) " *
                            "cannot start one with fortran_numerics = $(key[1]), mass_ledger = $(key[2]) " *
                            "inside it; run it after the first returns, or in another task"))
    end
    lock(_NUMERICS_GATE) do
        while _NUMERICS_RUNS[] > 0 && _NUMERICS_KEY[] != key
            wait(_NUMERICS_GATE)
        end
        _NUMERICS_RUNS[] += 1
        _NUMERICS_KEY[] = key
        _FORTRAN_NUM[] = key[1]
        _LEDGER_ON[] = key[2] ? 1 : 0
    end
    try
        return task_local_storage(f, :cshore_numerics, key)
    finally
        lock(_NUMERICS_GATE) do
            _NUMERICS_RUNS[] -= 1
            notify(_NUMERICS_GATE)
        end
    end
end

@inline function _ledger_vol(state::CshoreState, l::Int)
    s = 0.0
    @inbounds for j in 1:state.jmax[l]
        s += state.zb[j, l] * state.dxc[j]
    end
    return s
end
function _ledger_add!(key::String, dv::Float64)
    @lock _LEDGER_LOCK MASS_LEDGER[key] = get(MASS_LEDGER, key, 0.0) + dv
    return nothing
end


"""
    _text_lines(path) -> Vector{String}

`readlines(path)` with a leading UTF-8 byte-order mark (U+FEFF, written by Excel and Notepad) removed.
"""
function _text_lines(path::AbstractString)
    lines = readlines(path)
    isempty(lines) || (lines[1] = String(lstrip(==('﻿'), lines[1])))
    return lines
end

"""
    _csv_lines(path) -> Vector{String}

The non-blank lines of a CSV file, stripped, without a byte-order mark; an empty file is an `ArgumentError`.
"""
function _csv_lines(path::AbstractString)
    lines = String[strip(l) for l in _text_lines(path) if !isempty(strip(l))]
    isempty(lines) && throw(ArgumentError("$path is empty"))
    return lines
end
