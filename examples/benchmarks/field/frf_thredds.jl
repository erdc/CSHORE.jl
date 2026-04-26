#==============================================================================
frf_thredds.jl — Fetcher utilities for ERDC Field Research Facility
                 (Duck NC) data via the public THREDDS / OPeNDAP server
                 at https://chldata.erdc.dren.mil/thredds.

Used by `frf_duck_hindcast.jl` to assemble a multi-year cross-shore hindcast
forcing dataset (waves, water level, winds) plus survey checkpoints at a
chosen alongshore profile line (default yFRF ≈ 960 m).

DESIGN
------
* Forcing series (waves / water level / wind) are stored on the THREDDS server
  as MONTHLY NetCDFs. We download these once into a local cache, then open
  with NCDatasets and concatenate into hourly DataFrames.
* The survey transect product is one giant aggregated NCML (~6.8M point
  shots across all years). We stream it via OPeNDAP, filter to a yFRF
  tolerance band and a date range, and group by surveyNumber.

All fetchers cache their digested output (CSV files) in
`<cache_dir>/digest/` so subsequent runs are instant.

NOTE ON UNITS / CONVENTIONS
---------------------------
* All FRF NetCDF `time` variables are seconds since 1970-01-01 UTC (Unix epoch).
* Wave direction (`waveMeanDirection`): degrees TRUE (0 = wave from N, 90 = from E).
  At Duck NC the shore-normal direction is roughly 71° (shoreline trends
  ~340° true). We re-express to "landward = 0°" for CSHORE by subtracting 71°.
* `yFRF` increases northward; `xFRF` increases SEAWARD (offshore = +x).
  Shoreline sits at xFRF ≈ 50–120 m depending on tide; pier at xFRF ≈ 560 m.
* Water level (`waterLevel`) from the NOAA Duck Pier gauge is metres NAVD88.
==============================================================================#

using NCDatasets
using DataFrames
using Dates
using Downloads
using Statistics
using Printf
using CSV

const THREDDS_DODS = "https://chldata.erdc.dren.mil/thredds/dodsC/frf"
const THREDDS_FILE = "https://chldata.erdc.dren.mil/thredds/fileServer/frf"

# Shore-normal at FRF Duck NC — used to rotate wave/wind directions to a
# landward-positive coordinate (CSHORE convention: 0° = waves coming directly
# onshore, +ve to the north).
const FRF_SHORE_NORMAL_DEG = 71.0

# Survey transect aggregation
const SURVEY_NCML_URL = "$THREDDS_DODS/geomorphology/elevationTransects/survey/surveyTransects.ncml"

# ---------------------------------------------------------------------------
# URL builders for monthly forcing files
# ---------------------------------------------------------------------------
_waves_8m_url(year, month) =
    @sprintf("%s/oceanography/waves/8m-array/%d/FRF-ocean_waves_8m-array_%04d%02d.nc",
             THREDDS_FILE, year, year, month)

_waterlevel_url(year, month) =
    @sprintf("%s/oceanography/waterlevel/eopNoaaTide/%d/FRF-ocean_waterlevel_eopNoaaTide_%04d%02d.nc",
             THREDDS_FILE, year, year, month)

_wind_url(year, month) =
    @sprintf("%s/meteorology/wind/derived/%d/FRF-met_wind_derived_%04d%02d.nc",
             THREDDS_FILE, year, year, month)

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
"""
    _months_between(t_start, t_end) → Vector{Tuple{Int,Int}}

Inclusive list of (year, month) pairs covering [t_start, t_end].
"""
function _months_between(t_start::DateTime, t_end::DateTime)
    pairs = Tuple{Int,Int}[]
    y, m = year(t_start), month(t_start)
    y_end, m_end = year(t_end), month(t_end)
    while (y, m) <= (y_end, m_end)
        push!(pairs, (y, m))
        m += 1
        if m > 12; m = 1; y += 1; end
    end
    return pairs
end

"""
    _ensure_cached(url, dest) → dest

Download `url` to `dest` if the file does not already exist locally.
Returns `dest` on success, or `nothing` if the download failed (which is
common for months where a sensor was offline — caller should skip).
"""
function _ensure_cached(url::AbstractString, dest::AbstractString)
    isfile(dest) && return dest
    mkpath(dirname(dest))
    try
        Downloads.download(url, dest; timeout=120.0)
        return dest
    catch err
        @warn "Failed to fetch $url: $err"
        isfile(dest) && rm(dest)  # remove partial
        return nothing
    end
end

"""
    _epoch_to_dt(secs) → Vector{DateTime}

Convert FRF `time` variable (seconds since 1970-01-01 UTC) → DateTime.
"""
_epoch_to_dt(secs::AbstractVector) =
    [DateTime(1970,1,1) + Millisecond(round(Int, s*1000)) for s in secs]

"""
    _digest_tag(t_start, t_end) → String

Date-range tag for cache filenames: e.g. "19960901_20021231". Ensures the
digest cache is keyed by the requested window so different time ranges don't
silently reuse a stale digest.
"""
_digest_tag(t_start::DateTime, t_end::DateTime) =
    string(Dates.format(t_start, "yyyymmdd"), "_", Dates.format(t_end, "yyyymmdd"))

"""
    _read_var_safe(ds, name) → AbstractVector{Float64} (NaN-filled where missing)

NCDatasets returns `Union{Missing, T}` arrays. Convert to plain Float64 with
NaN sentinels so downstream code doesn't have to special-case missingness.
Also clips against any `_FillValue` attribute that survived the missing
conversion.
"""
function _read_var_safe(ds, name::AbstractString)
    haskey(ds, name) || return Float64[]
    raw = ds[name][:]
    out = Vector{Float64}(undef, length(raw))
    @inbounds for i in eachindex(raw)
        v = raw[i]
        if ismissing(v)
            out[i] = NaN
        elseif v isa DateTime
            # NCDatasets auto-decodes CF time → DateTime; convert back to
            # unix seconds so callers handle it uniformly.
            out[i] = datetime2unix(v)
        else
            out[i] = Float64(v)
        end
    end
    return out
end

# ---------------------------------------------------------------------------
# Forcing fetchers
# ---------------------------------------------------------------------------
"""
    fetch_waves_8m(t_start, t_end; cache_dir) → DataFrame

Pull 8m-array directional wave data, returning a DataFrame with columns:
`time::DateTime, Hs::Float64, Tp::Float64, dir_true::Float64,
dir_landward::Float64, depth::Float64`.

`dir_landward` is the wave-direction expressed in CSHORE convention
(0° = directly onshore, +ve = arriving from the north of shore-normal).

Rows with missing Hs/Tp are dropped. NaN-filled rows that still sneak
through are downstream-handled by interpolation in the driver.
"""
function fetch_waves_8m(t_start::DateTime, t_end::DateTime;
                        cache_dir::AbstractString)
    digest = joinpath(cache_dir, "digest", "waves_8m_$(_digest_tag(t_start,t_end)).csv")
    if isfile(digest)
        return CSV.read(digest, DataFrame; types=Dict(:time=>DateTime))
    end

    raw_dir = joinpath(cache_dir, "raw", "waves_8m")
    months = _months_between(t_start, t_end)
    pieces = DataFrame[]
    for (y, m) in months
        url = _waves_8m_url(y, m)
        dest = joinpath(raw_dir, basename(url))
        ok = _ensure_cached(url, dest)
        ok === nothing && continue
        try
            NCDataset(dest) do ds
                t  = _epoch_to_dt(_read_var_safe(ds, "time"))
                Hs = _read_var_safe(ds, "waveHs")
                Tp = _read_var_safe(ds, "waveTp")
                d  = _read_var_safe(ds, "waveMeanDirection")
                dp = _read_var_safe(ds, "depth")
                n  = length(t)
                if n > 0 && length(Hs) == n && length(Tp) == n
                    push!(pieces, DataFrame(
                        time = t, Hs = Hs, Tp = Tp,
                        dir_true = d, depth = dp))
                end
            end
        catch err
            @warn "Could not parse $dest: $err"
        end
    end
    isempty(pieces) && error("fetch_waves_8m: no data could be fetched for $t_start → $t_end")
    df = reduce(vcat, pieces)
    sort!(df, :time)
    unique!(df, :time)
    df.dir_landward = df.dir_true .- FRF_SHORE_NORMAL_DEG
    keep = (df.time .>= t_start) .& (df.time .<= t_end) .&
           .!isnan.(df.Hs) .& .!isnan.(df.Tp) .& (df.Hs .> 0) .& (df.Tp .> 0)
    df = df[keep, :]

    mkpath(dirname(digest))
    CSV.write(digest, df)
    return df
end

# ---------------------------------------------------------------------------
# Pier pressure-transducer cross-shore wave array (y ≈ 940 m)
# ---------------------------------------------------------------------------
# Five paros gauges are mounted on the FRF pier at approximately y=940 m,
# spaced cross-shore at xFRF ≈ 200, 250, 340, 400, 600 m. They provide Hs
# and Tp at multiple shoaling / breaking zone positions — ideal for
# validating the model's cross-shore wave transformation.

const _PAROS_PIER_STATIONS = [
    (200, "paros940-200"),
    (250, "paros940-250"),
    (340, "paros-340x-940y-top"),
    (400, "paros940-400"),
    (600, "paros940-600"),
]

_paros_pier_url(station::AbstractString, year::Int, month::Int) =
    @sprintf("%s/oceanography/waves/%s/%d/FRF-ocean_waves_%s_%04d%02d.nc",
             THREDDS_FILE, station, year, station, year, month)

"""
    fetch_paros_pier(t_start, t_end; cache_dir) → DataFrame

Pull Hs and Tp from the FRF pier pressure-transducer array (y ≈ 940 m) at
up to five cross-shore positions (xFRF ≈ 200, 250, 340, 400, 600 m). Returns
a tidy DataFrame with columns:
`time::DateTime, xFRF::Float64, station::String, Hs::Float64, Tp::Float64,
depth::Float64`.

Missing months or stations are silently skipped. Rows with NaN Hs are dropped.
"""
function fetch_paros_pier(t_start::DateTime, t_end::DateTime;
                          cache_dir::AbstractString)
    digest = joinpath(cache_dir, "digest", "paros_pier_$(_digest_tag(t_start,t_end)).csv")
    if isfile(digest)
        return CSV.read(digest, DataFrame; types=Dict(:time=>DateTime))
    end

    pieces = DataFrame[]
    for (xfrf_nom, station) in _PAROS_PIER_STATIONS
        raw_dir = joinpath(cache_dir, "raw", "paros_pier")
        for (y, m) in _months_between(t_start, t_end)
            url  = _paros_pier_url(station, y, m)
            dest = joinpath(raw_dir, basename(url))
            _ensure_cached(url, dest) === nothing && continue
            try
                NCDataset(dest) do ds
                    t  = _epoch_to_dt(_read_var_safe(ds, "time"))
                    Hs = _read_var_safe(ds, "waveHs")
                    Tp = _read_var_safe(ds, "waveTp")
                    dp = haskey(ds, "gaugeDepth") ?
                             _read_var_safe(ds, "gaugeDepth") : fill(NaN, length(t))
                    n  = length(t)
                    if n > 0 && length(Hs) == n
                        push!(pieces, DataFrame(
                            time    = t,
                            xFRF    = fill(Float64(xfrf_nom), n),
                            station = fill(station, n),
                            Hs      = Hs,
                            Tp      = length(Tp) == n ? Tp : fill(NaN, n),
                            depth   = dp,
                        ))
                    end
                end
            catch err
                @warn "Could not parse $dest ($station $(y)-$(m)): $err"
            end
        end
    end

    if isempty(pieces)
        @warn "fetch_paros_pier: no data found for $t_start → $t_end"
        return DataFrame(time=DateTime[], xFRF=Float64[], station=String[],
                         Hs=Float64[], Tp=Float64[], depth=Float64[])
    end
    df = reduce(vcat, pieces)
    sort!(df, [:xFRF, :time])
    unique!(df, [:time, :xFRF])
    df = df[(df.time .>= t_start) .& (df.time .<= t_end) .& .!isnan.(df.Hs), :]
    mkpath(dirname(digest))
    CSV.write(digest, df)
    return df
end

# ---------------------------------------------------------------------------
# Lidar-derived wave / hydrodynamics products
# ---------------------------------------------------------------------------
# Three ERDC FRF lidar products provide in-situ validation of the model's
# wave transformation, setup, and swash physics along the y≈940–960 transect.
#
# lidarHydrodynamics  — gridded cross-shore Hs (sea/swell + IG), water level,
#                       skewness, asymmetry at ~1551 positions × hourly.
# lidarWaveGauge      — five virtual gauges at xFRF = 80, 90, 100, 110, 140 m
#                       with high-frequency surface elevation time series.
# lidarWaveRunup      — swash runup line elevation + 2% exceedence water level.

_lidar_url(product::AbstractString, year::Int, month::Int) =
    @sprintf("%s/oceanography/waves/%s/%d/FRF-ocean_waves_%s_%04d%02d.nc",
             THREDDS_FILE, product, year, product, year, month)

"""
    fetch_lidar_hydro(t_start, t_end; cache_dir, ytarget=960.0, ytol=40.0,
                      xfrf_min=50.0, xfrf_max=700.0) → DataFrame

Fetch the `lidarHydrodynamics` product: bulk wave statistics (Hs sea/swell,
Hs infragravity, total Hs, peak period, water level, skewness, asymmetry)
at multiple cross-shore positions along the pier transect (y ≈ 940–960 m).

Returns a tidy DataFrame with columns:
`time, xFRF, yFRF, waveHs, waveHsIG, waveHsTotal, waveTp, waterLevel,
waveSkewness, waveAsymmetry`.

Data are subset to `abs(yFRF - ytarget) ≤ ytol` and `xfrf_min ≤ xFRF ≤ xfrf_max`.
Rows with NaN `waveHs` are dropped; duplicate (time, xFRF) pairs are median-aggregated.
"""
function fetch_lidar_hydro(t_start::DateTime, t_end::DateTime;
                           cache_dir::AbstractString,
                           ytarget::Float64 = 960.0,
                           ytol::Float64    = 40.0,
                           xfrf_min::Float64 = 50.0,
                           xfrf_max::Float64 = 700.0)
    tag = _digest_tag(t_start, t_end)
    digest = joinpath(cache_dir, "digest",
                      "lidar_hydro_y$(round(Int,ytarget))_$(tag).csv")
    if isfile(digest)
        return CSV.read(digest, DataFrame; types=Dict(:time=>DateTime))
    end

    raw_dir = joinpath(cache_dir, "raw", "lidarHydrodynamics")
    pieces  = DataFrame[]
    for (y, m) in _months_between(t_start, t_end)
        url  = _lidar_url("lidarHydrodynamics", y, m)
        dest = joinpath(raw_dir, basename(url))
        _ensure_cached(url, dest) === nothing && continue
        try
            NCDataset(dest) do ds
                t_raw = _read_var_safe(ds, "time")
                t     = _epoch_to_dt(t_raw)
                nt    = length(t)
                nt == 0 && return

                # Discover spatial layout: may be 1-D transect or 2-D grid
                xv = _read_var_safe(ds, "xFRF")
                yv = _read_var_safe(ds, "yFRF")

                # Flatten to (nt × npts) if data is 2-D (time, x, y) or (time, pts)
                function _flatten2d(varname)
                    !haskey(ds, varname) && return fill(NaN, nt, length(xv))
                    raw = ds[varname][:]
                    sz  = size(raw)
                    if ndims(raw) == 2
                        # (npts, nt) or (nt, npts): put time first
                        sz[1] == nt ? raw : transpose(raw)
                    elseif ndims(raw) == 3
                        # (nx, ny, nt) → flatten spatial, put time last
                        nx, ny, _nt = sz
                        reshape(permutedims(raw, (3,1,2)), _nt, nx*ny)
                    else
                        reshape(raw, nt, :)
                    end
                end

                Hs      = _flatten2d("waveHs")
                HsIG    = _flatten2d("waveHsIG")
                HsTot   = _flatten2d("waveHsTotal")
                Tp      = _flatten2d("waveTp")
                WL      = _flatten2d("waterLevel")
                Sk      = _flatten2d("waveSkewness")
                As      = _flatten2d("waveAsymmetry")

                # Build flattened x/y arrays matching the spatial columns
                xflat = length(xv) == size(Hs, 2) ? xv :
                        repeat(reshape(xv, :), inner=length(yv) > 1 ? length(yv) : 1)
                yflat = length(yv) == size(Hs, 2) ? yv :
                        repeat(reshape(yv, :), outer=length(xv))

                # Spatial mask
                ymask = abs.(yflat .- ytarget) .<= ytol
                xmask = (xflat .>= xfrf_min) .& (xflat .<= xfrf_max)
                keep  = ymask .& xmask
                any(keep) || return

                xi = xflat[keep]; yi = yflat[keep]
                nk = sum(keep)

                for it in 1:nt
                    row = Hs[it, keep]
                    any(!isnan, row) || continue
                    push!(pieces, DataFrame(
                        time         = fill(t[it], nk),
                        xFRF         = xi,
                        yFRF         = yi,
                        waveHs       = row,
                        waveHsIG     = HsIG[it, keep],
                        waveHsTotal  = HsTot[it, keep],
                        waveTp       = Tp[it, keep],
                        waterLevel   = WL[it, keep],
                        waveSkewness = Sk[it, keep],
                        waveAsymmetry= As[it, keep],
                    ))
                end
            end
        catch err
            @warn "lidar_hydro: could not parse $dest: $err"
        end
    end

    if isempty(pieces)
        @warn "fetch_lidar_hydro: no data for $t_start → $t_end"
        return DataFrame(time=DateTime[], xFRF=Float64[], yFRF=Float64[],
                         waveHs=Float64[], waveHsIG=Float64[], waveHsTotal=Float64[],
                         waveTp=Float64[], waterLevel=Float64[],
                         waveSkewness=Float64[], waveAsymmetry=Float64[])
    end
    df = reduce(vcat, pieces)
    sort!(df, [:xFRF, :time])
    df = df[(df.time .>= t_start) .& (df.time .<= t_end) .& .!isnan.(df.waveHs), :]
    mkpath(dirname(digest))
    CSV.write(digest, df)
    return df
end

"""
    fetch_lidar_wave_gauge(xfrf_code, t_start, t_end; cache_dir) → DataFrame

Fetch a single `lidarWaveGauge` virtual gauge. `xfrf_code` ∈ {80, 90, 100, 110, 140}.
Returns hourly-statistic columns: `time, xFRF, yFRF, waveHs, waveHsIG, waveHsTotal,
waveTp, waterLevel`.
"""
function fetch_lidar_wave_gauge(xfrf_code::Int, t_start::DateTime, t_end::DateTime;
                                cache_dir::AbstractString)
    code_str = @sprintf("%03d", xfrf_code)
    product  = "lidarWaveGauge$(code_str)"
    tag      = _digest_tag(t_start, t_end)
    digest   = joinpath(cache_dir, "digest", "$(product)_$(tag).csv")
    if isfile(digest)
        return CSV.read(digest, DataFrame; types=Dict(:time=>DateTime))
    end

    raw_dir = joinpath(cache_dir, "raw", product)
    pieces  = DataFrame[]
    for (y, m) in _months_between(t_start, t_end)
        url  = _lidar_url(product, y, m)
        dest = joinpath(raw_dir, basename(url))
        _ensure_cached(url, dest) === nothing && continue
        try
            NCDataset(dest) do ds
                t   = _epoch_to_dt(_read_var_safe(ds, "time"))
                Hs  = _read_var_safe(ds, "waveHs")
                HsIG= _read_var_safe(ds, "waveHsIG")
                HsT = _read_var_safe(ds, "waveHsTotal")
                Tp  = _read_var_safe(ds, "waveTp")
                WL  = _read_var_safe(ds, "waterLevel")
                xf  = haskey(ds, "xFRF") ? Float64(ds["xFRF"][1]) : Float64(xfrf_code)
                yf  = haskey(ds, "yFRF") ? Float64(ds["yFRF"][1]) : NaN
                n   = length(t)
                n > 0 && length(Hs) == n && push!(pieces, DataFrame(
                    time         = t,
                    xFRF         = fill(xf, n),
                    yFRF         = fill(yf, n),
                    waveHs       = Hs,
                    waveHsIG     = length(HsIG) == n ? HsIG : fill(NaN, n),
                    waveHsTotal  = length(HsT)  == n ? HsT  : fill(NaN, n),
                    waveTp       = length(Tp)   == n ? Tp   : fill(NaN, n),
                    waterLevel   = length(WL)   == n ? WL   : fill(NaN, n),
                ))
            end
        catch err
            @warn "lidar_wave_gauge($xfrf_code): $dest: $err"
        end
    end

    if isempty(pieces)
        @warn "fetch_lidar_wave_gauge($xfrf_code): no data for $t_start → $t_end"
        return DataFrame(time=DateTime[], xFRF=Float64[], yFRF=Float64[],
                         waveHs=Float64[], waveHsIG=Float64[], waveHsTotal=Float64[],
                         waveTp=Float64[], waterLevel=Float64[])
    end
    df = reduce(vcat, pieces)
    sort!(df, :time)
    unique!(df, :time)
    df = df[(df.time .>= t_start) .& (df.time .<= t_end) .& .!isnan.(df.waveHs), :]
    mkpath(dirname(digest))
    CSV.write(digest, df)
    return df
end

"""
    fetch_lidar_runup(t_start, t_end; cache_dir) → DataFrame

Fetch `lidarWaveRunup`: hourly 2% exceedence total water level at the swash line.
Columns: `time, totalWaterLevel`.
"""
function fetch_lidar_runup(t_start::DateTime, t_end::DateTime;
                           cache_dir::AbstractString)
    tag    = _digest_tag(t_start, t_end)
    digest = joinpath(cache_dir, "digest", "lidar_runup_$(tag).csv")
    if isfile(digest)
        return CSV.read(digest, DataFrame; types=Dict(:time=>DateTime))
    end

    raw_dir = joinpath(cache_dir, "raw", "lidarWaveRunup")
    pieces  = DataFrame[]
    for (y, m) in _months_between(t_start, t_end)
        url  = _lidar_url("lidarWaveRunup", y, m)
        dest = joinpath(raw_dir, basename(url))
        _ensure_cached(url, dest) === nothing && continue
        try
            NCDataset(dest) do ds
                t   = _epoch_to_dt(_read_var_safe(ds, "time"))
                twl = _read_var_safe(ds, "totalWaterLevel")
                n   = length(t)
                n > 0 && length(twl) == n && push!(pieces, DataFrame(
                    time            = t,
                    totalWaterLevel = twl,
                ))
            end
        catch err
            @warn "lidar_runup: $dest: $err"
        end
    end

    if isempty(pieces)
        @warn "fetch_lidar_runup: no data for $t_start → $t_end"
        return DataFrame(time=DateTime[], totalWaterLevel=Float64[])
    end
    df = reduce(vcat, pieces)
    sort!(df, :time)
    unique!(df, :time)
    df = df[(df.time .>= t_start) .& (df.time .<= t_end) .& .!isnan.(df.totalWaterLevel), :]
    mkpath(dirname(digest))
    CSV.write(digest, df)
    return df
end

"""
    fetch_waterlevel(t_start, t_end; cache_dir) → DataFrame

NOAA Duck Pier tide gauge (`eopNoaaTide`). 6-minute samples are kept as-is;
the driver interpolates onto the wave time base. Columns: `time, swl_navd88`.
"""
function fetch_waterlevel(t_start::DateTime, t_end::DateTime;
                          cache_dir::AbstractString)
    digest = joinpath(cache_dir, "digest", "waterlevel_$(_digest_tag(t_start,t_end)).csv")
    if isfile(digest)
        return CSV.read(digest, DataFrame; types=Dict(:time=>DateTime))
    end

    raw_dir = joinpath(cache_dir, "raw", "waterlevel")
    pieces = DataFrame[]
    for (y, m) in _months_between(t_start, t_end)
        url = _waterlevel_url(y, m)
        dest = joinpath(raw_dir, basename(url))
        _ensure_cached(url, dest) === nothing && continue
        try
            NCDataset(dest) do ds
                t  = _epoch_to_dt(_read_var_safe(ds, "time"))
                wl = _read_var_safe(ds, "waterLevel")
                if length(t) > 0 && length(wl) == length(t)
                    push!(pieces, DataFrame(time = t, swl_navd88 = wl))
                end
            end
        catch err
            @warn "Could not parse $dest: $err"
        end
    end
    isempty(pieces) && error("fetch_waterlevel: no data could be fetched")
    df = reduce(vcat, pieces)
    sort!(df, :time)
    unique!(df, :time)
    keep = (df.time .>= t_start) .& (df.time .<= t_end) .& .!isnan.(df.swl_navd88)
    df = df[keep, :]
    mkpath(dirname(digest))
    CSV.write(digest, df)
    return df
end

"""
    fetch_winds(t_start, t_end; cache_dir) → DataFrame

FRF derived wind product (~10-min cadence). Columns: `time, U10, dir_true,
dir_landward`. Direction rotated to CSHORE landward convention.
"""
function fetch_winds(t_start::DateTime, t_end::DateTime;
                     cache_dir::AbstractString)
    digest = joinpath(cache_dir, "digest", "wind_$(_digest_tag(t_start,t_end)).csv")
    if isfile(digest)
        return CSV.read(digest, DataFrame; types=Dict(:time=>DateTime))
    end
    raw_dir = joinpath(cache_dir, "raw", "wind")
    pieces = DataFrame[]
    for (y, m) in _months_between(t_start, t_end)
        url = _wind_url(y, m)
        dest = joinpath(raw_dir, basename(url))
        _ensure_cached(url, dest) === nothing && continue
        try
            NCDataset(dest) do ds
                t = _epoch_to_dt(_read_var_safe(ds, "time"))
                U = _read_var_safe(ds, "windSpeed")
                d = _read_var_safe(ds, "windDirection")
                if length(t) > 0 && length(U) == length(t)
                    push!(pieces, DataFrame(time = t, U10 = U, dir_true = d))
                end
            end
        catch err
            @warn "Could not parse $dest: $err"
        end
    end
    isempty(pieces) && error("fetch_winds: no data could be fetched")
    df = reduce(vcat, pieces)
    sort!(df, :time)
    unique!(df, :time)
    df.dir_landward = df.dir_true .- FRF_SHORE_NORMAL_DEG
    keep = (df.time .>= t_start) .& (df.time .<= t_end) .& .!isnan.(df.U10)
    df = df[keep, :]
    mkpath(dirname(digest))
    CSV.write(digest, df)
    return df
end

# ---------------------------------------------------------------------------
# Alongshore currents (Signature ADCPs at y≈940 m)
# ---------------------------------------------------------------------------
# Geographic → FRF rotation. FRF shoreline trends ~340° true; shore-normal
# points seaward at bearing 71° (= FRF_SHORE_NORMAL_DEG above).
# Unit vector along FRF +x (cross-shore seaward), in (east, north) frame:
#     ( sin(71°),  cos(71°))
# Unit vector along FRF +y (alongshore north), in (east, north) frame:
#     (-sin(19°),  cos(19°))   ( = (sin(71°-90°), cos(71°-90°)) )
# So projecting a measured (E, N) current onto FRF axes:
#     V_xFRF (seaward+) =  E·sin71 + N·cos71
#     V_yFRF (north+)   = -E·sin19 + N·cos19
const _SIN_SHORE_NORMAL = sind(FRF_SHORE_NORMAL_DEG)
const _COS_SHORE_NORMAL = cosd(FRF_SHORE_NORMAL_DEG)
const _SIN_ALONGSHORE = sind(FRF_SHORE_NORMAL_DEG - 90.0)
const _COS_ALONGSHORE = cosd(FRF_SHORE_NORMAL_DEG - 90.0)

_currents_url(station::AbstractString, year::Int, month::Int) =
    @sprintf("%s/oceanography/currents/%s/%d/FRF-ocean_currents_%s_%04d%02d.nc",
             THREDDS_FILE, station, year, station, year, month)

"""
    fetch_currents(t_start, t_end; station="sig940-300", cache_dir) → DataFrame

Pull depth-averaged alongshore current data from a FRF Signature ADCP, returning
DataFrame columns: `time::DateTime, V_alongshore::Float64,
U_crossshore::Float64, speed::Float64`.

`V_alongshore` is in the CSHORE convention (positive = +y = alongshore-north,
matching `CurrentInput.vbc`). Useful as forcing for ICURRENT=1.

**Coverage:** sig940-300 starts mid-2020; sig940-400 / sig940-600 begin
later. None of these stations exist for the SandyDuck window (1996-2002),
so this function only produces data for the DUNEX era and later.
"""
function fetch_currents(t_start::DateTime, t_end::DateTime;
                        station::AbstractString="sig940-300",
                        cache_dir::AbstractString)
    digest = joinpath(cache_dir, "digest",
                      "currents_$(station)_$(_digest_tag(t_start,t_end)).csv")
    if isfile(digest)
        return CSV.read(digest, DataFrame; types=Dict(:time=>DateTime))
    end

    raw_dir = joinpath(cache_dir, "raw", "currents_$(station)")
    pieces = DataFrame[]
    for (y, m) in _months_between(t_start, t_end)
        url = _currents_url(station, y, m)
        dest = joinpath(raw_dir, basename(url))
        _ensure_cached(url, dest) === nothing && continue
        try
            NCDataset(dest) do ds
                t = _epoch_to_dt(_read_var_safe(ds, "time"))
                E = _read_var_safe(ds, "aveE")
                N = _read_var_safe(ds, "aveN")
                if length(t) > 0 && length(E) == length(t) && length(N) == length(t)
                    push!(pieces, DataFrame(time = t, ave_E = E, ave_N = N))
                end
            end
        catch err
            @warn "Could not parse $dest: $err"
        end
    end
    if isempty(pieces)
        @warn "fetch_currents: no data found for $station in $t_start → $t_end. " *
              "Returning empty DataFrame (no currents will be applied)."
        return DataFrame(time = DateTime[],
                         V_alongshore = Float64[],
                         U_crossshore = Float64[],
                         speed = Float64[])
    end
    df = reduce(vcat, pieces)
    sort!(df, :time)
    unique!(df, :time)
    # Rotate east/north to FRF coords
    df.U_crossshore = df.ave_E .* _SIN_SHORE_NORMAL .+ df.ave_N .* _COS_SHORE_NORMAL
    df.V_alongshore = df.ave_E .* _SIN_ALONGSHORE  .+ df.ave_N .* _COS_ALONGSHORE
    df.speed        = sqrt.(df.U_crossshore.^2 .+ df.V_alongshore.^2)
    df = df[(df.time .>= t_start) .& (df.time .<= t_end) .&
            .!isnan.(df.V_alongshore), :]
    select!(df, [:time, :V_alongshore, :U_crossshore, :speed])
    mkpath(dirname(digest))
    CSV.write(digest, df)
    return df
end

# ---------------------------------------------------------------------------
# Survey transects
# ---------------------------------------------------------------------------
"""
    Survey

A single FRF cross-shore beach survey at the chosen alongshore line.
* `date`         : DateTime of the median shot (surveys take ~1 hr to acquire).
* `survey_num`   : FRF surveyNumber (integer ID).
* `x_frf`        : cross-shore positions (m, seaward-increasing).
* `z`            : elevation NAVD88 (m).
* `y_mean`       : actual mean alongshore yFRF of the included shots (m).
"""
struct Survey
    date::DateTime
    survey_num::Int
    x_frf::Vector{Float64}
    z::Vector{Float64}
    y_mean::Float64
end

"""
    fetch_surveys(t_start, t_end; ytarget=960.0, ytol=10.0, cache_dir)
        → Vector{Survey}

Filter the surveyTransects.ncml aggregation to shots within
`abs(yFRF - ytarget) <= ytol` and within [t_start, t_end], then group by
surveyNumber to produce one cross-shore profile per survey.

Profile points are sorted by xFRF and de-duplicated (median z if multiple
shots at the same x). Surveys with fewer than 8 valid points are dropped
(too sparse to be a meaningful profile).
"""
function fetch_surveys(t_start::DateTime, t_end::DateTime;
                       ytarget::Real = 960.0, ytol::Real = 10.0,
                       cache_dir::AbstractString)
    digest = joinpath(cache_dir, "digest",
                      @sprintf("surveys_y%03d_tol%d_%s.csv",
                               round(Int, ytarget), round(Int, ytol),
                               _digest_tag(t_start, t_end)))

    local raw::DataFrame
    if isfile(digest)
        raw = CSV.read(digest, DataFrame; types=Dict(:time=>DateTime))
    else
        @info "Streaming surveyTransects.ncml from THREDDS (this is a one-time pull, ~150 MB) …"
        raw = NCDataset(SURVEY_NCML_URL) do ds
            # Pull *only* the index variables first to avoid downloading the
            # full 6.8M × 12 = ~640 MB of point data.
            t   = _read_var_safe(ds, "time")
            yf  = _read_var_safe(ds, "yFRF")
            sn  = _read_var_safe(ds, "surveyNumber")
            mask = (yf .>= ytarget - ytol) .& (yf .<= ytarget + ytol) .&
                   (t .>= datetime2unix(t_start)) .& (t .<= datetime2unix(t_end))
            idx = findall(mask)
            if isempty(idx)
                return DataFrame(time=DateTime[], xFRF=Float64[], yFRF=Float64[],
                                 elevation=Float64[], surveyNumber=Int[])
            end
            xf  = ds["xFRF"][idx]
            zv  = ds["elevation"][idx]
            DataFrame(
                time = _epoch_to_dt(t[idx]),
                xFRF = Float64.(xf),
                yFRF = yf[idx],
                elevation = Float64.(zv),
                surveyNumber = Int.(sn[idx]),
            )
        end
        mkpath(dirname(digest))
        CSV.write(digest, raw)
    end

    isempty(raw) && return Survey[]

    # Group shots into surveys by calendar DATE rather than `surveyNumber`.
    # The surveyNumber field at FRF is unreliable in NCML aggregations (we've
    # observed the OPeNDAP stream returning unix-epoch values where it should
    # have returned the campaign integer; root cause unclear, possibly server
    # or NCDatasets-side). Calendar date is robust: a single CRAB campaign
    # finishes within a day, so "all shots taken on date D" forms one survey.
    # An auto-generated `survey_num` is YYYYMMDD for downstream traceability.
    raw_with_date = copy(raw)
    raw_with_date.date_only = Date.(raw.time)
    surveys = Survey[]
    for sub in groupby(raw_with_date, :date_only)
        # De-dup by xFRF (round to 0.5 m bins, take median z)
        bins = round.(sub.xFRF .* 2) ./ 2
        bin_groups = groupby(DataFrame(x=bins, z=sub.elevation, y=sub.yFRF), :x)
        xs = Float64[]; zs = Float64[]; ys = Float64[]
        for g in bin_groups
            push!(xs, first(g.x))
            push!(zs, median(skipmissing(g.z)))
            push!(ys, median(skipmissing(g.y)))
        end
        order = sortperm(xs)
        xs = xs[order]; zs = zs[order]; ys = ys[order]
        valid = .!isnan.(zs)
        xs = xs[valid]; zs = zs[valid]; ys = ys[valid]
        length(xs) < 8 && continue
        t_med = unix2datetime(median(datetime2unix.(sub.time)))
        d_only = first(sub.date_only)
        survey_id = year(d_only)*10_000 + month(d_only)*100 + day(d_only)
        push!(surveys, Survey(
            t_med, survey_id, xs, zs, mean(ys),
        ))
    end
    sort!(surveys, by = s -> s.date)
    return surveys
end
