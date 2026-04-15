#==============================================================================
data.jl -- Environmental data fetching utilities for CSHORE.jl.

Provides functions to download real-time and historical buoy observations
from NDBC, tidal water levels from NOAA CO-OPS, and convert them to
CSHORE-compatible boundary condition vectors.

This file is `include()`d inside `module CSHORE`, so types like
`BoundaryTimeSeries` are available without qualification. External packages
are imported with prefixes to avoid namespace pollution.
==============================================================================#

import HTTP
import JSON3
import CSV
import DataFrames: DataFrame, rename!, select!, Not, nrow
import Dates: DateTime, DateFormat, datetime2unix, unix2datetime, Second, Minute

# ---------------------------------------------------------------------------
# 1. fetch_ndbc_realtime
# ---------------------------------------------------------------------------

"""
    fetch_ndbc_realtime(station_id::String; parameter=:stdmet) -> DataFrame

Fetch the most recent 45 days of standard meteorological observations from an
NDBC station.

The `parameter` keyword selects the data product (`:stdmet`, `:spec`, `:swdir`,
etc.); it maps to the filename suffix at
`https://www.ndbc.noaa.gov/data/realtime2/`.

Returns a `DataFrame` with a `:time` column (`DateTime`) plus all available
numeric columns (`:WVHT`, `:DPD`, `:MWD`, `:WTMP`, `:WDIR`, `:WSPD`, etc.).
Missing values (coded as 99, 999, 9999, or 99.0 in the raw text) are replaced
with `missing`.

# Example
```julia
df = fetch_ndbc_realtime("44013")
```
"""
function fetch_ndbc_realtime(station_id::AbstractString; parameter::Symbol=:stdmet)
    url = "https://www.ndbc.noaa.gov/data/realtime2/$(station_id).$(parameter).txt"
    @info "Fetching NDBC realtime data" station_id url
    body = _http_get_text(url)
    return _parse_ndbc_text(body)
end

# ---------------------------------------------------------------------------
# 2. fetch_ndbc_historical
# ---------------------------------------------------------------------------

"""
    fetch_ndbc_historical(station_id::String; year::Int) -> DataFrame

Fetch a full year of historical standard-meteorological data from NDBC.

Data is served as gzipped text from
`https://www.ndbc.noaa.gov/view_text_file.php?filename={id}h{year}.txt.gz&dir=data/historical/stdmet/`.

Returns the same column format as [`fetch_ndbc_realtime`](@ref).

# Example
```julia
df = fetch_ndbc_historical("44013"; year=2020)
```
"""
function fetch_ndbc_historical(station_id::AbstractString; year::Int)
    filename = "$(station_id)h$(year).txt.gz"
    url = "https://www.ndbc.noaa.gov/view_text_file.php?filename=$(filename)&dir=data/historical/stdmet/"
    @info "Fetching NDBC historical data" station_id year url
    body = _http_get_text(url)
    return _parse_ndbc_text(body)
end

# ---------------------------------------------------------------------------
# 3. fetch_tides
# ---------------------------------------------------------------------------

"""
    fetch_tides(station_id::String; start_date::String, end_date::String,
                datum="NAVD") -> DataFrame

Fetch verified/preliminary water-level observations from the NOAA CO-OPS API.

Dates should be formatted as `"YYYYMMDD"` (e.g., `"20230101"`). The function
handles the CO-OPS 31-day request limit by splitting long ranges into chunks.

Returns a `DataFrame` with columns `:time` (`DateTime`) and `:water_level`
(`Float64`, metres relative to the requested datum).

# Example
```julia
df = fetch_tides("8518750"; start_date="20230601", end_date="20230701")
```
"""
function fetch_tides(station_id::AbstractString;
                     start_date::AbstractString,
                     end_date::AbstractString,
                     datum::AbstractString="NAVD")
    @info "Fetching NOAA CO-OPS tides" station_id start_date end_date datum

    # CO-OPS limits requests to 31 days; split into chunks if needed.
    dfmt   = DateFormat("yyyymmdd")
    d_start = Dates.Date(start_date, dfmt)
    d_end   = Dates.Date(end_date,   dfmt)
    d_start > d_end && error("start_date ($start_date) is after end_date ($end_date)")

    frames = DataFrame[]
    chunk_start = d_start
    while chunk_start <= d_end
        chunk_end = min(chunk_start + Dates.Day(30), d_end)
        cs = Dates.format(chunk_start, dfmt)
        ce = Dates.format(chunk_end,   dfmt)
        df_chunk = _fetch_tides_chunk(station_id, cs, ce, datum)
        nrow(df_chunk) > 0 && push!(frames, df_chunk)
        chunk_start = chunk_end + Dates.Day(1)
    end

    length(frames) == 0 && return DataFrame(time = DateTime[], water_level = Float64[])
    return reduce(vcat, frames)
end

function _fetch_tides_chunk(station_id, start_date, end_date, datum)
    url = string(
        "https://api.tidesandcurrents.noaa.gov/api/prod/datagetter?",
        "begin_date=", start_date,
        "&end_date=",  end_date,
        "&station=",   station_id,
        "&product=water_level",
        "&datum=",     datum,
        "&units=metric",
        "&time_zone=gmt",
        "&format=json",
        "&application=CSHORE.jl",
    )
    body = _http_get_text(url)
    js   = JSON3.read(body)

    # CO-OPS returns {"error": {"message": ...}} on failure
    if haskey(js, :error)
        msg = get(get(js, :error, Dict()), :message, "unknown error")
        @warn "CO-OPS API error" station_id start_date end_date msg
        return DataFrame(time = DateTime[], water_level = Float64[])
    end

    data = get(js, :data, nothing)
    data === nothing && return DataFrame(time = DateTime[], water_level = Float64[])

    times  = DateTime[]
    levels = Float64[]
    tfmt   = DateFormat("yyyy-mm-dd HH:MM")
    for rec in data
        t_str = string(get(rec, :t, ""))
        v_str = string(get(rec, :v, ""))
        isempty(t_str) && continue
        isempty(v_str) && continue
        t = try DateTime(t_str, tfmt) catch; continue end
        v = try parse(Float64, v_str) catch; continue end
        push!(times,  t)
        push!(levels, v)
    end
    return DataFrame(time = times, water_level = levels)
end

# ---------------------------------------------------------------------------
# 4. ndbc_to_cshore_bc
# ---------------------------------------------------------------------------

"""
    ndbc_to_cshore_bc(df::DataFrame; angle_convention=:nautical) -> NamedTuple

Convert an NDBC DataFrame (from `fetch_ndbc_realtime` or `fetch_ndbc_historical`)
to CSHORE boundary-condition vectors.

Returns a `NamedTuple` with fields:
- `timebc`  : `Vector{Float64}` -- seconds since first observation
- `hrmsbc`  : `Vector{Float64}` -- Hrms = Hs / sqrt(2)
- `tpbc`    : `Vector{Float64}` -- peak (dominant) period (s)
- `swlbc`   : `Vector{Float64}` -- zeros (tide not embedded; add separately)
- `wangbc`  : `Vector{Float64}` -- wave angle. If `angle_convention=:nautical`
              (default), converts from meteorological "coming from" convention
              (CW from N) to the CSHORE math convention (CCW from shore-normal,
              positive = waves from the left looking offshore).

Rows with missing `:WVHT` or `:DPD` are dropped.

# Example
```julia
df = fetch_ndbc_realtime("44013")
bc = ndbc_to_cshore_bc(df)
```
"""
function ndbc_to_cshore_bc(df::DataFrame; angle_convention::Symbol=:nautical)
    required = [:time, :WVHT, :DPD]
    for col in required
        hasproperty(df, col) || error("DataFrame missing required column: $col")
    end

    # Drop rows with missing wave height or period
    mask = .!ismissing.(df.WVHT) .& .!ismissing.(df.DPD)
    if hasproperty(df, :MWD)
        mask .&= .!ismissing.(df.MWD)
    end
    sub = df[mask, :]
    nrow(sub) == 0 && error("No valid rows after removing missing WVHT/DPD values")

    t0      = sub.time[1]
    timebc  = Float64[Dates.value(Dates.Second(t - t0)) for t in sub.time]
    hs      = Float64.(sub.WVHT)
    hrmsbc  = hs ./ sqrt(2.0)
    tpbc    = Float64.(sub.DPD)
    swlbc   = zeros(length(timebc))

    # Wave angle conversion
    if hasproperty(sub, :MWD)
        mwd_raw = Float64.(sub.MWD)
        if angle_convention == :nautical
            # Nautical: degrees CW from N, direction waves come FROM.
            # CSHORE: degrees CCW from shore-normal (shore-normal = 0).
            # Default assumption: shore faces north (shore-normal = 180 deg).
            # Users should adjust the shore-normal orientation for their site.
            wangbc = _nautical_to_math.(mwd_raw)
        else
            wangbc = mwd_raw
        end
    else
        wangbc = zeros(length(timebc))
    end

    return (timebc = timebc, hrmsbc = hrmsbc, tpbc = tpbc,
            swlbc = swlbc, wangbc = wangbc)
end

# ---------------------------------------------------------------------------
# 5. tides_to_swl
# ---------------------------------------------------------------------------

"""
    tides_to_swl(df::DataFrame) -> (timebc::Vector{Float64}, swlbc::Vector{Float64})

Convert a tidal water-level DataFrame (from [`fetch_tides`](@ref)) to CSHORE
boundary-condition time and still-water-level vectors.

`timebc` is in seconds from the first observation. `swlbc` is in metres
relative to whatever datum was used in the `fetch_tides` call.

# Example
```julia
df  = fetch_tides("8518750"; start_date="20230601", end_date="20230630")
t, swl = tides_to_swl(df)
```
"""
function tides_to_swl(df::DataFrame)
    required = [:time, :water_level]
    for col in required
        hasproperty(df, col) || error("DataFrame missing required column: $col")
    end
    nrow(df) == 0 && return (Float64[], Float64[])

    t0     = df.time[1]
    timebc = Float64[Dates.value(Dates.Second(t - t0)) for t in df.time]
    swlbc  = Float64.(df.water_level)
    return (timebc = timebc, swlbc = swlbc)
end

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

"""Perform an HTTP GET and return the response body as a String."""
function _http_get_text(url::AbstractString)
    try
        resp = HTTP.get(url; readtimeout = 60, retry = true, retries = 2,
                        status_exception = true)
        return String(resp.body)
    catch e
        error("HTTP request failed for $url: $(sprint(showerror, e))")
    end
end

"""
Parse the NDBC space-delimited text format (realtime2 and historical).

Header layout:
  Line 1: column names starting with `#`
  Line 2: units row starting with `#`
  Line 3+: data rows

Missing values (99.00, 999.0, 9999.0, 99, 999, 9999) are replaced with
`missing`.
"""
function _parse_ndbc_text(body::AbstractString)
    lines = split(body, '\n'; keepempty = false)
    length(lines) < 3 && error("NDBC data has fewer than 3 lines; check station ID")

    # Parse header (strip leading '#' and whitespace)
    header_line = replace(strip(lines[1]), r"^#\s*" => "")
    colnames    = Symbol.(split(header_line))
    # Skip units row (line 2, also starts with #)

    # Read data rows
    data_lines = String[]
    for i in 3:length(lines)
        ln = strip(lines[i])
        startswith(ln, '#') && continue
        isempty(ln) && continue
        push!(data_lines, ln)
    end
    length(data_lines) == 0 && error("No data rows found in NDBC response")

    ncols = length(colnames)
    # Build column vectors as Vector{Any} (to allow `missing`)
    columns = [Union{Float64,Missing}[] for _ in 1:ncols]

    for ln in data_lines
        parts = split(ln)
        length(parts) < ncols && continue
        for (ci, tok) in enumerate(parts[1:ncols])
            val = tryparse(Float64, tok)
            push!(columns[ci], val === nothing ? missing : val)
        end
    end

    df = DataFrame(columns, colnames)

    # Construct DateTime from year/month/day/hour/minute columns
    if all(c -> hasproperty(df, c), [:YY, :MM, :DD, :hh, :mm])
        df[!, :time] = [
            try
                DateTime(round(Int, r.YY), round(Int, r.MM), round(Int, r.DD),
                         round(Int, r.hh), round(Int, r.mm))
            catch
                missing
            end
            for r in eachrow(df)
        ]
        # Drop raw date columns
        for c in [:YY, :MM, :DD, :hh, :mm]
            select!(df, Not(c))
        end
    end

    # Replace NDBC missing-value sentinels with `missing`
    _ndbc_sentinels = Set([99.0, 999.0, 9999.0, 99.00, 999.00, 9999.00])
    for col in names(df)
        col == "time" && continue
        eltype(df[!, col]) <: Union{Missing, Number} || continue
        df[!, col] = [
            (v !== missing && v in _ndbc_sentinels) ? missing : v
            for v in df[!, col]
        ]
    end

    return df
end

"""
Convert NDBC nautical wave direction (degrees CW from true North, direction
waves are coming FROM) to a simple math-convention angle in degrees.

Math convention: 0 = from the east, positive CCW.
Output: degrees, range [-180, 180].
"""
function _nautical_to_math(mwd_deg::Real)
    # Nautical "coming from" to "going to": add 180
    # CW-from-N to CCW-from-E: negate and add 90
    math_deg = 270.0 - mwd_deg
    # Wrap to [-180, 180]
    while math_deg > 180.0;  math_deg -= 360.0; end
    while math_deg < -180.0; math_deg += 360.0; end
    return math_deg
end
