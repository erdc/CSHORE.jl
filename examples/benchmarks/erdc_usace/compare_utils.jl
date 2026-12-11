using CSHORE
using Statistics

"""
    read_ref_block(path; ncols) -> Matrix{Float64}

Read a FORTRAN reference block (header `L NJ TIME`, then NJ rows) as an NJ × ncols matrix.
"""
function read_ref_block(path::AbstractString; ncols::Int)
    lines = readlines(path)
    isempty(lines) && error("Empty reference file: $path")
    header = split(strip(lines[1]))
    length(header) == 3 || error("Expected header 'L NJ TIME' on line 1 of $path")
    nj = parse(Int, header[2])
    length(lines) == nj + 1 || error(
        "Expected $(nj+1) lines in $path, got $(length(lines))")
    data = Matrix{Float64}(undef, nj, ncols)
    for r in 1:nj
        toks = split(strip(lines[r + 1]))
        for c in 1:ncols
            data[r, c] = parse(Float64, toks[c])
        end
    end
    return data
end

const CASES_DIR = joinpath(@__DIR__, "cases")

struct BenchmarkCase
    name    ::String
    slug    ::String
    swl     ::Float64
end

"The 8 ERDC USACE testbed cases with FORTRAN CSHORE_USACE reference outputs."
const CASES = BenchmarkCase[
    BenchmarkCase("Agate Beach Sep-2013",   "agate_sep",       2.139),
    BenchmarkCase("Agate Beach Oct-2013",   "agate_oct",       3.260),
    BenchmarkCase("FRF BathyDuck runup #2", "frf_runup_2",    -0.398),
    BenchmarkCase("FRF BathyDuck runup #3", "frf_runup_3",     0.557),
    BenchmarkCase("FRF general morpho 070", "frf_morpho_070",    0.0),
    BenchmarkCase("FRF general morpho 071", "frf_morpho_071",    0.0),
    BenchmarkCase("GEE laboratory",         "gee",               0.0),
    BenchmarkCase("LSTF laboratory",        "lstf",              0.0),
]

case_file(case::BenchmarkCase, suffix) = joinpath(CASES_DIR, case.slug * suffix)

struct BenchmarkResult
    case      ::BenchmarkCase
    rms_hrms  ::Float64
    rms_setup ::Float64
    rms_dzb   ::Float64
    rms_umean ::Float64
    n_wave    ::Int
    n_prof    ::Int
    ok        ::Bool
    err_msg   ::String
end

"""
    run_and_compare(case::BenchmarkCase; strict=false, mode=:cshore_f) -> BenchmarkResult

Run `cases/<slug>.infile` and compare with the reference blocks `<slug>_ref_OSETUP.txt` (x, MWS = SWL + setup, h,
sigma), `ref_OBPROF.txt` (x, zb) and `ref_OXVELO.txt` (x, umean, ustd). `mode`: `:cshore_f` (default;
`CSHORE_MODE=extended` changes it) or `:extended`.
"""
function run_and_compare(case::BenchmarkCase; strict::Bool=false,
                         mode::Symbol=Symbol(get(ENV, "CSHORE_MODE", "cshore_f")),
                         fortran::Union{Nothing,Bool}=nothing)
    fortran === nothing || (mode = fortran ? :cshore_f : :extended)
    infile  = case_file(case, ".infile")
    f_osetup = case_file(case, "_ref_OSETUP.txt")
    f_obprof = case_file(case, "_ref_OBPROF.txt")
    f_oxvelo = case_file(case, "_ref_OXVELO.txt")

    cfg = try
        read_infile(infile; strict=strict, mode=mode)
    catch e
        return BenchmarkResult(case, NaN, NaN, NaN, NaN, 0, 0, false,
                               "parse error: $(sprint(showerror, e))")
    end

    nb0   = cfg.bathymetry.nbinp[1]
    zb0   = cfg.bathymetry.zbinp[1:nb0, 1]

    state = try
        run_simulation!(cfg)
    catch e
        return BenchmarkResult(case, NaN, NaN, NaN, NaN, 0, 0, false,
                               "run error: $(sprint(showerror, e))")
    end

    jmax = state.jmax[1]
    jr   = state.jr
    x_jl    = state.xb[1:jmax]
    hrms_jl = state.hrms[1:jmax]
    setup_jl = state.wsetup[1:jmax]
    zb_jl   = state.zb[1:jmax, 1]
    umean_jl = state.umean[1:jmax]
    dzb_jl  = zb_jl .- zb0[1:jmax]

    ref_os = read_ref_block(f_osetup; ncols=4)
    ref_ob = read_ref_block(f_obprof; ncols=2)
    ref_ox = read_ref_block(f_oxvelo; ncols=3)

    ft_x_wave  = ref_os[:, 1]
    ft_hrms    = sqrt(8.0) .* ref_os[:, 4]
    ft_setup   = ref_os[:, 2] .- case.swl
    ft_x_prof  = ref_ob[:, 1]
    ft_zb      = ref_ob[:, 2]
    ft_dzb     = ft_zb .- zb0[1:length(ft_zb)]
    ft_umean   = ref_ox[:, 2]

    n_w = min(length(ft_x_wave), jr)
    n_p = min(length(ft_x_prof), jmax)

    Δhrms  = ft_hrms[1:n_w]  .- hrms_jl[1:n_w]
    Δsetup = ft_setup[1:n_w] .- setup_jl[1:n_w]
    Δumean = ft_umean[1:n_w] .- umean_jl[1:n_w]
    Δdzb   = ft_dzb[1:n_p]   .- dzb_jl[1:n_p]

    rms(v) = sqrt(mean(v .^ 2))

    return BenchmarkResult(case,
        rms(Δhrms), rms(Δsetup), rms(Δdzb), rms(Δumean),
        n_w, n_p, true, "")
end
