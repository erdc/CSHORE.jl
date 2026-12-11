# Developed by N. Cohn, US Army Engineer Research and Development Center —
# Coastal and Hydraulics Laboratory (2026).

"""
    EnsembleResult

Outcome of an ensemble sweep, per member: `results` (final `CshoreState`, or the `Exception`),
`configs`, `succeeded`, `runtimes_s` (wall time, s).
"""
struct EnsembleResult
    results::Vector{Any}
    configs::Vector{CshoreConfig}
    succeeded::BitVector
    runtimes_s::Vector{Float64}
end

Base.length(r::EnsembleResult) = length(r.results)
Base.iterate(r::EnsembleResult, state=1) =
    state > length(r) ? nothing : ((r.results[state], r.configs[state]), state + 1)

"""
    successes(r::EnsembleResult) -> Vector{CshoreState}

Final states of members that ran to completion.
"""
successes(r::EnsembleResult) = [s for (s, ok) in zip(r.results, r.succeeded) if ok]

"""
    failures(r::EnsembleResult) -> Vector{Tuple{Int,Exception}}

`(member_index, exception)` pairs for members that errored.
"""
failures(r::EnsembleResult) =
    [(i, r.results[i]) for i in eachindex(r.results) if !r.succeeded[i]]

"""
    ensemble_run(configs::Vector{CshoreConfig};
                 outdir=".", filename_pattern=nothing,
                 threaded=true, max_concurrent=Threads.nthreads(),
                 run_kwargs...) -> EnsembleResult

Run each `configs[i]` as an independent simulation; a failing member does not stop the batch.
- `outdir`: directory for per-member NetCDF outputs
- `filename_pattern`: must contain `{i}` (the member index); `nothing` writes no NetCDF
- `threaded`: run members as `Threads.@spawn` tasks
- `max_concurrent`: cap on simultaneously running members (1 = serial)
- `run_kwargs...`: forwarded to `run_simulation!`
"""
function ensemble_run(configs::Vector{CshoreConfig};
                      outdir::AbstractString=".",
                      filename_pattern::Union{Nothing,AbstractString}=nothing,
                      threaded::Bool=true,
                      max_concurrent::Int=Threads.nthreads(),
                      run_kwargs...)
    n = length(configs)
    n == 0 && return EnsembleResult(Any[], CshoreConfig[], BitVector(), Float64[])

    if filename_pattern !== nothing
        occursin("{i}", filename_pattern) ||
            throw(ArgumentError("ensemble_run: filename_pattern must contain '{i}'"))
        isdir(outdir) || mkpath(outdir)
    end

    results   = Vector{Any}(undef, n)
    succeeded = fill(false, n)
    runtimes  = zeros(Float64, n)

    sem =Base.Semaphore(max(1, max_concurrent))

    run_one = function (i)
        Base.acquire(sem)
        t0 = time()
        try
            outfile = filename_pattern === nothing ? nothing :
                      replace(filename_pattern, "{i}" => string(i))
            state = run_simulation!(configs[i]; outdir=outdir, outfile=outfile,
                                    run_kwargs...)
            results[i]   = state
            succeeded[i] = true
        catch err
            results[i]   = err
            succeeded[i] = false
        finally
            runtimes[i] = time() - t0
            Base.release(sem)
        end
    end

    if threaded && Threads.nthreads() > 1 && max_concurrent > 1
        tasks = [Threads.@spawn run_one(i) for i in sortperm(configs; by = _numerics_key)]
        for t in tasks
            wait(t)
        end
    else
        for i in 1:n
            run_one(i)
        end
    end

    return EnsembleResult(results, configs, BitVector(succeeded), runtimes)
end

"""
    ensemble_run(base::CshoreConfig, patches::Vector;
                 kwargs...) -> EnsembleResult

Run one member per `patches[i]`, a function `cfg -> cfg` applied to a deep copy of `base`.
A patch that throws is recorded as that member's failure.
"""
function ensemble_run(base::CshoreConfig, patches::AbstractVector;
                      kwargs...)
    n =length(patches)
    configs = Vector{CshoreConfig}(undef, n)
    patch_errors = Dict{Int,Exception}()
    for (i, p) in enumerate(patches)
        if !(p isa Function)
            throw(ArgumentError(
                "ensemble_run: patches[$i] must be a Function (cfg -> cfg); " *
                "got $(typeof(p))"))
        end
        try
            configs[i] = p(deepcopy(base))::CshoreConfig
        catch err
            configs[i]      = deepcopy(base)
            patch_errors[i] = err
        end
    end
    r = ensemble_run(configs; kwargs...)
    for (i, err) in patch_errors
        r.results[i]   = err
        r.succeeded[i] = false
    end
    return r
end
