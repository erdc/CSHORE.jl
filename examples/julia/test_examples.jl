using Printf

const HERE_T = @__DIR__
const BUDGET_TOL = 1e-6

from_main(name) = Base.invokelatest(getglobal, Main, name)
call_main(name, args...; kw...) = Base.invokelatest(from_main(name), args...; kw...)

"[(number or nothing, title, source)] for each '# %%' cell; the source is padded so line numbers match the file."
function split_cells(path)
    lines = readlines(path)
    starts = findall(startswith("# %%"), lines)
    map(enumerate(starts)) do (k, a)
        b = k < length(starts) ? starts[k+1] - 1 : length(lines)
        head = strip(rstrip(strip(lines[a][5:end]), '-'))
        m = match(r"^(\d\d)\s+(.*)", head)
        (m === nothing ? nothing : String(m[1]), m === nothing ? String(head) : String(m[2]),
         "\n"^(a - 1) * join(lines[a:b], "\n"))
    end
end

"Generic checks on one run; returns a list of problems (empty = fine)."
function check_output(run, mode; max_change = 6.0)
    problems = String[]
    res = run.res
    all(isfinite, res.zb) || push!(problems, "the bed holds NaN or infinite values")
    for (name, a) in (("hrms", res.hrms), ("eta", res.eta))
        v = filter(isfinite, a[:, 2:end])
        isempty(v) ? push!(problems, "$name has no finite values") :
            maximum(abs, v) > 50 && push!(problems, @sprintf("%s is not plausible (max %.1f)", name, maximum(abs, v)))
    end
    length(res.time) < 2 && push!(problems, "only one time step was saved")
    if isfinite(run.residual) || run.cfg.user.bed.morphodynamic === true
        change = maximum(abs, res.dz[:, end])
        change < 1e-3 && push!(problems, "the bed did not move")
        change > max_change && push!(problems, @sprintf("the bed moved by %.1f m, more than is plausible here", change))
        if mode === :extended && !(abs(run.residual) <= BUDGET_TOL)
            push!(problems, @sprintf("the sediment budget does not close: residual %.2e m3/m", run.residual))
        end
    end
    run.mode === mode || push!(problems, "the run reports mode $(run.mode), expected $mode")
    return problems
end

"Expectations that belong to one example."
function specific_checks(key, R)
    p = String[]
    ex = get(R, :extra, (;))
    expect(ok, msg) = ok || push!(p, msg)
    if key == "01"
        s = R.summary
        expect(355 < s.x_max_erosion < 400, @sprintf("the largest erosion is at x = %.0f m, not on the dune front", s.x_max_erosion))
        expect(s.x_max_accretion < s.x_max_erosion, "the deposit is not seaward of the erosion")
        expect(isfile(joinpath(dirname(R.run.file), "final_profile.csv")), "export_csv wrote no final_profile.csv")
        expect(filesize(R.run.file) < 2_000_000, "output.nc is larger than the chosen output should be")
    elseif key == "02"
        expect(ex.hrms_reduction_at_shoreface > 0.05, "the vegetation did not damp the waves")
        expect(ex.max_alongshore_current > 0.1, "oblique waves drove no alongshore current")
    elseif key == "03"
        expect(ex.infile_vs_converted_max_dz < 5e-4, @sprintf("the converted .cshore differs from the infile by %.2e m", ex.infile_vs_converted_max_dz))
        expect(ex.vs_fortran_max_dz < 1e-3, @sprintf("the run differs from the FORTRAN result by %.2e m", ex.vs_fortran_max_dz))
    elseif key == "04"
        expect(R.summary.nodes > ex.default_nodes, "extended mode did not refine the grid at the face")
    elseif key == "05"
        if R.run.res.fractions === nothing
            push!(p, "no composition in the output")
        else
            expect(ex.d50_surface_max_mm - ex.d50_surface_min_mm > 0.02, "the surface did not sort")
            tot = filter(isfinite, vec(sum(R.run.res.fractions[:, :, end]; dims = 2)))
            expect(maximum(abs, tot .- 1.0) < 1e-6, "surface fractions do not sum to 1")
        end
    elseif key == "06"
        if R.run.res.thaw_depth === nothing
            push!(p, "no thaw depth in the output")
        else
            expect(ex.thaw_depth_tundra_max > ex.thaw_depth_tundra_start + 0.2, "the thaw depth did not grow through the summer")
            expect(ex.thaw_depth_tundra_max < 2.5, "the thaw depth is implausibly large")
        end
    elseif key == "07"
        expect(ex.berm_skewness > ex.berm_no_skewness > 0.05, "wave skewness did not add to the onshore gravel transport")
    elseif key == "08"
        expect(ex.min_spacing < 0.11, "no 0.1 m band in the grid")
        expect(ex.crest_retreat_06 > ex.crest_retreat_20, "a weaker dry face did not retreat further")
    elseif key == "09"
        r = R.refusals
        expect(length(r) == 4 && !any(==("(no error)"), r), "expected 4 caught refusals, got $(count(!=("(no error)"), r))")
        expect(occursin("tanphi_dry", r[1]) && occursin("extended", r[1]) && occursin("mode", r[2]) && occursin("extended", r[2]) &&
               occursin("efb", r[3]) && occursin("erosion bound", r[4]), "the refusal messages do not name the setting and the mode")
    elseif key == "10"
        v = ex.eroded_volume
        expect(v[1] < v[2] < v[3], "eroded volume does not grow with effb: $v")
    elseif key == "11"
        expect(ex.dune_gain_wind > 0.3 && abs(ex.dune_gain_no_wind) < 0.05, "the wind did not move sand to the dune")
    elseif key == "12"
        expect(ex.dune_front_erosion_revetment < min(0.25, ex.dune_front_erosion_no_revetment - 0.1),
               "the revetment did not limit the erosion to its sand cover")
        expect(ex.max_R2_stone < ex.max_R2_no_stone - 0.2, "the porous layer did not lower the run-up")
    elseif key == "13"
        if R.run.res.water_table === nothing
            push!(p, "no water table in the output")
        else
            expect(0.0 < ex.berm_table_closed < 1.0, @sprintf("the water table under the berm (%.2f m) is not perched between mean sea level and high tide", ex.berm_table_closed))
            expect(ex.berm_table_inland > ex.berm_table_closed + 0.1, "an inland water level did not raise the water table")
            expect(ex.berm_table_range < 2.0, "the water table under the berm swings as much as the tide")
        end
    end
    return p
end

row(num, title; mode = "-", total = NaN, wall = NaN, nodes = 0, ero = NaN, dep = NaN, resid = NaN, problems = String[]) =
    (; num, title, mode, total, wall, nodes, ero, dep, resid, problems)

function report(r)
    println("  -> ", isempty(r.problems) ? "PASS" : "FAIL", @sprintf(" (%.0f s)", r.total))
    foreach(p -> println("     ", replace(p, "\n" => "\n     ")), r.problems)
    return r
end

function run_examples(select)
    file = joinpath(HERE_T, "examples.jl")
    rows = []
    for (number, title, src) in split_cells(file)
        number == "99" && continue
        number in (nothing, "00") || isempty(select) || number in select || continue
        println("\n===== ", something(number, "--"), " ", title, " ", "="^max(0, 70 - length(title))); flush(stdout)
        problems = String[]
        total = @elapsed try
            Base.invokelatest(include_string, Main, src, file)
        catch err
            push!(problems, "the cell raised:\n" * first(sprint(showerror, err, catch_backtrace()), 900))
        end
        if number in (nothing, "00")
            isempty(problems) && continue
            println(problems[1], "\nThe setup cell failed; nothing else can run.")
            return [row("00", "setup"; total, problems)]
        end
        R = get(from_main(:RESULTS), number, nothing)
        R === nothing && isempty(problems) && push!(problems, "the example recorded no result")
        r = row(number, first(title, 44); total, problems)
        if R !== nothing
            (isfile(R.figure) && filesize(R.figure) > 5000) || push!(problems, "no figure was saved")
            if haskey(R, :run)
                append!(problems, check_output(R.run, R.mode))
                s = R.summary
                r = row(number, first(title, 44); mode = string(R.mode), total, wall = R.run.wall_s, nodes = s.nodes,
                        ero = s.max_erosion, dep = s.max_accretion, resid = R.run.residual, problems)
            else
                r = row(number, first(title, 44); mode = string(R.mode), total, problems)
            end
            isempty(problems) && try
                append!(problems, specific_checks(number, R))
            catch err
                push!(problems, "the checks raised: " * first(sprint(showerror, err), 600))
            end
        end
        push!(rows, report(r))
    end
    return rows
end

"Run each ready-made file of ../inputs/ through read_config and check its output."
function run_inputs()
    folder = joinpath(HERE_T, "..", "inputs")
    files = sort(filter(f -> endswith(f, ".cshore") || endswith(f, ".infile"), readdir(folder)))
    map(files) do f
        println("\n===== inputs/", f); flush(stdout)
        problems = String[]
        r = row("in", first(f, 44); problems)
        total = @elapsed try
            cfg = call_main(:read_config, joinpath(folder, f))
            T = cfg.user.forcing.time
            run = call_main(:run_case, cfg, joinpath(HERE_T, "cases", "inputs"); outfile = splitext(f)[1] * ".nc",
                                interval_s = (T[end] - T[1]) / 40)
            mode = occursin(r"^mode\s*=\s*\"extended\""m, read(joinpath(folder, f), String)) ? :extended : :cshore_f
            append!(problems, check_output(run, mode))
            s = call_main(:summarize, run.res)
            r = row("in", first(f, 44); mode = string(run.mode), wall = run.wall_s, nodes = s.nodes, ero = s.max_erosion,
                    dep = s.max_accretion, resid = run.residual, problems)
        catch err
            push!(problems, "failed: " * first(sprint(showerror, err), 800))
        end
        report(merge(r, (; total)))
    end
end

function main(args)
    only_inputs = "--inputs" in args
    select = filter(a -> occursin(r"^\d\d$", a), args)
    t0 = time()
    rows = only_inputs ? [] : run_examples(select)
    if only_inputs || isempty(select)
        only_inputs && Base.invokelatest(include_string, Main, split_cells(joinpath(HERE_T, "examples.jl"))[1][3], joinpath(HERE_T, "examples.jl"))
        append!(rows, run_inputs())
    end
    num(v, w, p) = isfinite(v) ? Printf.format(Printf.Format("%$(w).$(p)f"), v) : lpad("-", w)
    println("\n", "="^118)
    @printf("%-3s %-45s %-9s %7s %7s %6s %9s %9s %11s  result\n", "ex", "example", "mode", "total s", "model s", "nodes",
            "max ero m", "max dep m", "budget m3/m")
    println("-"^118)
    for r in rows
        @printf("%-3s %-45s %-9s %7.0f %s %6d %s %s %s  %s\n", r.num, r.title, r.mode, r.total, num(r.wall, 7, 1), r.nodes,
                num(r.ero, 9, 2), num(r.dep, 9, 2), isfinite(r.resid) ? @sprintf("%11.1e", r.resid) : lpad("-", 11),
                isempty(r.problems) ? "PASS" : "FAIL")
    end
    println("-"^118)
    failed = count(r -> !isempty(r.problems), rows)
    @printf("%d of %d passed in %.0f s. budget = sediment budget residual (asserted in mode extended only).\n",
            length(rows) - failed, length(rows), time() - t0)
    return failed == 0 ? 0 : 1
end

exit(main(ARGS))
