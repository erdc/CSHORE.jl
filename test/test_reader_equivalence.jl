using Test, CSHORE
@testset ".cshore file == configure for the same stated inputs" begin
    function deq(a, b)
        a === b && return true
        typeof(a) == typeof(b) || return false
        a isa Number && return isequal(a, b)
        a isa AbstractArray && return size(a) == size(b) && all(deq(x, y) for (x, y) in zip(a, b))
        a isa Symbol && return a == b
        isstructtype(typeof(a)) && !isempty(fieldnames(typeof(a))) &&
            return all(deq(getfield(a, f), getfield(b, f)) for f in fieldnames(typeof(a)))
        return isequal(a, b)
    end
    function report(ua, ub)
        bad = String[]
        for c in fieldnames(typeof(ua))
            va, vb = getfield(ua, c), getfield(ub, c)
            deq(va, vb) && continue
            if va !== nothing && vb !== nothing && isstructtype(typeof(va))
                for f in fieldnames(typeof(va))
                    deq(getfield(va, f), getfield(vb, f)) || push!(bad, "$c.$f: file=$(getfield(va, f)) configure=$(getfield(vb, f))")
                end
            else
                push!(bad, "$c: file=$va configure=$vb")
            end
        end
        bad
    end
    dir = mktempdir()
    xs = collect(0.0:5.0:200.0); zs = @. -4.0 + 5.0 * xs / 200
    open(joinpath(dir, "bathy.csv"), "w") do io; println(io, "x,z"); for (x, z) in zip(xs, zs); println(io, x, ",", z); end; end
    open(joinpath(dir, "bc.csv"), "w") do io; println(io, "time,hrms,tp,swl"); for t in (0.0, 3600.0, 7200.0); println(io, t, ",0.8,8.0,0.1"); end; end
    t = [0.0, 3600.0, 7200.0]; n = 3
    p = joinpath(dir, "min.cshore")
    write(p, "[grid]\ndx = 5.0\n[bathymetry]\nfile = \"bathy.csv\"\nfriction = 0.015\nhardbottom_z = -10.0\n" *
             "[boundary]\nbc_file = \"bc.csv\"\n[sediment]\nd50 = 0.0003\n")
    a = read_cshorejl(p; mode = :extended)
    b = configure(initial = InitialConditions(x = xs, z = zs, dx = 5.0, hardbottom_z = -10.0),
                  forcing = Forcing(time = t, hrms = fill(0.8, n), tp = fill(8.0, n), swl = fill(0.1, n)),
                  bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.0003)), mode = :extended)
    bad = report(a.user, b.user)
    @test isempty(bad)
    isempty(bad) || foreach(println, bad)
    p2 = joinpath(dir, "mf.cshore")
    write(p2, "[grid]\ndx = 5.0\n[bathymetry]\nfile = \"bathy.csv\"\nfriction = 0.015\nhardbottom_z = -10.0\n" *
              "[boundary]\nbc_file = \"bc.csv\"\n[sediment]\nd50 = 0.0003\n" *
              "[multifraction]\ngrain_sizes = [0.0002, 0.0006]\ninitial_fractions = [0.5, 0.5]\nnlayers = 4\n" *
              "[breaking]\nmethod = \"ruessink2003\"\nmin = 0.4\n[limiters]\ndzb = 0.05\n[solver]\nseaward_decay_padding = false\n")
    a2 = read_cshorejl(p2; mode = :extended)
    b2 = configure(initial = InitialConditions(x = xs, z = zs, dx = 5.0, hardbottom_z = -10.0,
                                               composition = BedComposition(grain_sizes = [0.0002, 0.0006], fractions = [0.5, 0.5], nlayers = 4)),
                   forcing = Forcing(time = t, hrms = fill(0.8, n), tp = fill(8.0, n), swl = fill(0.1, n)),
                   bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.0003)),
                   hydro = Hydrodynamics(breaking = Breaking(method = :ruessink2003, min = 0.4)),
                   numerics = Numerics(max_dzb_per_step = 0.05), solver = Solver(seaward_decay_padding = false), mode = :extended)
    bad2 = report(a2.user, b2.user)
    @test isempty(bad2)
    isempty(bad2) || foreach(println, bad2)
    p3 = joinpath(dir, "flags.cshore")
    write(p3, "[grid]\ndx = 5.0\n[bathymetry]\nfile = \"bathy.csv\"\nfriction = 0.015\nhardbottom_z = -10.0\n" *
              "[boundary]\nbc_file = \"bc.csv\"\n[sediment]\nd50 = 0.0003\n[options]\niprofl = 0\niroll = 1\niangle = 1\nismooth = 0\n")
    a3 = read_cshorejl(p3; mode = :extended)
    b3 = configure(initial = InitialConditions(x = xs, z = zs, dx = 5.0, hardbottom_z = -10.0),
                   forcing = Forcing(time = t, hrms = fill(0.8, n), tp = fill(8.0, n), swl = fill(0.1, n)),
                   bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.0003), morphodynamic = false),
                   hydro = Hydrodynamics(roller = true, angle = true), solver = Solver(smoothing = false), mode = :extended)
    bad3 = report(a3.user, b3.user)
    @test isempty(bad3)
    isempty(bad3) || foreach(println, bad3)
    p4 = joinpath(dir, "nosed.cshore")
    write(p4, "hardbottom_z = -10.0\n[grid]\ndx = 5.0\n[bathymetry]\nfile = \"bathy.csv\"\nfriction = 0.015\n[boundary]\nbc_file = \"bc.csv\"\n")
    @test_throws ArgumentError read_cshorejl(p4; mode = :extended)
    p5 = joinpath(dir, "nofric.cshore")
    write(p5, "[grid]\ndx = 5.0\n[bathymetry]\nfile = \"bathy.csv\"\nhardbottom_z = -10.0\n[boundary]\nbc_file = \"bc.csv\"\n[sediment]\nd50 = 0.0003\n")
    @test_throws ArgumentError read_cshorejl(p5; mode = :extended)
    core = "[grid]\ndx = 5.0\n[bathymetry]\nfile = \"bathy.csv\"\nfriction = 0.015\nhardbottom_z = -10.0\n" *
           "[boundary]\nbc_file = \"bc.csv\"\n[sediment]\nd50 = 0.0003\n"
    p6 = joinpath(dir, "switch.cshore")
    write(p6, core * "[options]\niasym = 1\niover = 0\n[wave_nonlinearity]\nskewness = 0.3\n")
    a6 = read_cshorejl(p6; mode = :extended)
    b6 = configure(initial = InitialConditions(x = xs, z = zs, dx = 5.0, hardbottom_z = -10.0),
                   forcing = Forcing(time = t, hrms = fill(0.8, n), tp = fill(8.0, n), swl = fill(0.1, n)),
                   bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.0003)),
                   hydro = Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = true, skewness = 0.3)),
                   solver = Solver(swash_zone = false), mode = :extended)
    bad6 = report(a6.user, b6.user)
    @test isempty(bad6)
    isempty(bad6) || foreach(println, bad6)
    write(p6, core * "[options]\niasym = 0\n[wave_nonlinearity]\nskewness = 0.3\n")
    @test isempty(report(read_cshorejl(p6; mode = :extended).user, b.user))
    write(p6, core * "[wave_nonlinearity]\nskewness = 0.3\n")
    @test_throws ArgumentError read_cshorejl(p6; mode = :extended)
    write(p6, core * "[options]\nithermal = 1\n")
    @test_throws ArgumentError read_cshorejl(p6; mode = :extended)
end
