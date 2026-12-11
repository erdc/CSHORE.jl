using Test, CSHORE
include(joinpath(@__DIR__, "data", "default_mode_cases.jl"))

function _dm_diff(a, b, path = "cfg", out = String[])
    if typeof(a) != typeof(b)
        push!(out, "$path: $(typeof(a)) vs $(typeof(b))")
    elseif a isa Union{AbstractArray,AbstractDict}
        isequal(a, b) || push!(out, path)
    elseif a isa Union{Number,Symbol,AbstractString,Nothing,Function} || isempty(fieldnames(typeof(a)))
        isequal(a, b) || push!(out, "$path: $a vs $b")
    else
        for f in fieldnames(typeof(a))
            _dm_diff(getfield(a, f), getfield(b, f), "$path.$f", out)
        end
    end
    return out
end

function _dm_reference()
    L = filter(l -> !startswith(l, "#"), readlines(joinpath(@__DIR__, "data", "default_mode_reference.txt")))
    Dict(String(split(L[i])[1]) => (parse(Int, split(L[i])[2]), String.(split(L[i + 1]))) for i in 1:2:length(L))
end

_dm_msg(f) = try f(); "" catch e; e isa ArgumentError ? e.msg : rethrow() end

@testset "default mode = cshore.f; mode = :extended" begin
    band0 = CSHORE.DEFAULT_FACE_BAND[]
    CSHORE.DEFAULT_FACE_BAND[] = false
    ref = _dm_reference()

    @testset "(a) bare configure == fortran_equivalent of the same inputs" begin
        for nm in (:sand, :sand_unbounded, :porous)
            inp = dm_inputs(nm)
            a = configure(; inp...)
            b = fortran_equivalent(configure(; inp..., mode = :extended))
            c = configure(; inp..., mode = :cshore_f)
            @test a.user.mode === :cshore_f
            @test isempty(_dm_diff(a, b))
            @test isempty(_dm_diff(a, c))
            sa = run_simulation!(a); sb = run_simulation!(b)
            ra = dm_bits(sa); rb = dm_bits(sb)
            @test ra == rb
            @test ra[1] == ref["feq_$nm"][1] && ra[2] == ref["feq_$nm"][2]
            m = CSHORE.mass_budget_terms(sa, a, 1)
            @test abs(m.residual) <= 1e-4 * m.gross
        end
        u = configure(; dm_inputs(:sand)...).user
        @test u.solver.exner === :fortran_change && u.solver.smoothing_operator === :fortran_boxcar
        @test u.solver.fortran_numerics && !u.solver.implicit_slope && u.solver.half_window_cap
        @test !u.bed.transport.size_dependent_shields && !u.bed.slopes.underwater && u.bed.slopes.tanphi_dry == 0.0
        @test isinf(u.numerics.max_dzb_per_step) && !u.numerics.dzb_dt_control
        @test u.initial.smooth_bottom && u.forcing.window_mean && u.initial.dx_fine == 0.0
        inp = dm_inputs(:sand)
        e = configure(; inp..., numerics = Numerics(max_dzb_per_step = Inf, dzb_dt_control = false),
                        solver = Solver(exner = :fortran_change, smoothing_operator = :fortran_boxcar,
                                        fortran_numerics = true, implicit_slope = false),
                        bed = CSHORE._rebuild(inp.bed; seaward_sediment = :open,
                                  slopes = SlopeRelaxationConfig(tanphi_dry = 0.0, underwater = false),
                                  transport = TransportOptions(size_dependent_shields = false)))
        @test isempty(_dm_diff(e, configure(; inp...)))
        o = configure(; inp..., hydro = Hydrodynamics(roller = true, angle = true, wave_current = true,
                                                      breaking = Breaking(gamma = 0.7)),
                        forcing = dm_forcing(wang = fill(10.0, DM_nt)),
                        solver = Solver(swash_zone = false))
        @test o.user.hydro.roller && o.user.hydro.angle && o.user.hydro.wave_current && o.user.hydro.breaking.gamma == 0.7
        @test !o.user.solver.swash_zone && o.user.mode === :cshore_f
        w = configure(; inp..., hydro = Hydrodynamics(angle = true), forcing = dm_forcing(wang = [0.0, 10.0, 20.0, 10.0, 0.0]))
        @test fortran_equivalent(w) === w
        @test w.boundary.wangbc == [5.0, 15.0, 15.0, 5.0, 0.0]
        @test_throws ArgumentError configure(; inp..., mode = :julia)
        @test occursin(":cshore_f", _dm_msg(() -> configure(; inp..., mode = :fortran)))
    end

    @testset "(b) what cshore.f does not have is refused, by name" begin
        inp = dm_inputs(:sand)
        ic(; kw...) = CSHORE._rebuild(inp.initial; kw...)
        bed(; kw...) = CSHORE._rebuild(inp.bed; kw...)
        thf = ThermalForcing(time = DM_t, T_air = fill(6.0, DM_nt), T_water = fill(3.0, DM_nt))
        wind = WindForcing(time = DM_t, w10 = fill(12.0, DM_nt), wangle = zeros(DM_nt))
        requests = [
            ("grain_sizes",            (; initial = ic(composition = BedComposition(grain_sizes = [2e-4, 2e-3], fractions = [0.5, 0.5])))),
            ("Thermal",                (; forcing = dm_forcing(thermal = thf), thermal = Thermal())),
            ("snow",                   (; forcing = dm_forcing(thermal = thf), thermal = Thermal(snow = SnowConfig()))),
            ("dx_fine",                (; initial = ic(dx_fine = 0.5))),
            ("refine",                 (; initial = ic(refine = :elevation, refine_z0 = -1.0))),
            ("creep",                  (; bed = bed(slopes = SlopeRelaxationConfig(creep = DiffusionConfig(D_base = 0.5))))),
            ("Aeolian",                (; forcing = dm_forcing(wind = wind), aeolian = Aeolian())),
            ("Groundwater.model",      (; groundwater = Groundwater(model = GroundwaterConfig()))),
            ("tanphi_dry",             (; bed = bed(slopes = SlopeRelaxationConfig(tanphi_dry = 0.7)))),
            ("formula",                (; bed = bed(transport = TransportOptions(formula = :size_adaptive)))),
            ("formula",                (; bed = bed(transport = TransportOptions(formula = :soulsby_vanrijn)))),
            ("hiding_exposure",        (; bed = bed(transport = TransportOptions(hiding_exposure = true)))),
            ("igmild",                 (; bed = bed(transport = TransportOptions(igmild = :on)))),
            ("seaward_sediment",       (; bed = bed(seaward_sediment = :closed))),
            ("friction_model",         (; bed = bed(friction_model = :swart))),
            ("friction_regime",        (; bed = bed(friction_regime = true))),
            ("washload_d",             (; bed = bed(washload_d = 63e-6))),
            ("nonlinearity",           (; hydro = Hydrodynamics(nonlinearity = WaveNonlinearityConfig(enabled = true)))),
            ("face_reflect",           (; hydro = Hydrodynamics(face_reflect = FaceReflectConfig()))),
            ("Breaking.method",        (; hydro = Hydrodynamics(breaking = Breaking(method = :ruessink2003)))),
            ("Breaking.delay",         (; hydro = Hydrodynamics(breaking = Breaking(delay = 0.5)))),
            ("nl_dispersion",          (; hydro = Hydrodynamics(nl_dispersion = true))),
            ("breaking_fraction",      (; hydro = Hydrodynamics(breaking_fraction = :baldock))),
            ("Forcing.current",        (; forcing = dm_forcing(current = CurrentInput(time = DM_t, vbc = fill(0.3, DM_nt))))),
            ("swash_start_gap",        (; solver = Solver(swash_start_gap = 2))),
            ("half_window_cap",        (; solver = Solver(half_window_cap = false))),
            ("seaward_decay_padding",  (; solver = Solver(seaward_decay_padding = false))),
            ("wave_current_flux",      (; solver = Solver(wave_current_flux = :undertow))),
            ("swash_hwdmin",           (; solver = Solver(swash_hwdmin = nothing))),
            ("fv_landward_tail",       (; solver = Solver(fv_landward_tail = true))),
            ("Solver.smoothing",       (; solver = Solver(smoothing = false))),
            ("eps1",                   (; solver = Solver(eps1 = 1e-4))),
            ("max_dzb_per_step",       (; numerics = Numerics(max_dzb_per_step = 0.05))),
            ("n_face_flux_smooth",     (; numerics = Numerics(n_face_flux_smooth = 3))),
            ("max_substep_s",          (; numerics = Numerics(max_substep_s = 5.0))),
            ("root_binding",           (; vegetation = Vegetation(root_binding = true))),
        ]
        for (name, kw) in requests
            msg = _dm_msg(() -> configure(; inp..., kw...))
            ok = occursin(name, msg) && occursin("mode = :extended", msg) && occursin("cshore.f", msg)
            ok || @info "default mode did not refuse" name msg
            @test ok
        end
        msg = _dm_msg(() -> configure(; dm_inputs(:thermal_mix)...))
        @test all(occursin(k, msg) for k in ("grain_sizes", "Thermal", "formula", "tanphi_dry", "mode = :extended"))
        @test configure(; dm_inputs(:thermal_mix)..., mode = :extended).user.mode === :extended
        @test configure(; dm_inputs(:band)..., mode = :extended).user.initial.dx_fine == 0.5
    end

    @testset "(c) mode = :extended is the pre-switch default, bit for bit" begin
        for nm in (:sand, :thermal_mix, :band, :porous)
            cfg = configure(; dm_inputs(nm)..., mode = :extended)
            @test cfg.user.mode === :extended
            r = dm_bits(run_simulation!(cfg))
            @test r[1] == ref["ext_$nm"][1]
            @test r[2] == ref["ext_$nm"][2]
        end
        u = configure(; dm_inputs(:sand)..., mode = :extended).user
        @test u.solver == Solver() && u.numerics == Numerics() && u.bed.slopes == SlopeRelaxationConfig()
        @test u.bed.transport == TransportOptions() && isnan(u.initial.dx_fine)
    end

    @testset "(d) .cshore root key `mode`; the other readers" begin
        dir = mktempdir()
        arr(v) = "[" * join(v, ", ") * "]"
        body = "[options]\niprofl = 1\n[grid]\ndx = 2.0\n" *
               "[bathymetry]\nx = $(arr(DM_x))\nz = $(arr(DM_z))\nfriction = 0.015\nhardbottom_z = -8.0\n" *
               "[sediment]\nd50 = 3.0e-4\nwf = 0.04\n" *
               "[boundary]\ntimebc = $(arr(DM_t))\nhrmsbc = [0.8, 1.0, 1.2, 1.0, 0.9]\ntpbc = [7.0, 7.0, 7.0, 7.0, 7.0]\n" *
               "swlbc = [0.3, 0.5, 0.7, 0.5, 0.3]\n"
        wr(name, txt) = (p = joinpath(dir, name); write(p, txt); p)
        p_none = wr("none.cshore", body)
        p_f    = wr("f.cshore", "mode = \"cshore_f\"\n" * body)
        p_ext  = wr("ext.cshore", "mode = \"extended\"\n" * body)
        c_none = @test_logs min_level = Base.CoreLogging.Warn read_cshorejl(p_none)
        c_f = read_cshorejl(p_f); c_ext = @test_logs min_level = Base.CoreLogging.Warn read_cshorejl(p_ext)
        @test c_none.user.mode === :cshore_f && c_f.user.mode === :cshore_f && c_ext.user.mode === :extended
        @test isempty(_dm_diff(c_none, c_f))
        r_none = dm_bits(run_simulation!(c_none)); r_ext = dm_bits(run_simulation!(c_ext))
        @test r_none[1] == ref["feq_sand"][1] && r_none[2] == ref["feq_sand"][2]
        @test r_ext[1] == ref["ext_sand"][1] && r_ext[2] == ref["ext_sand"][2]
        @test read_cshorejl(p_none; mode = :extended).user.mode === :extended
        @test read_cshorejl(p_ext; mode = :cshore_f).user.mode === :cshore_f
        @test read_config(p_ext).user.mode === :extended && read_config(p_none).user.mode === :cshore_f
        @test_throws ArgumentError read_cshorejl(wr("bad.cshore", "mode = \"julia\"\n" * body))
        for (name, extra) in (("grain_sizes", "[multifraction]\ngrain_sizes = [2e-4, 2e-3]\ninitial_fractions = [0.5, 0.5]\n"),
                              ("dx_fine", replace(body, "dx = 2.0\n" => "dx = 2.0\ndx_fine = 0.5\nrefine_x0 = 90.0\nrefine_x1 = 140.0\n")),
                              ("[slopes] tanphi_dry", "[slopes]\ntanphi_dry = 0.5\n"),
                              ("[limiters] dzb", "[limiters]\ndzb = 0.1\n"),
                              ("[solver] exner", "[solver]\nexner = \"finite_volume\"\n"),
                              ("Breaking.method", "[breaking]\nmethod = \"ruessink2003\"\n"))
            txt = name == "dx_fine" ? extra : body * extra
            msg = _dm_msg(() -> read_cshorejl(wr("x.cshore", txt)))
            @test occursin(name, msg) && occursin("mode = \"extended\"", msg)
            @test read_cshorejl(wr("x.cshore", "mode = \"extended\"\n" * txt)).user.mode === :extended
        end
        ok = read_cshorejl(wr("ok.cshore", body * "[slopes]\ntanphi_dry = 0.0\nunderwater = false\n[limiters]\ndzb = inf\ndzb_mode = \"clip\"\n" *
                                           "[solver]\nexner = \"fortran_change\"\nfortran_numerics = true\n"))
        @test isempty(_dm_diff(ok, c_none))
        raw = read_cshorejl(wr("raw.cshore", replace(body, "iprofl = 1\n" => "iprofl = 1\nismooth = 0\n")))
        @test !raw.user.initial.smooth_bottom && raw.user.solver.smoothing && raw.user.mode === :cshore_f
        @test c_none.user.initial.smooth_bottom

        inf = joinpath(@__DIR__, "data", "morph.infile")
        d = read_infile(inf)
        @test d.user.mode === :cshore_f
        @test isempty(_dm_diff(d, read_infile(inf; fortran = true)))
        @test isempty(_dm_diff(d, read_infile(inf; mode = :cshore_f)))
        x = read_infile(inf; mode = :extended)
        @test x.user.mode === :extended && x.user.solver.exner === :finite_volume
        @test isempty(_dm_diff(x, read_infile(inf; fortran = false)))
        @test_throws ArgumentError read_infile(inf; fortran = true, mode = :extended)
        mf = Dict{Symbol,Any}(:multifraction => MultifractionConfig(grain_sizes = [2e-4, 2e-3], initial_fractions = [0.5, 0.5]))
        msg = _dm_msg(() -> read_infile(inf; extensions = mf))
        @test occursin("grain_sizes", msg) && occursin("mode = :extended", msg)
        @test read_infile(inf; extensions = mf, mode = :extended).user.mode === :extended

        xb = joinpath(@__DIR__, "..", "examples", "benchmarks", "xbeach", "data", "DUROS_7000308")
        if isdir(xb)
            a = read_xbeach_params(xb; params_file = "params.txt")
            @test a.user.mode === :cshore_f && length(a.user.initial.composition.grain_sizes) == 1
            @test read_xbeach_params(xb; params_file = "params.txt", mode = :extended).user.mode === :extended
        end
    end
    CSHORE.DEFAULT_FACE_BAND[] = band0
end

@testset "sorting step limit: several grain sizes only" begin
    x = collect(0.0:1.0:260.0)
    z = [xi <= 200 ? -8.0 + 0.05 * xi : (xi <= 215 ? 2.0 + (xi - 200) * 0.2 : 5.0) for xi in x]
    t = [0.0, 3600.0, 7200.0]
    function run_case(gs, c)
        cfg = configure(initial = InitialConditions(x = x, z = z, dx = 1.0, dx_fine = NaN, hardbottom_z = -15.0,
                            composition = BedComposition(; grain_sizes = gs, fractions = fill(1 / length(gs), length(gs)))),
                        forcing = Forcing(time = t, hrms = fill(1.0, 3), tp = fill(8.0, 3), swl = fill(0.5, 3)),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.3e-3), transport = TransportOptions(formula = :size_adaptive)),
                        numerics = Numerics(sorting_cfl = c), mode = :extended)
        return run_simulation!(cfg; output_interval_s = 7200.0, outdir = mktempdir())
    end
    five = [0.1e-3, 0.2e-3, 0.3e-3, 0.5e-3, 1.0e-3]
    band = CSHORE.DEFAULT_FACE_BAND[]
    CSHORE.DEFAULT_FACE_BAND[] = true
    local one4, one0, five4, five0
    try
        one4 = run_case([0.3e-3], 4.0); one0 = run_case([0.3e-3], 0.0)
        five4 = run_case(five, 4.0); five0 = run_case(five, 0.0)
    finally
        CSHORE.DEFAULT_FACE_BAND[] = band
    end
    @test one4.zb == one0.zb
    @test one4.nsub == one0.nsub
    @test five4.nsub > five0.nsub
    @test all(isfinite, five4.zb)
end
