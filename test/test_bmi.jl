using Test
using CSHORE
using CSHORE: OptionFlags, MultifractionConfig,
              CshoreBMI
import BasicModelInterface as BMI

function _make_test_model(; nf::Int=1)
    x = collect(0.0:1.0:100.0)
    z = range(-3.0, 1.0; length=length(x)) |> collect
    comp = nf == 1 ? BedComposition() :
        BedComposition(
            grain_sizes=[0.15e-3, 0.25e-3, 0.50e-3],
            nlayers=3, layer_thickness=0.1, porosity=0.4,
            fractions=[0.3, 0.5, 0.2],
        )
    cfg = configure(
        initial = InitialConditions(x = x, z = copy(z), dx = 1.0, allow_unbounded = true, composition = comp),
        forcing = Forcing(time = collect(range(0.0, 3 * 3600.0; length = 4)),
                          hrms = fill(0.5, 4), tp = fill(6.0, 4), swl = fill(0.0, 4)),
        bed = Bed(friction = 0.002, sediment = SedimentConfig(d50 = 0.3e-3)), mode = :extended)
    return CshoreBMI(cfg)
end

@testset "BMI v2.0 compliance" begin
    @testset "component info" begin
        m = _make_test_model()
        @test BMI.get_component_name(m) == "CSHORE.jl"
    end

    @testset "variable info" begin
        m = _make_test_model(nf=3)
        input = BMI.get_input_var_names(m)
        output = BMI.get_output_var_names(m)
        @test input isa Vector{<:AbstractString}
        @test output isa Vector{<:AbstractString}
        @test "zb" in output
        @test "hrms" in output
        @test "bed_mass" in output
        @test BMI.get_input_item_count(m) == length(input)
        @test BMI.get_output_item_count(m) == length(output)

        @test BMI.get_var_units(m, "zb") == "m"
        @test BMI.get_var_units(m, "hrms") == "m"
        @test BMI.get_var_units(m, "umean") == "m s-1"
        @test BMI.get_var_units(m, "qbx") == "m2 s-1"
        @test BMI.get_var_units(m, "bed_mass") == "kg m-2"

        @test BMI.get_var_type(m, "zb") == "float64"
        @test BMI.get_var_itemsize(m, "zb") == 8
        @test BMI.get_var_location(m, "zb") == "node"
        @test BMI.get_var_grid(m, "zb") == 0
        @test BMI.get_var_grid(m, "bed_mass") == 1

        nn = m.state.jmax[1]
        @test BMI.get_var_nbytes(m, "zb") == nn * 8
        @test BMI.get_var_nbytes(m, "bed_mass") == nn * 3 * 8

        @test_throws ErrorException BMI.get_var_units(m, "nonexistent")
        @test_throws ErrorException BMI.get_var_nbytes(m, "nonexistent")
    end

    @testset "time" begin
        m = _make_test_model()
        @test BMI.get_start_time(m) == 0.0
        @test BMI.get_end_time(m) == 3 * 3600.0
        @test BMI.get_current_time(m) == 0.0
        @test BMI.get_time_units(m) == "s"
        @test BMI.get_time_step(m) isa Real
    end

    @testset "grid metadata" begin
        m = _make_test_model()
        @test BMI.get_grid_rank(m, 0) == 1
        @test BMI.get_grid_size(m, 0) == m.state.jmax[1]
        @test BMI.get_grid_type(m, 0) == "uniform_rectilinear"

        shape = zeros(Int, 1)
        BMI.get_grid_shape(m, 0, shape)
        @test shape[1] == m.state.jmax[1]

        spacing = zeros(1)
        BMI.get_grid_spacing(m, 0, spacing)
        @test spacing[1] ≈ 1.0

        origin = zeros(1)
        BMI.get_grid_origin(m, 0, origin)
        @test origin[1] ≈ 0.0

        xcoord = zeros(m.state.jmax[1])
        BMI.get_grid_x(m, 0, xcoord)
        @test xcoord[1] ≈ 0.0
        @test xcoord[end] ≈ 100.0

        empty_y = Float64[]
        @test BMI.get_grid_y(m, 0, empty_y) === empty_y

        @test_throws ErrorException BMI.get_grid_rank(m, 3)

        @test_throws ErrorException BMI.get_grid_node_count(m, 0)
    end

    @testset "grids of the per-fraction fields and the boundary series" begin
        m = _make_test_model(nf=3)
        nn = m.state.jmax[1]; nt = length(m.config.boundary.timebc)
        for v in BMI.get_output_var_names(m)
            g = BMI.get_var_grid(m, v)
            @test BMI.get_var_nbytes(m, v) == BMI.get_grid_size(m, g) * BMI.get_var_itemsize(m, v)
        end
        for v in ("qbx", "qsx", "qby", "qsy", "bed_mass")
            @test BMI.get_var_grid(m, v) == 1
        end
        @test BMI.get_grid_rank(m, 1) == 2 && BMI.get_grid_size(m, 1) == 3nn && BMI.get_grid_type(m, 1) == "rectilinear"
        @test BMI.get_grid_shape(m, 1, zeros(Int, 2)) == [3, nn]
        @test BMI.get_grid_y(m, 1, zeros(3)) == [0.15e-3, 0.25e-3, 0.50e-3]
        @test BMI.get_grid_x(m, 1, zeros(nn)) == m.state.xb[1:nn]
        dest = zeros(3nn); BMI.get_value(m, "bed_mass", dest)
        @test dest[nn + 1] == m.state.bed_mass[1, 1, 2]
        for v in ("wangbc", "hrmsbc", "swlbc")
            @test BMI.get_var_grid(m, v) == 2 && BMI.get_var_location(m, v) == "none"
        end
        @test BMI.get_grid_rank(m, 2) == 1 && BMI.get_grid_size(m, 2) == nt && BMI.get_grid_type(m, 2) == "vector"
        dest = zeros(nt); BMI.get_value(m, "hrmsbc", dest)
        @test dest == m.config.boundary.hrmsbc
        @test_throws ErrorException BMI.get_grid_x(m, 2, zeros(nt))
        @test CSHORE._BMI_VAR_CFNAMES["zb"] == "" && CSHORE._BMI_VAR_CFNAMES["wangbc"] == ""
    end

    @testset "value access (get / set)" begin
        m = _make_test_model()
        nn = m.state.jmax[1]

        dest = zeros(nn)
        BMI.get_value(m, "zb", dest)
        @test dest[1] == m.state.zb[1, 1]
        @test dest[end] == m.state.zb[nn, 1]

        zb_view = BMI.get_value_ptr(m, "zb")
        @test zb_view isa AbstractArray
        @test length(zb_view) == nn
        original = m.state.zb[50, 1]
        zb_view[50] = original + 0.001
        @test m.state.zb[50, 1] ≈ original + 0.001

        new_zb = collect(Float64, range(-2.5, 0.5; length=nn))
        BMI.set_value(m, "zb", new_zb)
        @test view(m.state.zb, 1:nn, 1) ≈ new_zb

        inds = [10, 30, 60]
        buf = zeros(3)
        BMI.get_value_at_indices(m, "zb", buf, inds)
        @test buf ≈ new_zb[inds]

        new_vals = [-1.1, -0.7, -0.2]
        BMI.set_value_at_indices(m, "zb", inds, new_vals)
        buf2 = zeros(3)
        BMI.get_value_at_indices(m, "zb", buf2, inds)
        @test buf2 ≈ new_vals
    end

    @testset "lifecycle: update / update_until / finalize" begin
        m = _make_test_model()
        @test m.itime == 0
        @test BMI.get_current_time(m) == 0.0

        BMI.update(m)
        @test m.itime == 1
        @test BMI.get_current_time(m) ≈ 3600.0 atol=1e-6

        BMI.update(m)
        @test m.itime == 2
        @test BMI.get_current_time(m) ≈ 7200.0 atol=1e-6

        BMI.update_until(m, 3 * 3600.0)
        @test m.itime == 3
        @test BMI.get_current_time(m) ≈ 3 * 3600.0 atol=1e-6

        BMI.finalize(m)
        @test m.writer === nothing
    end

    @testset "BMI.initialize error message is actionable" begin
        e = try
            BMI.initialize(CshoreBMI, "nonexistent.toml")
            nothing
        catch err
            err
        end
        @test e isa ErrorException
        @test occursin("CshoreBMI(cfg)", e.msg)
    end
end
