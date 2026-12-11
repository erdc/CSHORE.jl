using Test, CSHORE, TOML

@testset "cshore reader keeps the per-point composition file" begin
    dir = mktempdir()
    x = collect(0.0:10.0:40.0); z = [-4.0, -2.0, 0.0, 2.0, 4.0]
    open(joinpath(dir, "bathy.csv"), "w") do io
        println(io, "x,z"); for (xi, zi) in zip(x, z); println(io, xi, ",", zi); end
    end
    fr = [0.0 1.0; 0.0 1.0; 0.5 0.5; 1.0 0.0; 1.0 0.0]
    open(joinpath(dir, "fracs.csv"), "w") do io
        println(io, "f1,f2"); for i in 1:5; println(io, fr[i, 1], ",", fr[i, 2]); end
    end
    open(joinpath(dir, "bc.csv"), "w") do io
        println(io, "time,hrms,tp,swl"); println(io, "0,0.5,6,0"); println(io, "3600,0.5,6,0")
    end
    d = Dict{String,Any}(
        "grid" => Dict("dx" => 10.0, "dx_fine" => 0.0),
        "bathymetry" => Dict("file" => joinpath(dir, "bathy.csv"), "friction" => 0.015, "hardbottom_z" => -10.0),
        "boundary" => Dict("bc_file" => joinpath(dir, "bc.csv")),
        "options" => Dict("iprofl" => 1, "isedav" => 1),
        "sediment" => Dict("d50" => 2.0e-4, "effb" => 0.005, "efff" => 0.01),
        "multifraction" => Dict("grain_sizes" => [3.0e-5, 2.0e-4], "fractions_file" => joinpath(dir, "fracs.csv"),
                                "nlayers" => 3, "layer_thickness" => 0.1, "porosity" => 0.4))
    path = joinpath(dir, "case.cshore"); open(io -> TOML.print(io, d), path, "w")
    cfg = read_cshorejl(path; mode = :extended)
    comp = cfg.user.initial.composition
    @test size(comp.spatial) == (5, 2)
    @test comp.spatial ≈ fr
    st = CSHORE.initialize_state(cfg)
    jm = st.jmax[1]
    silt_land = sum(st.bed_mass[jm, :, 1]); silt_sea = sum(st.bed_mass[1, :, 1])
    @test silt_land > 0 && silt_sea == 0
end
