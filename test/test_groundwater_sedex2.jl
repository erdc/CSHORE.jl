using CSHORE, Test, Statistics

@testset "groundwater: SEDEX2 wells" begin
    dir = joinpath(@__DIR__, "data")
    csv(f) = reduce(vcat, [parse.(Float64, split(l, ','))' for l in readlines(joinpath(dir, f))[2:end] if !isempty(strip(l))])
    P = csv("sedex2_profile.csv")
    F = csv("sedex2_forcing.csv")
    W = csv("sedex2_wells.csv")
    nt = size(F, 1); t = vcat(F[:, 1], F[:, 1] .+ (F[nt, 1] + 3600.0)); F2 = vcat(F, F)
    cfg = configure(initial = InitialConditions(x = P[:, 1], z = P[:, 2], dx = 2.0),
        forcing = Forcing(time = t, hrms = F2[:, 2] ./ sqrt(2), tp = F2[:, 3], swl = F2[:, 4]),
        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 0.2e-3), morphodynamic = false),
        groundwater = Groundwater(model = GroundwaterConfig(K = 5e-4, ne = 0.3, D = 5.0, gw_eta_landward = 2.6)), mode = :extended)
    wx = sort(unique(W[:, 1])); hist = [Float64[] for _ in wx]
    sample = (itime, n, st) -> for (k, x) in enumerate(wx)
        push!(hist[k], st.gw_eta[argmin(abs.(view(st.xb, 1:st.jmax[1]) .- x)), 1])
    end
    run_simulation!(cfg; progress_callback = sample)
    @test length(hist[1]) == 2nt - 1
    for (k, x) in enumerate(wx)
        w = W[W[:, 1] .== x, :]; idx = [findfirst(==(ts), F[:, 1]) for ts in w[:, 3]]
        keep = w[:, 3] .> 5 * 86400.0
        m = hist[k][nt .+ idx .- 1][keep]; o = w[keep, 4]
        rmse = sqrt(mean((m .- o) .^ 2)); r = cor(m, o); ratio = std(m) / std(o)
        @info "SEDEX2 well" x rmse r ratio
        @test rmse < 0.15
        @test r > 0.7
        @test 0.6 < ratio < 1.6
    end
end
