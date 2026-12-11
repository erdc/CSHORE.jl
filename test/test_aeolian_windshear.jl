using Test, CSHORE

@testset "aeolian wind shear" begin
    zdune(x) = x <= 200 ? -5.0 + 5.0 * x / 200 : x <= 250 ? 0.04 * (x - 200) : x <= 262 ? 2.0 + 0.25 * (x - 250) :
               x <= 266 ? 5.3 - 0.075 * (x - 264)^2 : max(3.0, 5.0 - 0.7 * (x - 266))
    X = collect(0.0:1.0:300.0)
    function wscfg(z; band = false)
        band0 = CSHORE.DEFAULT_FACE_BAND[]
        CSHORE.DEFAULT_FACE_BAND[] = band
        nw = 2; t = [0.0, 3600.0]
        cfg = try configure(initial = InitialConditions(x = X, z = z, dx = 1.0, allow_unbounded = true),
                        forcing = Forcing(time = t, hrms = fill(0.3, nw), tp = fill(8.0, nw), swl = zeros(nw),
                                          wind = WindForcing(time = t, w10 = fill(15.0, nw), wangle = zeros(nw))),
                        bed = Bed(friction = 0.015, sediment = SedimentConfig(d50 = 2.5e-4)),
                        aeolian = Aeolian(windshear = WindShearConfig()), mode = :extended)
        finally
            CSHORE.DEFAULT_FACE_BAND[] = band0
        end
        return cfg
    end

    @testset "lee bubble behind a rounded brink (band = $band)" for band in (false, true)
        cfg = wscfg(zdune.(X); band)
        st = CSHORE.initialize_state(cfg); jm = st.jmax[1]
        band && @test jm > 1000
        CSHORE.compute_wind_shear!(st, cfg, 1, 0.0)
        lee = [st.xb[j] for j in 1:jm if st.lee_zone[j]]
        @test !isempty(lee)
        @test all(266.0 <= xl <= 271.0 for xl in lee)
        @test all(st.tau_perturbation[j] == 0.0 for j in 1:jm if st.lee_zone[j])
    end

    @testset "offshore wind is the mirror image of onshore wind" begin
        z = zdune.(X); zm = reverse(z)
        st = CSHORE.initialize_state(wscfg(z)); jm = st.jmax[1]
        CSHORE.compute_wind_shear!(st, wscfg(z), 1, -10.0; wind_direction = :offshore)
        toff = st.tau_perturbation[1:jm]; loff = st.lee_zone[1:jm]
        stm = CSHORE.initialize_state(wscfg(zm))
        CSHORE.compute_wind_shear!(stm, wscfg(zm), 1, -10.0; wind_direction = :onshore)
        @test maximum(abs.(toff .- reverse(stm.tau_perturbation[1:jm]))) < 1e-12
        @test loff == reverse(stm.lee_zone[1:jm])
    end

    @testset "direct Hilbert sum: convolution form equals the loop" begin
        n = 700; f = [sin(0.05 * i) * (i > 300 ? 1.0 : 0.0) for i in 1:n]
        loop = [sum((i == j ? 0.0 : f[j] / (i - j)) for j in 1:n) / π for i in 1:n]
        @test maximum(abs.(CSHORE._hilbert_direct_conv(f) .- loop)) < 1e-12
        @test CSHORE._hilbert_direct(f) == CSHORE._hilbert_direct_conv(f)
    end
end
