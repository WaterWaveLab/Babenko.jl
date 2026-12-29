# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Gravity tail decay tan(κ) = Fr² κ" begin
    for Fr in (1.001, 1.05, 1.066365888477383, 1.15, 1.25, 1.290941713543984, 1.29421)
        κ = tail_decay_rate(Fr)
        @test 0 < κ < pi / 2
        @test abs(tan(κ) - Fr^2 * κ) < 1e-14 * Fr^2
        # Verify Dutykh & Clamond (2014) Eq. vs Clamond & Dutykh (2013) Eq. (3.1b) quotient form:
        @test abs(tan(κ) / κ - Fr^2) < 1e-14
        @test tail_decay_rate(-Fr) == κ
    end

    # Multi-precision root accuracy in Double64 and BigFloat
    κ64 = tail_decay_rate(Double64(1.25))
    @test κ64 isa Double64
    @test abs(tan(κ64) - Double64(1.25)^2 * κ64) < Double64(1e-30)

    setprecision(BigFloat, 256) do
        Fr_b = BigFloat("1.25")
        κb = tail_decay_rate(Fr_b)
        @test κb isa BigFloat
        @test abs(tan(κb) - Fr_b^2 * κb) < BigFloat("1e-74")
    end
end

@testset "Capillary–gravity depression decay roots (monotone and oscillatory)" begin
    # Dutykh, Clamond & Durán (2016) / BabenkoCG verified benchmarks:
    # Bo = 0.46, Fr = -0.6 => κ ≈ 1.4138
    for (Fr, Bo, ref_re, ref_im, osc) in (
        (-0.6, 0.46, 1.4138, 0.0, false),
        (-0.7, 0.46, 1.3700, 0.0, false),
        (-0.8, 0.46, 1.2824, 0.0, false),
        (-0.9, 0.46, 1.0666, 0.0, false),
        (-0.7, 0.40, 1.59772, 0.0, false),
        (-0.7, 0.36, 2.02483, 0.09918, true),
    )
        r = tail_decay_roots(Fr; bond = Bo)
        @test r.oscillatory == osc
        @test isnothing(r.radiation_wavenumber)
        @test abs(real(r.kappa) - ref_re) < 1e-4
        @test abs(imag(r.kappa) - ref_im) < 1e-4
        # Exact dispersion equation (1 - Bo κ²) sin(κ)/κ - Fr² cos(κ) = 0:
        κ = r.kappa
        res = (1 - Bo * κ^2) * sin(κ) / κ - Fr^2 * cos(κ)
        @test abs(res) < 1e-13
    end

    # Wave 3 regression: near-coalescent real root right above b_c(0.49) ≈ 0.362009500962
    r_near = tail_decay_roots(0.7; bond = 0.3620095019621821)
    @test !r_near.oscillatory
    @test abs(real(r_near.kappa) - 2.0238064344) < 1e-7
    @test abs((1 - 0.3620095019621821 * r_near.kappa^2) * sin(r_near.kappa) / r_near.kappa - 0.49 * cos(r_near.kappa)) < 1e-13
end

@testset "Generalized solitary wave radiation wavenumber" begin
    for (Fr, Bo) in ((1.1, 0.1), (1.2, 0.25), (1.25, 0.2), (1.29, 0.3))
        r = tail_decay_roots(Fr; bond = Bo)
        @test !r.oscillatory
        @test !isnothing(r.radiation_wavenumber)
        k = r.radiation_wavenumber
        @test k > 0
        @test abs((1 / k + Bo * k) * tanh(k) - Fr^2) < 1e-13
        @test k ≈ radiation_wavenumber(Fr, Bo)
    end
    # Wavelength check for Fr = 1.2, Bo = 0.25 (BabenkoCG README: λ ≈ 1.31 d)
    λ = 2pi / radiation_wavenumber(1.2, 0.25)
    @test abs(λ - 1.31) < 0.05
end

@testset "Input validation and asymptotic formulas" begin
    @test_throws ArgumentError tail_decay_rate(1.0)
    @test_throws ArgumentError tail_decay_rate(0.5; bond = 0.0)
    @test_throws ArgumentError tail_decay_rate(1.2; bond = 0.4)
    @test_throws ArgumentError tail_decay_rate(-0.6; bond = 0.2)
    @test_throws ArgumentError tail_decay_rate(1.2; bond = -0.1)
    @test_throws ArgumentError radiation_wavenumber(0.8, 0.2)
    @test_throws ArgumentError radiation_wavenumber(Inf, 0.25)
    @test_throws ArgumentError radiation_wavenumber(1.2, 0.0)
    # Supercritical Bo >= 1/3 also has a unique positive linear radiation root (Proposition 5.1)
    k_crit = radiation_wavenumber(1.2, 1 / 3)
    @test abs((1 / k_crit + k_crit / 3) * tanh(k_crit) - 1.44) < 1e-13
    @test !isnothing(tail_decay_roots(1.2; bond = 1 / 3).radiation_wavenumber)

    # Integer vector grids in kdv_profile / kdv_amplitude_profile and Float16 in fenton_froude
    @test length(kdv_profile([-1, 0, 1], 1.1)) == 3
    @test length(kdv_amplitude_profile([-1, 0, 1], 0.1)) == 3
    @test isfinite(fenton_froude(Float16(0.5)))
    @test eltype(kdv_profile(Float32[-1, 0, 1], Float32(1.1))) === Float32

    @test grimshaw_froude(0.0) == 1.0
    @test grimshaw_froude(0.1) ≈ sqrt(1 + 0.1 - 0.05 * 0.01 - 3 / 70 * 0.001)
    @test_throws ArgumentError grimshaw_froude(-0.1)

    # Exact ninth-order rational Fenton (1972) / Pennell & Su (1984) speed formula
    @test fenton_froude(0.0) == 1.0
    @test_throws ArgumentError fenton_froude(-0.1)
    a_ref = Double64("0.13821893872457245734239592556073752")
    Fr_fen = fenton_froude(a_ref)
    @test Fr_fen isa Double64
    @test abs(Fr_fen - Double64("1.06636588853289062125214772751903587")) < Double64(1e-30)
end
