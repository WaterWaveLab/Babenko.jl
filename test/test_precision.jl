# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Multi-precision solver ladder (Float32, Float64, Double64, BigFloat)" begin
    # Dutykh & Clamond (2014) p. 93 reference at Fr = 1.066365888477383:
    # 30-digit amplitude: 0.13821893872457245734239592556073752 (for exact Fr = 1.066365888477383)
    # Use exact binary-representable Fr = 1.125 across all four precisions for exact comparison!
    Fr_exact = 1.125

    w32 = solitary_wave(T = Float32, froude = Float32(Fr_exact), N = 512)
    @test w32 isa SolitaryWave{Float32}
    @test eltype(w32) === Float32
    @test invariants(w32).babenko_residual < 1f-4
    @test invariants(w32).virial_residual < 1f-4

    w64 = solitary_wave(T = Float64, froude = Fr_exact, N = 1024)
    @test w64 isa SolitaryWave{Float64}
    @test invariants(w64).babenko_residual < 1e-12
    @test invariants(w64).virial_residual < 1e-13

    # Canonical non-mutating WaterWaveBase.escalate_precision(prob, w, S) preserves N, L, q
    prob64 = BabenkoProblem(Float64; N = w64.grid.N, L = w64.grid.L)
    prob_dd_raw, w_dd_raw = escalate_precision(prob64, w64, Double64)
    @test prob_dd_raw isa BabenkoProblem{Double64}
    @test w_dd_raw isa SolitaryWave{Double64}
    @test w_dd_raw.grid.N == w64.grid.N && w_dd_raw.grid.L == Double64(w64.grid.L)
    @test_throws ArgumentError escalate_precision(prob64, w64, Float32)
    @test_throws ArgumentError refine_precision(w64, Float32)

    # Double64 via refine_precision (uniform O(N log N) Petviashvili reaches ~1e-30 rapidly!)
    wdd = refine_precision(w64, Double64; N = 2048, clustering = one(Double64))
    @test wdd isa SolitaryWave{Double64}
    inv_dd = invariants(wdd)
    @test inv_dd.babenko_residual < Double64(1e-28)
    @test inv_dd.virial_residual < Double64(1e-28)
    @test abs(Float64(inv_dd.amplitude) - invariants(w64).amplitude) < 1e-13

    # Independent 34-digit Double64 oracle check at Fr = 1.066365888477383 (power-of-two N for fast radix-2 GenericFFT!)
    w_ref_dd = solitary_wave(T = Double64, froude = Double64("1.066365888477383"), N = 2048, L = Double64("130"))
    inv_ref_dd = invariants(w_ref_dd)
    @test abs(inv_ref_dd.amplitude - Double64("0.1382189387245734239592556073767537")) < Double64(1e-28)
    @test abs(inv_ref_dd.mass - Double64("0.8982214328945093742380028210004088")) < Double64(1e-28)
    @test abs(inv_ref_dd.energy - Double64("0.0842195688483875407847773735506894")) < Double64(1e-28)

    # BigFloat (192-bit, ~57 decimal digits) via refine_precision on the 34-digit benchmark (radix-2 N = 4096)
    setprecision(BigFloat, 192) do
        wbf = refine_precision(w_ref_dd, BigFloat; N = 4096, L = BigFloat("160"), clustering = one(BigFloat))
        @test wbf isa SolitaryWave{BigFloat}
        inv_bf = invariants(wbf)
        @test inv_bf.babenko_residual < BigFloat("1e-50")
        @test inv_bf.virial_residual < BigFloat("1e-50")
        @test abs(inv_bf.amplitude - BigFloat("0.1382189387245734239592556073767537")) < BigFloat("1e-30")
        # Conformal bulk kinematics preserve BigFloat precision!
        bf = bulk_fields(wbf, [(BigFloat(0), BigFloat("-0.5"))])
        @test bf[1].velocity[1] isa BigFloat
        @test abs(bf[1].velocity[2]) < BigFloat("1e-50")
    end

    # WaterWaveTestSuite check_precision on amplitude ladder
    ref_a = Double64(inv_dd.amplitude)
    r_prec = check_precision(
        S -> begin
            if S === Float32
                invariants(solitary_wave(T = Float32, froude = Float32(Fr_exact), N = 512)).amplitude
            elseif S === Float64
                invariants(solitary_wave(T = Float64, froude = Fr_exact, N = 1024)).amplitude
            else
                invariants(wdd).amplitude
            end
        end,
        ref_a;
        atol = 1e-26,
        types = (Float32, Float64, Double64),
    )
    @test passed(r_prec)
end
