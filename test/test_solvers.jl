# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "BabenkoSolitaryWave Fr = 1.25 benchmark (Clamond & Dutykh 2013; Dutykh & Clamond 2014)" begin
    w = solve_petviashvili(1.25; N = 2048, solver = PetviashviliSolver(record_history = true))
    inv = invariants(w)
    @test !isempty(w.history)
    @test w.history[end] < 1e-11
    @test abs(inv.amplitude - 0.600027628283) < 1e-10
    @test abs(inv.mass - 1.938859078365) < 1e-10
    @test abs(inv.circulation - 1.736780292223) < 1e-10
    @test abs(inv.impulse - 2.423573847957) < 1e-10
    @test abs(inv.kinetic_energy - 0.429245972333) < 1e-10
    @test abs(inv.gravitational_energy - 0.363536077193) < 1e-10
    @test inv.capillary_energy == 0.0
    @test inv.energy ≈ inv.kinetic_energy + inv.gravitational_energy
    @test inv.virial_residual < 1e-13
    @test inv.bernoulli_residual < 1e-9

    # Consistency check: feed amplitude back into amplitude-prescribed Petviashvili
    wa = solve_petviashvili_amplitude(inv.amplitude; N = 2048)
    inva = invariants(wa)
    @test abs(inva.froude - 1.25) < 1e-12
    @test abs(inva.mass - inv.mass) < 1e-11
    @test abs(inva.energy - inv.energy) < 1e-11
    @test inva.virial_residual < 1e-13
end

@testset "Dutykh & Clamond (2014) p. 93 small and steep benchmarks" begin
    # Small wave: Fr = 1.066365888477383 => verified 34-digit a/d = 0.1382189387245734239592556073767537
    # (note: Dutykh & Clamond 2014 p. 93 contains a duplicated "2457" digit block at digit 15)
    w_small = solitary_wave(froude = 1.066365888477383, N = 2048)
    inv_s = invariants(w_small)
    @test abs(inv_s.amplitude - 0.13821893872457342) < 1e-13
    @test inv_s.virial_residual < 1e-13

    # Steep Tanaka q_c = 0.3 wave: Fr = 1.290941713543984 => a/d ≈ 0.75839385511604
    w_steep = solitary_wave(froude = 1.290941713543984, N = 1024, clustering = 0.15, method = :newton)
    inv_st = invariants(w_steep)
    @test abs(inv_st.amplitude - 0.75839385511604) < 1e-7
    @test inv_st.virial_residual < 1e-12
end

@testset "Newton direct vs Krylov and bordered amplitude/omega modes past turning points" begin
    # Direct vs Krylov agreement at Fr = 1.20
    g = BabenkoGrid(256, 36.0; clustering = 0.5)
    eta0 = kdv_profile(g.xi_half, 1.20)
    wd = solve_newton(g, eta0, 1.20; solver = NewtonSolver(linear_solver = :direct))
    wk = solve_newton(g, eta0, 1.20; solver = NewtonSolver(linear_solver = :krylov))
    @test maximum(abs, wd.eta_half .- wk.eta_half) < 1e-11

    # Steep wave past BOTH the energy turning point (a/d ≈ 0.7807) AND speed turning point (a/d ≈ 0.7959)
    w_past = solitary_wave(amplitude = 0.815, N = 512, L = 28.0, clustering = 0.08)
    inv_p = invariants(w_past)
    @test abs(inv_p.amplitude - 0.815) < 1e-12
    @test inv_p.froude < 1.294211  # Past the Froude maximum!
    @test inv_p.froude > 1.290     # Still above limiting Fr ≈ 1.29089
    @test inv_p.omega > 0.95
    @test inv_p.virial_residual < 1e-6

    # Fixed-omega wave matching Tanaka (1986) Table II at q_c = 0.10 (ω = 0.98333)
    w_t = solitary_wave(omega = 0.98333, N = 768, L = 26.0, clustering = 0.015)
    inv_t = invariants(w_t)
    @test abs(inv_t.froude^2 - 1.66739) < 2e-5
    @test abs(inv_t.impulse - 2.54448) < 2e-4
    @test abs(inv_t.energy - 0.97439) < 2e-4
    @test inv_t.virial_residual < 1e-6
end

@testset "Dimensional SI scaling invariance" begin
    d = 3.5
    grav = 9.80665
    ρ = 1025.0
    w_dim = solitary_wave(froude = 1.25, N = 1024)
    w_si = solitary_wave(froude = 1.25, N = 1024, depth = d, gravity = grav, density = ρ)
    i1 = invariants(w_dim)
    i2 = invariants(w_si)
    @test i2.amplitude ≈ i1.amplitude * d
    @test i2.speed ≈ i1.froude * sqrt(grav * d)
    @test i2.mass ≈ i1.mass * ρ * d^2
    @test i2.circulation ≈ i1.circulation * d * sqrt(grav * d)
    @test i2.impulse ≈ i1.impulse * ρ * d^2 * sqrt(grav * d)
    @test i2.energy ≈ i1.energy * ρ * grav * d^3
    @test i2.virial_residual ≈ i1.virial_residual rtol = 1e-10

    # Wave 3 robustness regressions: NaN seed, invalid physical params, cross-precision initial
    @test_throws ArgumentError solitary_wave(froude = 1.2, bond = 0.25, N = 32, initial = fill(NaN, 17))
    @test_throws ArgumentError solve_petviashvili(1.1; N = 256, depth = -2.0)
    @test_throws ArgumentError solve_petviashvili(1.1; N = 256, gravity = NaN)
    @test_throws ArgumentError solitary_wave(froude = 0.6, bond = 0.25, N = 128, L = 20.0, initial = zeros(65))
    @test_throws ArgumentError solitary_wave(method = :petviashvili, froude = 1.1, clustering = 0.25, N = 128)
    w32_seed = solitary_wave(T = Float32, froude = Float32(1.1), N = 256)
    w64_from_32 = solitary_wave(T = Float64, froude = 1.1, N = 256, initial = w32_seed)
    @test w64_from_32.residual < 1e-12
end
