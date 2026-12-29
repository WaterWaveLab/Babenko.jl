# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Depression solitary waves (Bo > 1/3, Dutykh, Clamond & Durán 2016)" begin
    # Benchmark 1: Fr = -0.6, Bo = 0.46 (BabenkoCG README table)
    wd = solitary_wave(froude = -0.6, bond = 0.46, N = 512)
    inv = invariants(wd)
    @test inv.babenko_residual < 1e-12
    @test abs(inv.wave_height - 0.63054666) < 1e-6
    @test abs(inv.mass - (-1.14997177)) < 1e-6
    @test abs(inv.circulation - 1.34787486) < 1e-6
    @test abs(inv.impulse - 0.68998306) < 1e-6
    @test abs(inv.kinetic_energy - 0.19736754) < 1e-6
    @test abs(inv.gravitational_energy - 0.21274668) < 1e-6
    @test abs(inv.capillary_energy - 0.09774188) < 1e-6
    @test inv.energy ≈ inv.kinetic_energy + inv.gravitational_energy + inv.capillary_energy
    # Generalized capillary-gravity Starr virial identity: (Fr² - 1) M = 3 V_g + V_c
    @test isfinite(inv.virial_residual) && inv.virial_residual < 1e-12

    # Verify exponential tail decay rate matches linear κ ≈ 1.4138 (resolving Dutykh2016a Fig. 3 erratum!)
    κ_lin = tail_decay_rate(-0.6; bond = 0.46)
    xs = wd.xs_half
    η = abs.(wd.eta_half)
    idx = findall(i -> 1e-10 < η[i] < 1e-5, eachindex(η))
    @test length(idx) >= 5
    # Linear regression of log|η| vs x
    x_fit = xs[idx]
    y_fit = log.(η[idx])
    xm = sum(x_fit) / length(x_fit)
    ym = sum(y_fit) / length(y_fit)
    slope = -sum((x_fit .- xm) .* (y_fit .- ym)) / sum((x_fit .- xm) .^ 2)
    @test abs(slope - κ_lin) < 2e-3

    # Benchmark 2: Oscillatory-decay depression waves (Dutykh2016a Fig. 5 erratum at Bo = 0.36, Fr = -0.7;
    # at Bo = 0.36 the first oscillation zero lies at x ≈ 15.8 where exp(-2.025 x) ~ 1e-14,
    # whereas at Bo = 0.34, Fr = -0.75 the oscillatory tail is strongly visible in Float64).
    w_osc = solitary_wave(froude = -0.7, bond = 0.36, N = 512)
    @test w_osc.residual < 1e-12
    @test minimum(w_osc.eta_half) < -0.45
    r_osc = tail_decay_roots(-0.7; bond = 0.36)
    @test r_osc.oscillatory && imag(r_osc.kappa) > 0.09

    w_osc2 = solitary_wave(froude = -0.75, bond = 0.34, N = 512)
    @test w_osc2.residual < 1e-12
    @test any(>(1e-6), w_osc2.eta_half)

    # Benchmark 3: Continuation in Fr² and in Bo via trace_capillary_gravity_branch
    br_fr = trace_capillary_gravity_branch(wd; parameter = :froude_sq, direction = 1,
                                           step = 0.1, max_steps = 6, parameter_bounds = (0.2, 0.7))
    @test length(br_fr.waves) >= 3
    @test all(w -> w.residual < 1e-10, br_fr.waves)

    br_bo = trace_capillary_gravity_branch(wd; parameter = :bond, direction = 1,
                                           step = 0.08, max_steps = 5, parameter_bounds = (0.4, 0.8))
    @test length(br_bo.waves) >= 3
    @test all(w -> w.residual < 1e-10, br_bo.waves)
end

@testset "Generalized solitary waves (0 < Bo < 1/3, Clamond, Dutykh & Durán 2015)" begin
    # Exact BabenkoCG benchmark: Fr = 1.2, Bo = 0.25, L = 17 ln(10) / κ, N = 1024
    L_cg = 17 * log(10) / tail_decay_rate(1.2)
    wg = solitary_wave(froude = 1.2, bond = 0.25, N = 1024, L = L_cg)
    inv = invariants(wg)
    @test inv.babenko_residual < 1e-11
    @test abs(inv.wave_height - 0.38782224) < 5e-6
    @test abs(inv.mass - 3.85517268) < 1e-5
    @test abs(inv.circulation - 2.92539584) < 1e-5
    @test abs(inv.impulse - 4.62620722) < 1e-5
    @test abs(inv.kinetic_energy - 1.02048683) < 1e-5
    @test abs(inv.gravitational_energy - 0.35410919) < 1e-5
    @test abs(inv.capillary_energy - 0.63394842) < 1e-5

    # Exact strip-flux Bernoulli check (Proposition 5.3): Q² = (Fr² - 2η + 2 Bo K) R² = const
    @test inv.bernoulli_residual < 1e-5
    @test inv.flux_speed < inv.speed
    g2 = BabenkoGrid(2048, L_cg)
    wg2 = solve_newton(g2, regrid_even(wg.grid, wg.eta_half, g2), 1.2; bond = 0.25)
    @test invariants(wg2).bernoulli_residual < 1e-10

    # Bulk kinematics under generalized solitary wave: conformal strip satisfies
    # exact bed impermeability and flux-recalibrated dynamic Bernoulli pressure.
    pts = [(0.0, -0.5), (0.0, -1.0), (1.0, -0.4)]
    bc = bulk_fields(wg, pts; method = :conformal)
    @test abs(bc[1].velocity[2]) < 1e-13
    @test abs(bc[2].velocity[2]) < 1e-14
    Q = inv.flux_speed
    @test bc[1].pressure ≈ 0.5 * (inv.froude^2 - Q^2) + Q * bc[1].velocity[1] -
                           0.5 * (bc[1].velocity[1]^2 + bc[1].velocity[2]^2) atol = 1e-13
    # Non-periodic Cauchy contour omits the nonzero ripple end-cap at ±L, so it agrees to O(|η(L)|).
    bk = bulk_fields(wg, [(0.0, -0.5)]; method = :cauchy)
    @test hypot(bc[1].velocity[1] - bk[1].velocity[1], bc[1].velocity[2] - bk[1].velocity[2]) < 2e-3
end
