# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "ZeroProblem construction and WaveContinuation PALC fold detection" begin
    # Verify babenko_problem integrates directly with WaveContinuation.continue_branch
    seed = solitary_wave(amplitude = 0.72, N = 512, L = 28.0, clustering = 0.07)
    g = seed.grid
    zp = babenko_problem(g; parameter = :froude_sq, omega_max = 0.94)
    palc = WaveContinuation.PALC(
        step = 0.006, min_step = 1e-5, max_step = 0.006, max_steps = 80,
        direction = 1, corrector = WaveContinuation.PseudoArclengthCorrector(),
        linear_solver = WaveContinuation.BEMBordered(),
        newton_tol = 1e-11, detect_folds = true, detect_branch_points = false,
        parameter_bounds = (1.01, 1.8),
    )
    br = WaveContinuation.continue_branch(zp, seed.eta_half, seed.froude^2, palc)
    @test length(br.points) >= 5
    flds = WaveContinuation.folds(br)
    @test length(flds) == 1
    @test br.status === :boundary
    @test only(flds).diagnostics.is_quadratic_fold
    # First Froude fold Fr_max ≈ 1.294211 (Fr² ≈ 1.67498)
    Fr_fold = sqrt(flds[1].point.parameter)
    @test abs(Fr_fold - 1.294211) < 5e-5
end

@testset "Eight gravity turning points in crest order" begin
    br = trace_gravity_branch(start_amplitude = 0.35, omega_max = 0.9961)
    @test br isa SolitaryBranch{Float64}
    @test br.parameter === :froude_sq
    @test length(br.waves) >= 10
    @test issorted(br.omega) && all(>(0), diff(br.omega))
    @test all(>(0), diff(br.amplitude))
    @test br.amplitude[1] ≈ 0.35 atol = 1e-14
    @test br.amplitude[end] ≈ 0.831197839848 atol = 1e-11
    @test br.omega[end] ≈ 0.9961 atol = 1e-14
    @test all(iszero, br.bond)
    @test maximum(w.residual for w in br.waves) < 1e-10
    @test all(w -> w.residual == norm(babenko_residual(w.grid, w.eta_half, w.froude^2), Inf), br.waves)
    @test maximum(norm(Babenko._gravity_F(w.grid, w.eta_half, w.froude^2), Inf) for w in br.waves) < 1e-13
    @test maximum(abs(invariants(w).omega - ω) for (w, ω) in zip(br.waves, br.omega)) < 5e-10
    @test all(w -> all(>(-1), w.Ceta_half), br.waves)
    @test length(unique(w.grid.clustering for w in br.waves)) >= 6
    tp = br.turning_points
    @test keys(tp) == (:mass, :impulse, :energy, :froude)

    # Tanaka (1986), p. 652, gives the three intervals for the first
    # maxima. The mass turns earlier than the impulse Fr times mass.
    @test 0.8447 < tp.impulse[1].omega < 0.8451
    @test 0.8878 < tp.energy[1].omega < 0.8881
    @test 0.9166 < tp.froude[1].omega < 0.9170
    # Reference estimates from the independently refined grid and step
    # comparison, ordered by increasing ω within each group.
    extrema = ((:mass,    0.819924016159, 0.991162587875, 2.035811989089, 1.969569876835),
               (:impulse, 0.844912568509, 0.992240905302, 2.624497735090, 2.542524056284),
               (:energy,  0.887985055995, 0.994240199273, 1.006854766574, 0.972275531971),
               (:froude,  0.916834932658, 0.995658469579, 1.294210977801, 1.290850048850))
    for (name, ωmax, ωmin, peak, trough) in extrema
        @test length(tp[name]) == 2
        hi, lo = tp[name]
        @test keys(hi) == keys(lo) == (:kind, :omega, :amplitude, :froude, :value)
        @test hi.kind === :maximum && lo.kind === :minimum
        @test hi.omega ≈ ωmax atol = 2e-10
        @test lo.omega ≈ ωmin atol = 2e-10
        @test hi.value ≈ peak atol = 2e-10
        @test lo.value ≈ trough atol = 2e-10
        for z in (hi, lo)
            @test z.omega ≈ 1 - z.froude^2 + 2z.amplitude atol = 2e-14
        end
    end
    @test tp.froude[2].amplitude ≈ 0.830976159097 atol = 2e-10
    @test all(>(0), diff([tp[key][i].omega for i in 1:2 for key in keys(tp)]))
end

@testset "Bond column at fixed Froude number" begin
    g = BabenkoGrid(64, 12.0; clustering = 0.4)
    @test_throws ArgumentError babenko_problem(g; parameter = :bond)
    prob = babenko_problem(g; parameter = :bond, fixed_froude = 1.15)
    u = 0.1 .* exp.(-g.xi_half .^ 2)
    _, column = prob.jacobian(u, 0.0)
    @test norm(column, Inf) > 0
    @test column ≈ prob.jvp(u, 0.0, zero(u), 1.0) atol = 1e-13
    @test column ≈ (prob.residual(u, 0.4) - prob.residual(u, 0.0)) / 0.4 atol = 1e-13
end

@testset "Starting waves, clipping and dimensions" begin
    br = trace_gravity_branch(start_amplitude = 0.0101, omega_max = 0.2001)
    @test br.amplitude[1] ≈ 0.0101 atol = 1e-14
    @test br.omega[end] ≈ 0.2001 atol = 1e-14
    @test issorted(br.omega)
    @test all(isempty, br.turning_points)
    @test isone(br.waves[1].grid.clustering)
    tall = trace_gravity_branch(start_amplitude = 0.699, omega_max = 0.87,
                                depth = 2, gravity = 3, density = 5)
    @test tall.amplitude[1] ≈ 2 * 0.699 atol = 1e-13
    @test tall.omega[end] ≈ 0.87 atol = 1e-14
    @test length.(values(tall.turning_points)) == (1, 1, 0, 0)
    mass = only(tall.turning_points.mass)
    impulse = only(tall.turning_points.impulse)
    @test mass.value ≈ 20 * 2.035811989089 atol = 2e-9
    @test mass.amplitude ≈ 2 * 0.738846940864 atol = 2e-10
    @test impulse.value ≈ 20 * sqrt(6) * 2.624497735090 atol = 1e-8
    @test tall.mass[end] == invariants(tall.waves[end]).mass
    brief = trace_gravity_branch(start_amplitude = 0.6, omega_max = 0.83,
                                 stages = [(0.84, 1024, 0.08, 36, 0.012)],
                                 refine_turning_points = false)
    @test brief.omega[end] ≈ 0.83 atol = 1e-14
    @test only(brief.turning_points.mass).kind === :maximum
    @test isempty(brief.turning_points.impulse)

    reached = trace_gravity_branch(start_amplitude = 0.69, omega_max = 0.21)
    @test length(reached.waves) == 1 && only(reached.amplitude) ≈ 0.69
    @test all(isempty, reached.turning_points)
    @test_throws BabenkoConvergenceError trace_gravity_branch(max_steps = 1)
end

@testset "Default stages and the second speed turn" begin
    default = trace_gravity_branch()
    @test default.amplitude[1] ≈ 0.05 atol = 1e-14
    @test length(unique(w.grid.clustering for w in default.waves)) == 8
    @test all(w -> w.residual < 1e-10, default.waves)
    @test default.omega[end] ≈ 0.9961 atol = 2e-14
    @test length.(values(default.turning_points)) == (2, 2, 2, 2)
    @test default.turning_points.froude[2].omega ≈ 0.995658469579 atol = 2e-10

    clipped = trace_gravity_branch(start_amplitude = 0.68, omega_max = 0.995,
                                   refine_turning_points = false)
    @test issorted(clipped.omega)
    @test clipped.omega[end] ≈ 0.995 atol = 2e-14
    @test length.(values(clipped.turning_points)) == (2, 2, 2, 1)

    upper = trace_gravity_branch(start_amplitude = 0.35, omega_max = 0.99699)
    @test upper.omega[end] ≈ 0.99699 atol = 2e-14
    @test length.(values(upper.turning_points)) == (2, 2, 2, 2)
    @test all(w -> w.residual < 1e-10, upper.waves)
    @test all(>(0), diff(upper.omega))
end
