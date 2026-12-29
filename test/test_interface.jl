# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "WaterWaveBase traits, verbs, symmetries, and uniform sampling" begin
    d = 2.5
    grav = 9.80665
    ρ = 1025.0
    prob = BabenkoProblem(Float64; depth = d, gravity = grav, density = ρ, N = 2048)
    w = solitary_wave(prob; froude = 1.2)

    # Traits and metadata
    @test horizontal_dimension(prob) == 1
    @test horizontal_dimension(w) == 1
    @test eltype(prob) === Float64
    @test eltype(w) === Float64
    @test domain(prob) isa PeriodicBoxDomain{1, Float64}
    @test domain(w) isa PeriodicBoxDomain{1, Float64}
    @test bathymetry(prob) == d
    @test bathymetry(prob, 0.0) == d
    @test bathymetry(w) == d
    @test bathymetry(w, 1.0) == d
    @test surface_representation(prob) == ParametricSurface()
    @test surface_representation(w) == GraphSurface()

    caps = capabilities(prob)
    @test caps.horizontal_dimension == 1
    @test caps.arbitrary_precision
    @test caps.conserves_energy
    @test caps.conserves_momentum
    @test !caps.surface_tension
    @test !caps.time_reversible
    @test !caps.overturning
    @test maximum(abs, WaterWaveBase.residual(prob, w)) < 1e-12
    v_dir = exp.(-0.5 .* w.grid.xi_half .^ 2)
    @test WaterWaveBase.jacobian_action(prob, w, v_dir) == babenko_jvp(w.grid, w.eta_half, w.froude^2, v_dir)

    prob_cg = BabenkoProblem(Float64; depth = d, gravity = grav, density = ρ, bond = 0.45, N = 512)
    @test capabilities(prob_cg).surface_tension

    # Surface verbs match domain size and ordering
    xs, zs = surface_nodes(prob, w)
    @test length(xs) == prob.N && length(zs) == prob.N
    @test issorted(xs)
    @test surface_elevation(prob, w) == zs
    @test length(surface_potential(prob, w)) == prob.N
    @test length(normal_velocity(prob, w)) == prob.N
    @test length(dirichlet_neumann(prob, w)) == prob.N

    # Verify steady kinematic identity: dirichlet_neumann = w - u η_x = -c η_x
    sv = surface_velocity(w)
    dn = dirichlet_neumann(prob, w)
    un = normal_velocity(prob, w)
    # At the crest (index N÷2), η_x = 0 => dn = 0, un = 0, w = 0
    ic = prob.N ÷ 2
    @test abs(dn[ic]) < 1e-13
    @test abs(un[ic]) < 1e-13
    @test abs(sv.w[ic]) < 1e-13
    @test sv.u[ic] > 0

    # Subsurface verbs
    pts = [(0.0, -0.5 * d), (1.0, -0.3 * d)]
    vels = subsurface_velocity(prob, w, pts)
    kins = subsurface_kinematics(prob, w, pts)
    @test length(vels) == 2 && length(kins) == 2
    @test vels[1] == kins[1].velocity
    @test kins[1].pressure > 0  # Excess dynamic pressure positive under crest!

    # Integral invariant verbs agree with invariants(w)
    inv = invariants(w)
    @test excess_volume(prob, w) ≈ inv.excess_volume
    @test volume(prob, w) > excess_volume(prob, w)
    @test momentum(prob, w) ≈ inv.impulse
    @test kinetic_energy(prob, w) ≈ inv.kinetic_energy
    @test potential_energy(prob, w) ≈ inv.potential_energy
    @test energy(prob, w) ≈ inv.energy
    cq = conserved_quantities(prob, w)
    @test cq.energy ≈ inv.energy && cq.momentum ≈ inv.impulse && cq.excess_volume ≈ inv.excess_volume

    diag = diagnostics(prob, w)
    @test diag isa BabenkoDiagnostics{Float64}
    @test eltype(diag) === Float64
    @test diag.amplitude ≈ inv.amplitude
    @test diag.spectral_tail < 1e-12

    # Symmetries (problem-first canonical WaterWaveBase API)
    @test length(symmetries(prob)) == 2
    w_rev = apply_symmetry(prob, TimeReversal(), w)
    @test w_rev.froude == -w.froude
    @test invariants(w_rev).impulse ≈ -inv.impulse
    w_ref = apply_symmetry(prob, SpatialReflection(), w)
    @test w_ref.froude == -w.froude
    @test_throws ArgumentError apply_symmetry(prob, SpatialReflection(2), w)

    # Stored BigFloat precision narrowing guard & negative-Fr refine_precision
    pb_hi, wb_hi = setprecision(BigFloat, 192) do
        escalate_precision(prob, w, BigFloat)
    end
    setprecision(BigFloat, 48) do
        @test_throws ArgumentError escalate_precision(pb_hi, wb_hi, Float64)
        @test_throws ArgumentError escalate_precision(pb_hi, wb_hi, BigFloat)
        @test_throws ArgumentError refine_precision(wb_hi, Float64; N = 512, L = 40.0)
    end
    w_rev_dd = refine_precision(w_rev, Double64; N = 512, L = 40.0)
    @test w_rev_dd.froude < zero(Double64) && w_rev_dd.residual < Double64(1e-24)

    # Uniform physical grid resampling (ready for ClamondGrue / HOS / DWW initialization)
    x_unif = collect(range(-15.0, 15.0; length = 129))
    su = sample_uniform(w, x_unif)
    @test length(su.eta) == 129
    @test abs(su.eta[65] - inv.amplitude) < 1e-12  # x = 0 crest!
    @test abs(su.w[65]) < 1e-13
    @test abs(su.flux[65]) < 1e-13
    @test su.eta[64] ≈ su.eta[66] atol = 1e-13     # Even symmetry!
    @test su.psi[64] ≈ -su.psi[66] atol = 1e-13    # Odd symmetry!

    # Show methods produce informative strings without errors
    @test occursin("SolitaryWave", sprint(show, w))
    @test occursin("BabenkoProblem", sprint(show, prob))
end
