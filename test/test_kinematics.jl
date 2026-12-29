# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Conformal strip vs Schwarz-reflected Cauchy bulk kinematics" begin
    w = solitary_wave(froude = 1.25, N = 2048)
    inv = invariants(w)

    interior_pts = [(0.0, -0.5), (0.0, -0.9), (0.8, -0.3), (-1.5, -0.6), (2.5, -0.2)]
    bf_conf = bulk_fields(w, interior_pts; method = :conformal)
    bf_cau = bulk_fields(w, interior_pts; method = :cauchy)
    bf_bary = bulk_fields(w, interior_pts; method = :cauchy_barycentric)

    for (i, pt) in enumerate(interior_pts)
        @test hypot(bf_conf[i].velocity[1] - bf_cau[i].velocity[1],
                    bf_conf[i].velocity[2] - bf_cau[i].velocity[2]) < 1e-12
        @test hypot(bf_conf[i].acceleration[1] - bf_cau[i].acceleration[1],
                    bf_conf[i].acceleration[2] - bf_cau[i].acceleration[2]) < 1e-12
        @test abs(bf_conf[i].pressure - bf_cau[i].pressure) < 1e-12
        @test abs(bf_conf[i].total_pressure - bf_cau[i].total_pressure) < 1e-12
        @test hypot(bf_conf[i].velocity[1] - bf_bary[i].velocity[1],
                    bf_conf[i].velocity[2] - bf_bary[i].velocity[2]) < 1e-12
        # Check exact symmetry and Bernoulli: p_dyn = c u - 1/2 (u² + w²), p_tot = p_dyn - g z
        u, v = bf_conf[i].velocity
        @test bf_conf[i].pressure ≈ 1.25 * u - 0.5 * (u^2 + v^2) atol = 1e-14
        @test bf_conf[i].total_pressure ≈ bf_conf[i].pressure - pt[2] atol = 1e-14
    end

    # Even/odd reflection symmetry across crest x = 0
    bf_sym = bulk_fields(w, [(1.2, -0.4), (-1.2, -0.4)])
    @test bf_sym[1].velocity[1] ≈ bf_sym[2].velocity[1] atol = 1e-14
    @test bf_sym[1].velocity[2] ≈ -bf_sym[2].velocity[2] atol = 1e-14
    @test bf_sym[1].acceleration[1] ≈ -bf_sym[2].acceleration[1] atol = 1e-14
    @test bf_sym[1].acceleration[2] ≈ bf_sym[2].acceleration[2] atol = 1e-14
    @test bf_sym[1].pressure ≈ bf_sym[2].pressure atol = 1e-14

    # Near-surface exactness (1e-12 below crest) and exact bed impermeability (z = -d)
    sv = surface_velocity(w)
    u_crest_surf = maximum(sv.u)
    bf_near = bulk_fields(w, [(0.0, inv.amplitude - 1e-12), (0.0, -1.0)])
    @test abs(bf_near[1].velocity[1] - u_crest_surf) < 1e-10
    @test abs(bf_near[1].velocity[2]) < 1e-12
    @test abs(bf_near[1].total_pressure) < 1e-9  # Zero atmospheric pressure on free surface!
    @test abs(bf_near[2].velocity[2]) < 1e-15    # Flat bed impermeability w = 0!
    @test bf_near[2].velocity[1] > 0.3

    # Gaussian-windowed barycentric Schwarz-Cauchy stays exact even 1e-10 below the crest
    # on velocity, acceleration, AND complex potential, whereas plain Cauchy blows up!
    pt_crest = [(0.0, inv.amplitude - 1e-10)]
    bc_near = bulk_fields(w, pt_crest; method = :conformal)
    bk_near = bulk_fields(w, pt_crest; method = :cauchy)
    bb_near = bulk_fields(w, pt_crest; method = :cauchy_barycentric)
    @test hypot(bc_near[1].velocity[1] - bb_near[1].velocity[1],
                bc_near[1].velocity[2] - bb_near[1].velocity[2]) < 1e-13
    @test hypot(bc_near[1].acceleration[1] - bb_near[1].acceleration[1],
                bc_near[1].acceleration[2] - bb_near[1].acceleration[2]) < 1e-8
    @test abs(bc_near[1].streamfunction - bb_near[1].streamfunction) < 1e-13
    @test hypot(bc_near[1].velocity[1] - bk_near[1].velocity[1],
                bc_near[1].velocity[2] - bk_near[1].velocity[2]) > 1e6

    # Independent 34-digit Stokes drift oracle at Fr = 1.25
    @test abs(stokes_drift(w, -1.0) - 1.7904382743200484) < 1e-11
    @test abs(stokes_drift(w, -0.5) - 1.8742033134444357) < 1e-11
    @test abs(stokes_drift(w,  0.0) - 2.4154939348799257) < 1e-11

    # Unified exterior-domain and exact-surface guards across ALL three methods
    for m in (:conformal, :cauchy, :cauchy_barycentric)
        @test_throws DomainError bulk_fields(w, [(0.0, -1.05)]; method = m)
        @test_throws DomainError bulk_fields(w, [(0.0, inv.amplitude + 0.05)]; method = m)
        @test_throws DomainError bulk_fields(w, [(0.0, inv.amplitude + 1e-8)]; method = m)
        @test_throws DomainError bulk_fields(w, [(NaN, -0.5)]; method = m)
        # Exact surface point returns finite velocity & zero gauge pressure (no NaN!)
        s_pt = only(bulk_fields(w, [(0.0, inv.amplitude)]; method = m))
        @test isfinite(s_pt.velocity[1]) && abs(s_pt.velocity[1] - u_crest_surf) < 1e-11
        @test abs(s_pt.total_pressure) < 1e-9
    end
    @test_throws DomainError conformal_map(w, 0.0, 0.1)
    @test_throws DomainError conformal_map(w, 0.0, -1.2)
    w32 = solitary_wave(T = Float32, froude = Float32(1.1), N = 256)
    @test_throws DomainError bulk_fields(w32, [(Float32(0.0), w32.eta_half[1] + Float32(0.003))])

    # Exact Möbius-disk interior conformal map on strongly clustered steep wave (q = 0.015)
    w_cl = solitary_wave(amplitude = 0.815, N = 2048, L = 40.0, clustering = 0.015)
    mc = conformal_map(w_cl, 0.0, 0.0)
    mb = conformal_map(w_cl, 0.0, -1.0)
    @test abs(imag(mc.z) - w_cl.eta_half[1]) < 1e-14
    @test abs(real(mc.dz) - (1 + w_cl.Ceta_half[1])) < 1e-9
    @test abs(imag(mb.z) + 1.0) < 1e-14
    crest_cl = only(bulk_fields(w_cl, [(0.0, w_cl.eta_half[1])]))
    @test isfinite(crest_cl.velocity[1]) && abs(crest_cl.total_pressure) < 1e-7
end

@testset "Streamlines, Lagrangian particle trajectories, and exact Stokes drift" begin
    w = solitary_wave(froude = 1.20, N = 1024)
    inv = invariants(w)

    # Streamline at level = -1 lies identically on flat bed; level = 0 matches free surface
    sl_bed = streamline(w, -1.0)
    @test maximum(abs, sl_bed.z .+ 1.0) < 1e-14
    sl_surf = streamline(w, 0.0)
    @test abs(maximum(sl_surf.z) - inv.amplitude) < 1e-13
    sls = streamlines(w, (-1.0, -0.5, 0.0))
    @test length(sls) == 3

    # Closed-form Stokes drift vs conformal ODE trajectory AND independent 2D lab-frame RK4!
    for level in (0.0, -0.5, -1.0)
        sd = stokes_drift(w, level)
        @test sd > 0
        z0 = level == 0.0 ? 0.0 : level
        traj = particle_trajectory(w, 0.0, z0, (-30.0, 30.0); steps = 2000)
        @test abs(traj.streamline_level - level) < 1e-10
        dx_ode = traj.x[end] - traj.x[1]
        @test abs(dx_ode - sd) < 1e-8
        # Return to undisturbed vertical level after wave passes
        @test abs(traj.z[end] - z0) < 1e-10
    end

    # Independent 2D lab-frame RK4 cross-check at mid-depth (x0 = 0, z0 = -0.5)
    traj_conf = particle_trajectory(w, 0.0, -0.5, (-8.0, 8.0); steps = 800)
    x_lab, z_lab = 0.0, -0.5
    c = w.froude
    n2d = 400
    dt = 16.0 / n2d
    vel_lab(x, z, t) = only(subsurface_velocity(w, [(x - c * t, z)]))
    for k in 0:(n2d - 1)
        t = -8.0 + k * dt
        u1, v1 = vel_lab(x_lab, z_lab, t)
        u2, v2 = vel_lab(x_lab + 0.5 * dt * u1, z_lab + 0.5 * dt * v1, t + 0.5 * dt)
        u3, v3 = vel_lab(x_lab + 0.5 * dt * u2, z_lab + 0.5 * dt * v2, t + 0.5 * dt)
        u4, v4 = vel_lab(x_lab + dt * u3, z_lab + dt * v3, t + dt)
        x_lab += (dt / 6) * (u1 + 2u2 + 2u3 + u4)
        z_lab += (dt / 6) * (v1 + 2v2 + 2v3 + v4)
    end
    @test abs(x_lab - traj_conf.x[end]) < 1e-9
    @test abs(z_lab - traj_conf.z[end]) < 1e-9

    # Surface drift exceeds bed drift for nonlinear gravity solitary waves
    @test stokes_drift(w, 0.0) > stokes_drift(w, -0.5) > stokes_drift(w, -1.0) > 0
end
