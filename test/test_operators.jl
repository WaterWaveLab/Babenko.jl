# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

@testset "Uniform grid Babenko operators C and C⁻¹" begin
    L = 20.0
    g = BabenkoGrid(256, L; clustering = 1.0)
    @test g.N == 256 && g.M == 129
    @test g.xi_half[1] == 0.0 && g.xi_half[end] ≈ L
    @test sum(g.weights_half) ≈ 2L

    # Exact Fourier eigenfunctions cos(k_m ξ)
    for m in (0, 1, 3, 12, 40)
        km = m * pi / L
        f = cos.(km .* g.xi_half)
        Cf = apply_C(g, f)
        expected = (m == 0 ? 1.0 : km * coth(km)) .* f
        @test maximum(abs, Cf .- expected) < 1e-12 * max(1.0, km)

        Cinv_Cf = apply_Cinv(g, Cf)
        @test maximum(abs, Cinv_Cf .- f) < 1e-13
    end

    # Exact self-adjointness ⟨v, C w⟩_ξ == ⟨C v, w⟩_ξ (decaying below roundoff at ξ = ±L)
    v = sech.(0.8 .* g.xi_half) .^ 2
    w = exp.(-0.2 .* g.xi_half .^ 2)
    @test abs(Babenko.inner_even(g, v, apply_C(g, w)) - Babenko.inner_even(g, apply_C(g, v), w)) < 1e-14

    # Exact reconstruction dx_s / dξ = 1 + C[η]
    xs = reconstruct_x(g, v)
    @test xs[1] == 0.0
    dxs = Babenko.apply_D_odd(g, xs .- (1 + Babenko.integrate_even(g, v) / (2L)) .* g.xi_half) .+
          (1 + Babenko.integrate_even(g, v) / (2L))
    @test maximum(abs, dxs .- (1.0 .+ apply_C(g, v))) < 1e-12
end

@testset "Möbius crest clustering and the continuous horizontal primitive" begin
    L = 24.0
    g_ref = BabenkoGrid(4096, L; clustering = 1.0)
    f_ref = 0.4 .* sech.(0.7 .* g_ref.xi_half) .^ 2 .+ 0.1 .* exp.(-1.2 .* g_ref.xi_half .^ 2)
    Cf_ref = apply_C(g_ref, f_ref)
    xs_ref = reconstruct_x(g_ref, f_ref)

    for (N, q, tol) in ((256, 0.5, 1e-13), (256, 0.25, 1e-12), (512, 0.10, 1e-12))
        g_c = BabenkoGrid(N, L; clustering = q)
        @test sum(g_c.weights_half) ≈ 2L rtol = 1e-14
        @test g_c.xi_prime[1] ≈ (L / pi) * q
        @test g_c.xi_prime[end] ≈ (L / pi) / q

        f_c = 0.4 .* sech.(0.7 .* g_c.xi_half) .^ 2 .+ 0.1 .* exp.(-1.2 .* g_c.xi_half .^ 2)
        Cf_c = apply_C(g_c, f_c)
        Cf_ex = regrid_even(g_ref, Cf_ref, g_c)
        @test maximum(abs, Cf_c .- Cf_ex) < tol

        # Exact physical x reconstruction on clustered grid
        xs_c = reconstruct_x(g_c, f_c)
        # The periodic part of the primitive is odd. Regridding it as
        # an even field would introduce a corner at each endpoint.
        @test xs_c[1] == 0.0
        @test abs(xs_c[end] - xs_ref[end]) < 1e-11
        # Self-adjointness in weighted inner product ⟨·, ·⟩_ξ
        v_c = exp.(-0.5 .* g_c.xi_half .^ 2)
        @test abs(Babenko.inner_even(g_c, f_c, apply_C(g_c, v_c)) -
                  Babenko.inner_even(g_c, apply_C(g_c, f_c), v_c)) < 1e-11
    end
end

@testset "Nyquist cosine, mean and two-sided inverse" begin
    @testset "Clustering $q" for q in (1.0, 0.5, 0.25)
        g = BabenkoGrid(128, 8.0; clustering = q)
        v = [(-1.0)^j for j in 0:(g.M - 1)]
        @test maximum(abs, Babenko.apply_D_even(g, v)) < 1e-14
        if isone(q)
            @test apply_C(g, v) ≈ g.C_sym[g.M] .* v rtol = 1e-14
        else
            # Subtract the independently summed cosine quadrature. The
            # deep part must retain |m| = N/2 even though D_even v = 0.
            wf = g.weights_half .* v
            bed = g.bed_cos * (g.bed_sigma .* (transpose(g.bed_cos) * wf) ./ g.L)
            deep = apply_C(g, v) .- sum(wf) / (2g.L) .- bed
            @test deep ≈ (g.M - 1) .* v ./ g.xi_prime rtol = 1e-14
        end
        @test norm(apply_Cinv(g, apply_C(g, v)) - v, Inf) < 1e-14
        @test norm(apply_C(g, apply_Cinv(g, v)) - v, Inf) < 1e-14
        # Measure the mixed-spectrum defect relative to the highest
        # mapped wavenumber, which amplifies inverse rounding errors.
        x = 0.1 .+ 0.3 .* cos.(3 .* g.u_half) .+ 0.2 .* v
        y = apply_Cinv(g, x)
        @test norm(apply_Cinv(g, apply_C(g, x)) - x, Inf) < 1e-14
        scale = (g.M - 1) / minimum(g.xi_prime) * norm(y, Inf) + norm(x, Inf)
        @test norm(apply_C(g, y) - x, Inf) / scale < 10eps(Float64)
        fine = BabenkoGrid(256, g.L; clustering = q)
        @test regrid_even(g, v, fine) ≈ cos.((g.M - 1) .* fine.u_half) atol = 2e-12
    end
end

@testset "Grid precision and primitive on resolved profiles" begin
    for T in (Float32, Float64, Double64, BigFloat), q in (one(T), T(0.5))
        g = BabenkoGrid(T, 128, T(4); clustering = q)
        @test isnothing(g.dct_plan) == (T in (Double64, BigFloat))
        @test g.fft_plan === g.forward && g.ifft_plan === g.backward
        f = T(0.125) .+ T(0.25) .* cos.(2 .* g.u_half)
        tol = T(500) * eps(T)
        @test eltype(apply_Cinv(g, f)) === T
        @test norm(apply_Cinv(g, apply_C(g, f)) - f, Inf) < tol
        @test norm(apply_C(g, apply_Cinv(g, f)) - f, Inf) < tol
        # Integrate the finite bed cosine sum in ξ, independently of the
        # angular sine primitive. No derivative of aliased nodal sines is used.
        xs = reconstruct_x(g, f)
        slope = one(T) + Babenko.integrate_even(g, f) / (2g.L)
        prim = slope .* g.xi_half .+ T(0.25) .* sin.(2 .* g.u_half)
        deriv = slope .+ T(0.5) .* cos.(2 .* g.u_half) ./ g.xi_prime
        if isone(q)
            k = 2T(pi) / g.L
            prim .+= T(0.25) * (coth(k) - one(T)) .* sin.(k .* g.xi_half)
            deriv .+= T(0.25) * k * (coth(k) - one(T)) .* cos.(k .* g.xi_half)
        else
            for (j, k) in pairs(g.bed_k)
                c = Babenko.inner_even(g, f, view(g.bed_cos, :, j)) / g.L
                b = 2c / expm1(2k)
                prim .+= b .* sin.(k .* g.xi_half)
                deriv .+= (b * k) .* cos.(k .* g.xi_half)
            end
        end
        @test xs[1] == zero(T)
        @test norm(xs - prim, Inf) < tol
        @test norm(apply_C(g, f) .+ one(T) .- deriv, Inf) < tol
        other = BabenkoGrid(T, 64, T(4); clustering = q)
        @test norm(regrid_even(g, f, other) - f[1:2:end], Inf) < tol
    end
end

@testset "Analytical Fréchet Jacobians (gravity and capillary–gravity)" begin
    for (q, Bo) in ((1.0, 0.0), (0.3, 0.0), (1.0, 0.25), (0.3, 0.45))
        g = BabenkoGrid(64, 18.0; clustering = q)
        eta = 0.25 .* sech.(0.5 .* g.xi_half) .^ 2
        v = 0.3 .* exp.(-0.4 .* g.xi_half .^ 2) .+ 0.1 .* cos.(pi / 18.0 .* g.xi_half)
        w = 0.2 .* sech.(0.6 .* g.xi_half) .^ 2
        Fr2 = 1.35

        if iszero(Bo)
            # Centering the quadratic term must leave the discrete raw
            # residual unchanged, even when the grid integrates C1 inexactly.
            raw = (Fr2 .- eta) .* apply_C(g, eta) .- eta .- apply_C(g, eta .^ 2) ./ 2
            @test norm(raw - babenko_residual(g, eta, Fr2), Inf) < 1e-14
        end

        jvp = babenko_jvp(g, eta, Fr2, v; bond = Bo)
        # Balance O(h²) truncation and O(eps/h) subtraction error.
        h = cbrt(eps(Float64))
        fd = (babenko_residual(g, eta .+ h .* v, Fr2; bond = Bo) .-
              babenko_residual(g, eta .- h .* v, Fr2; bond = Bo)) ./ (2h)
        @test maximum(abs, jvp .- fd) < 1e-9 * max(1.0, maximum(abs, jvp))

        # Exact matrix Jacobian matches JVP
        J = babenko_jacobian(g, eta, Fr2; bond = Bo)
        @test maximum(abs, J * v .- jvp) < 1e-13 * max(1.0, maximum(abs, jvp))

        # Exact variational self-adjointness ⟨w, J v⟩_ξ == ⟨J w, v⟩_ξ
        lhs = Babenko.inner_even(g, w, jvp)
        rhs = Babenko.inner_even(g, babenko_jvp(g, eta, Fr2, w; bond = Bo), v)
        @test abs(lhs - rhs) < 1e-11 * max(1.0, abs(lhs))
    end
end

@testset "Grid validation" begin
    @test_throws ArgumentError BabenkoGrid(7, 10.0)
    @test_throws ArgumentError BabenkoGrid(4, 10.0)
    @test_throws ArgumentError BabenkoGrid(16, -1.0)
    @test_throws ArgumentError BabenkoGrid(16, 10.0; clustering = 0.0)
    @test_throws ArgumentError BabenkoGrid(16, 10.0; clustering = 1.5)
end
