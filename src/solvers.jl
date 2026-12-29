# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Solitary-wave solvers for the conformal Babenko equation:
#   1. Petviashvili pseudo-spectral iteration (fixed Froude number or fixed amplitude)
#      following Clamond & Dutykh (2013) and Dutykh & Clamond (2014).
#   2. Exact-Jacobian Newton-Raphson (direct or preconditioned matrix-free GMRES)
#      for fixed Froude, fixed amplitude, or fixed Tanaka crest-velocity parameter omega,
#      on both uniform and Möbius crest-clustered grids, for gravity (Bo = 0) and
#      capillary-gravity (Bo > 0) solitary and generalized solitary waves.

function _default_tol(::Type{T}) where {T<:AbstractFloat}
    T === Float32 && return T(1e-5)
    T === Float64 && return T(1e-14)
    return T(32) * eps(T)
end

# Distinguish the iteration target from the attainable unscaled residual.
# Differentiation amplifies roundoff by the largest local wavenumber. Only
# automatic tolerances include this allowance. An explicit tolerance is binding.
function _solver_tolerances(g::BabenkoGrid{T}, requested, factor) where {T}
    if !isnothing(requested)
        tol = _check_positive_float(T, requested, "tol")
        return tol, tol
    end
    step = _default_tol(T)
    kmax = maximum(g.C_sym) / g.clustering
    # GenericFFT accumulates more roundoff than FFTW on long transforms.
    fft_factor = T === Float32 || T === Float64 ? 16 : 64
    residual = max(T(factor) * step, min(sqrt(eps(T)), fft_factor * eps(T) * kmax))
    return step, residual
end

function _profile(::Type{T}, eta0::AbstractVector, M::Int) where {T}
    all(x -> x isa Real && !(x isa Bool) && isfinite(x), eta0) ||
        throw(ArgumentError("Give a finite real initial elevation at every half-grid node."))
    length(eta0) == M ||
        throw(DimensionMismatch("Initial guess must have length $M, got $(length(eta0))."))
    eta = collect(T, eta0)
    all(isfinite, eta) || throw(ArgumentError("The initial elevation is out of range for $T."))
    return eta
end

_initial_on_grid(eta::AbstractVector, g::BabenkoGrid{T}) where {T} = _profile(T, eta, g.M)

function _initial_on_grid(w::SolitaryWave, g::BabenkoGrid{T}) where {T}
    _check_froude(T, w.froude, "initial.froude")
    old = w.grid
    eta = _profile(T, w.eta_half, old.M)
    if old.N == g.N && T(old.L) == g.L && T(old.clustering) == g.clustering
        return eta
    end
    src = eltype(old) === T && T !== BigFloat ? old :
          BabenkoGrid(T, old.N, T(old.L); clustering = T(old.clustering))
    return regrid_even(src, eta, g)
end

function _require_convergence(res, tol, iterations, message)
    isfinite(res) && res <= tol ||
        throw(BabenkoConvergenceError("$message (required residual ⩽ $tol)", iterations, res))
end

# Always evaluate the original equation at the state we actually return.
function _checked_solution(g, eta, Fr, Bo, physical, tol, iterations, method, history;
                           constraint_error = zero(Fr))
    isfinite(Fr^2) && Fr^2 > 0 && all(isfinite, eta) && isfinite(constraint_error) ||
        throw(BabenkoConvergenceError("Invalid final state in $method", iterations, oftype(Fr, NaN)))
    wave = _build_wave(g, eta, Fr; bond = Bo, physical..., iterations, method, history)
    _require_convergence(max(wave.residual, abs(constraint_error)), tol, iterations,
                         "$method failed to converge")
    all(isfinite, wave.Ceta_half) && all(isfinite, wave.eta_xi_half) && all(isfinite, wave.xs_half) ||
        throw(BabenkoConvergenceError("Nonfinite reconstructed surface in $method", iterations, oftype(Fr, NaN)))
    return wave
end

# Lightweight restarted GMRES in generic floating-point precision T with right preconditioning.
function _gmres_solve(
    matvec,
    precond,
    b::AbstractVector{T};
    tol::T = T(100) * eps(T),
    maxiter::Int = 200,
    restart::Int = 60,
) where {T<:AbstractFloat}
    n = length(b)
    x = zeros(T, n)
    bnorm = norm(b)
    iszero(bnorm) && return x, 0, zero(T)
    target = tol * bnorm
    r = copy(b)
    rnorm = bnorm
    total_it = 0

    while rnorm > target && total_it < maxiter
        m = min(restart, maxiter - total_it, n)
        V = Vector{Vector{T}}(undef, m + 1)
        Z = Vector{Vector{T}}(undef, m)
        H = zeros(T, m + 1, m)
        cs = zeros(T, m)
        sn = zeros(T, m)
        g = zeros(T, m + 1)

        V[1] = r ./ rnorm
        g[1] = rnorm
        k_done = 0

        for j in 1:m
            total_it += 1
            k_done = j
            z = precond(V[j])
            Z[j] = z
            w = matvec(z)
            # Modified Gram-Schmidt with reorthogonalisation for extended precision.
            for pass in 1:2
                for i in 1:j
                    hij = dot(V[i], w)
                    H[i, j] += hij
                    axpy!(-hij, V[i], w)
                end
            end
            h_next = norm(w)
            H[j + 1, j] = h_next
            if h_next > zero(T)
                V[j + 1] = w ./ h_next
            else
                V[j + 1] = zeros(T, n)
            end

            # Apply previous Givens rotations.
            for i in 1:(j - 1)
                tmp = cs[i] * H[i, j] + sn[i] * H[i + 1, j]
                H[i + 1, j] = -sn[i] * H[i, j] + cs[i] * H[i + 1, j]
                H[i, j] = tmp
            end
            # Compute new Givens rotation.
            a = H[j, j]
            b_el = H[j + 1, j]
            rho = hypot(a, b_el)
            if iszero(rho)
                cs[j] = one(T)
                sn[j] = zero(T)
            else
                cs[j] = a / rho
                sn[j] = b_el / rho
            end
            H[j, j] = cs[j] * a + sn[j] * b_el
            H[j + 1, j] = zero(T)
            g_next = -sn[j] * g[j]
            g[j] = cs[j] * g[j]
            g[j + 1] = g_next

            rnorm = abs(g[j + 1])
            (rnorm <= target || iszero(h_next)) && break
        end

        # Back-substitute upper triangular system H[1:k_done, 1:k_done] y = g[1:k_done].
        y = zeros(T, k_done)
        for i in k_done:-1:1
            s = g[i]
            for j in (i + 1):k_done
                s -= H[i, j] * y[j]
            end
            y[i] = iszero(H[i, i]) ? zero(T) : s / H[i, i]
        end
        for j in 1:k_done
            axpy!(y[j], Z[j], x)
        end
        r = b .- matvec(x)
        rnorm = norm(r)
    end
    return x, total_it, rnorm / bnorm
end

function _newton_step(mv, pc, rhs, solver, ktol)
    step, it, relres = _gmres_solve(mv, pc, rhs; tol = ktol, maxiter = solver.krylov_maxiter)
    # The inexact Newton step must reduce the linear defect. The outer
    # residual check remains binding even if GMRES reaches its roundoff floor.
    limit = isnothing(solver.krylov_tol) ? max(ktol, oftype(ktol, 0.5)) : ktol
    _require_convergence(relres, limit, it, "GMRES stagnated in the Newton correction")
    return step
end

"""
    solve_petviashvili(Fr; N = 4096, L = nothing, T = Float64,
                       depth = 1, gravity = 1, density = 1,
                       solver = PetviashviliSolver(), initial = nothing)

Compute a gravity solitary wave at a prescribed positive Froude number.

Give `Fr > 1`, an even full grid size `N ⩾ 8` and optionally a conformal
half-length `L` in depths. The default length follows [`default_domain_length`](@ref).
The optional `initial` vector holds `N ÷ 2 + 1` dimensionless elevations from
the centre to the right endpoint. The positive `depth`, `gravity` and `density`
set physical scales, while `T` selects the arithmetic.

The spectral iteration follows [Clamond and Dutykh (2013)](@cite:Clamond2013)
and [Dutykh and Clamond (2014)](@cite:Dutykh2013b). See
[`PetviashviliSolver`](@ref) for tolerances. Convergence slows near the speed
turning point. Use [`solitary_wave`](@ref) with a crest height or `omega`
to distinguish waves of equal speed.

```jldoctest
julia> using Babenko

julia> w = solve_petviashvili(1.25; N = 1024);

julia> round(invariants(w).amplitude; digits = 6)
0.600028
```
"""
function solve_petviashvili(
    Fr_in::Real;
    N::Integer = 4096,
    L::Union{Nothing, Real} = nothing,
    T::Type{<:AbstractFloat} = Float64,
    depth::Real = one(T),
    gravity::Real = one(T),
    density::Real = one(T),
    solver::PetviashviliSolver = PetviashviliSolver(),
    initial::Union{Nothing, AbstractVector} = nothing,
)
    physical = _physical_parameters(T, depth, gravity, density)
    Fr = _check_froude(T, Fr_in, "Fr")
    Fr > one(T) || throw(ArgumentError("Fixed-Froude Petviashvili requires Fr > 1 (got Fr = $Fr_in)."))
    F2 = Fr^2
    L_val = isnothing(L) ? default_domain_length(Fr; T = T) : _check_positive_float(T, L, "L")
    g = BabenkoGrid(T, N, L_val; clustering = one(T))

    # Linear Babenko symbol LOP = F2 * C - 1 and its inverse on uniform Fourier grid.
    LOP = F2 .* g.C_sym .- one(T)
    LOI = inv.(LOP)
    γ = _check_positive_float(T, solver.gamma, "gamma")
    tol, res_tol = _solver_tolerances(g, solver.tol, 10)
    seed = isnothing(initial) ? kdv_profile(g.xi_half, Fr; bond = zero(T)) : initial
    eta = _profile(T, seed, g.M)

    history = T[]
    res = T(Inf)
    best_res = T(Inf)
    stale = 0
    niter = 0
    for it in 1:solver.maxiter
        niter = it
        eta_full = _expand_even(g, eta)
        eta_hat = _fft_forward(g, eta_full)
        eta2_hat = _fft_forward(g, eta_full .^ 2)
        Ceta_full = _fft_backward(g, g.C_sym .* eta_hat)
        Leta_hat = LOP .* eta_hat
        Nl_hat = T(0.5) .* (g.C_sym .* eta2_hat) .+ _fft_forward(g, complex.(real.(eta_full) .* real.(Ceta_full)))

        # Stabilizing factor S = (⟨η, Lη⟩ / ⟨η, N(η)⟩)^γ in accumulator precision.
        A = WaterWaveBase.accumulator_precision(T)
        S1 = zero(A)
        S2 = zero(A)
        @inbounds for j in 1:g.N
            re_e = A(real(eta_hat[j]))
            im_e = A(imag(eta_hat[j]))
            S1 += re_e * A(real(Leta_hat[j])) + im_e * A(imag(Leta_hat[j]))
            S2 += re_e * A(real(Nl_hat[j])) + im_e * A(imag(Nl_hat[j]))
        end
        (isfinite(S1) && isfinite(S2) && S2 != zero(A)) ||
            throw(BabenkoConvergenceError("Degenerate Petviashvili stabilizing factor", it, res))
        ratio = T(S1 / S2)
        isfinite(ratio) && ratio > zero(T) ||
            throw(BabenkoConvergenceError("Non-positive Petviashvili Rayleigh quotient ($ratio); wave may exceed the Froude turning point", it, res))
        S = ratio^γ

        eta1_full = _fft_backward(g, (S .* LOI) .* Nl_hat)
        eta1 = T[real(eta1_full[j]) for j in 1:g.M]
        all(isfinite, eta1) ||
            throw(BabenkoConvergenceError("Nonfinite iterate in Petviashvili iteration", it, T(NaN)))

        err = maximum(j -> abs(eta1[j] - eta[j]), 1:g.M)
        res_full = _fft_backward(g, Leta_hat .- Nl_hat)
        res = maximum(j -> abs(real(res_full[j])), 1:g.M)
        isfinite(err) && isfinite(res) ||
            throw(BabenkoConvergenceError("Nonfinite Petviashvili defect", it, res))
        solver.record_history && push!(history, res)
        eta = eta1
        if res < best_res * T(0.99)
            best_res = res
            stale = 0
        elseif res <= res_tol
            stale += 1
        end
        res <= res_tol && (err <= tol || stale >= 10) && break
    end

    return _checked_solution(g, eta, Fr, zero(T), physical, res_tol, niter,
                             :petviashvili, history)
end

"""
    solve_petviashvili_amplitude(a_over_d; N = 4096, L = nothing, T = Float64,
                                 depth = 1, gravity = 1, density = 1,
                                 solver = PetviashviliSolver(), initial = nothing)

Compute a gravity solitary wave at a prescribed relative crest height.

Give `a_over_d = a / d` in `(0, 0.79]`. For a physical elevation `a` in metres,
use `solitary_wave(amplitude = a, depth = d)`. The grid, physical scales,
initial profile and solver options follow [`solve_petviashvili`](@ref).

The amplitude iteration renormalizes the crest and updates `Fr² = 1 + 3 V / M`
using the virial relation described by [Clamond and Dutykh (2013)](@cite:Clamond2013)
and [Dutykh and Clamond (2014)](@cite:Dutykh2013b). For steep crests near
`a/d = 0.78` and above, [`solitary_wave`](@ref) can concentrate nodes near the crest.

```jldoctest
julia> using Babenko

julia> w = solve_petviashvili_amplitude(0.4; N = 1024);

julia> round(invariants(w).froude; digits = 6)
1.178075
```
"""
function solve_petviashvili_amplitude(
    a_in::Real;
    N::Integer = 4096,
    L::Union{Nothing, Real} = nothing,
    T::Type{<:AbstractFloat} = Float64,
    depth::Real = one(T),
    gravity::Real = one(T),
    density::Real = one(T),
    solver::PetviashviliSolver = PetviashviliSolver(),
    initial::Union{Nothing, AbstractVector} = nothing,
)
    physical = _physical_parameters(T, depth, gravity, density)
    a = _check_positive_float(T, a_in, "amplitude")
    a <= T(0.79) ||
        throw(ArgumentError("Petviashvili amplitude iteration is limited to a/d ⩽ 0.79 (got $a_in). Use solve_newton or solitary_wave for steeper waves."))
    Fr0 = grimshaw_froude(a)
    L_val = isnothing(L) ? default_domain_length(Fr0; T = T) : _check_positive_float(T, L, "L")
    g = BabenkoGrid(T, N, L_val; clustering = one(T))

    γ = _check_positive_float(T, solver.gamma, "gamma")
    tol, res_tol = _solver_tolerances(g, solver.tol, 10)
    seed = isnothing(initial) ? kdv_amplitude_profile(g.xi_half, a) : initial
    eta = _profile(T, seed, g.M)

    F2 = Fr0^2
    history = T[]
    res = T(Inf)
    best_res = T(Inf)
    stale = 0
    niter = 0
    for it in 1:solver.maxiter
        niter = it
        eta_full = _expand_even(g, eta)
        eta_hat = _fft_forward(g, eta_full)
        eta2_hat = _fft_forward(g, eta_full .^ 2)
        Ceta_full = _fft_backward(g, g.C_sym .* eta_hat)
        Ceta_half = T[real(Ceta_full[j]) for j in 1:g.M]

        # Virial update Fr² = 1 + 3 V / M (Starr 1947; Longuet-Higgins 1974).
        A_one = one(T) .+ Ceta_half
        M0 = integrate_even(g, eta .* A_one)
        V0 = T(0.5) * integrate_even(g, (eta .^ 2) .* A_one)
        isfinite(M0) && isfinite(V0) && M0 > zero(T) ||
            throw(BabenkoConvergenceError("Non-positive mass during amplitude Petviashvili iteration", it, res))
        F2 = one(T) + T(3) * V0 / M0
        isfinite(F2) && F2 > one(T) ||
            throw(BabenkoConvergenceError("Invalid squared Froude number in amplitude iteration", it, res))

        LOP = F2 .* g.C_sym .- one(T)
        LOI = inv.(LOP)
        Leta_hat = LOP .* eta_hat
        Nl_hat = T(0.5) .* (g.C_sym .* eta2_hat) .+ _fft_forward(g, complex.(real.(eta_full) .* real.(Ceta_full)))

        Acc = WaterWaveBase.accumulator_precision(T)
        S1 = zero(Acc)
        S2 = zero(Acc)
        @inbounds for j in 1:g.N
            re_e = Acc(real(eta_hat[j]))
            im_e = Acc(imag(eta_hat[j]))
            S1 += re_e * Acc(real(Leta_hat[j])) + im_e * Acc(imag(Leta_hat[j]))
            S2 += re_e * Acc(real(Nl_hat[j])) + im_e * Acc(imag(Nl_hat[j]))
        end
        (isfinite(S1) && isfinite(S2) && S2 != zero(Acc) && S1 / S2 > zero(Acc)) ||
            throw(BabenkoConvergenceError("Degenerate Petviashvili stabilizing factor", it, res))
        S = T(S1 / S2)^γ

        eta1_full = _fft_backward(g, (S .* LOI) .* Nl_hat)
        eta1 = T[real(eta1_full[j]) for j in 1:g.M]
        peak = maximum(eta1)
        (isfinite(peak) && peak > zero(T)) ||
            throw(BabenkoConvergenceError("Non-positive crest height during amplitude Petviashvili iteration", it, T(NaN)))
        eta1 .*= (a / peak)
        all(isfinite, eta1) ||
            throw(BabenkoConvergenceError("Nonfinite amplitude iterate", it, T(NaN)))

        err = maximum(j -> abs(eta1[j] - eta[j]), 1:g.M)
        res_full = _fft_backward(g, Leta_hat .- Nl_hat)
        res = maximum(j -> abs(real(res_full[j])), 1:g.M)
        isfinite(err) && isfinite(res) ||
            throw(BabenkoConvergenceError("Nonfinite Petviashvili defect", it, res))
        solver.record_history && push!(history, res)
        eta = eta1
        if res < best_res * T(0.99)
            best_res = res
            stale = 0
        elseif res <= res_tol
            stale += 1
        end
        res <= res_tol && (err <= tol || stale >= 10) && break
    end

    return _checked_solution(g, eta, sqrt(F2), zero(T), physical, res_tol, niter,
                             :petviashvili_amplitude, history; constraint_error = eta[1] - a)
end

"""
    solve_newton(grid, eta0, Fr0; bond = 0, constraint = :froude, target = nothing,
                 depth = 1, gravity = 1, density = 1, solver = NewtonSolver())

Solve the even Babenko equation from an initial surface and signed Froude number.

Supply `grid.M` finite dimensionless elevations in `eta0` and a nonzero `Fr0`.
The Bond number `bond` is nonnegative. The positive `depth`, `gravity` and
`density` set physical units. See [`NewtonSolver`](@ref) for solver options.

The default `constraint = :froude` holds `Fr0` fixed. With `:amplitude` the
bordered Newton solve fixes the dimensionless central elevation `η(0)`,
defaulting to `eta0[1]`. With `:omega` it fixes the gravity parameter
`ω = 1 − Fr² + 2η(0)` of [Tanaka (1986)](@cite:Tanaka1986), defaulting to
its initial value. Give `target` to prescribe either scalar. The latter
two modes solve for `Fr²` and retain the sign of `Fr0`.

This low-level solve accepts algebraic solutions, including the flat state.
Use [`solitary_wave`](@ref) for branch and regime checks. Invalid scalar data
raise `ArgumentError`, an incorrect profile length raises `DimensionMismatch`,
and failure of the convergence checks raises [`BabenkoConvergenceError`](@ref).

```jldoctest
julia> using Babenko

julia> g = BabenkoGrid(256, 36.0; clustering = 0.5);

julia> w = solve_newton(g, kdv_profile(g.xi_half, 1.15), 1.15);

julia> round(invariants(w).amplitude; digits = 6)
0.330075
```
"""
function solve_newton(
    g::BabenkoGrid{T},
    eta0::AbstractVector,
    Fr0::Real;
    bond::Real = zero(T),
    constraint::Symbol = :froude,
    target::Union{Nothing, Real} = nothing,
    depth::Real = one(T),
    gravity::Real = one(T),
    density::Real = one(T),
    solver::NewtonSolver = NewtonSolver(),
) where {T<:AbstractFloat}
    constraint in (:froude, :amplitude, :omega) ||
        throw(ArgumentError("Got constraint = :$constraint. Choose :froude, :amplitude, or :omega."))
    Bo = _check_nonnegative_float(T, bond, "bond")
    (constraint === :omega && !iszero(Bo)) &&
        throw(ArgumentError("The linear crest-velocity constraint :omega applies to gravity waves (bond == 0)."))

    physical = _physical_parameters(T, depth, gravity, density)
    _check_nonnegative_float(T, Bo * physical.density * physical.gravity * physical.depth^2,
                             "derived surface tension")
    eta = _profile(T, eta0, g.M)
    Fr = _check_froude(T, Fr0, "Fr0")
    Fr_sign = sign(Fr)
    F2 = Fr^2
    tgt = if !isnothing(target)
        _check_finite_float(T, target, "target")
    elseif constraint === :amplitude
        eta[1]
    elseif constraint === :omega
        _check_finite_float(T, one(T) - F2 + T(2) * eta[1], "initial omega")
    else
        zero(T)
    end
    constraint === :omega && !(zero(T) < tgt < one(T)) &&
        throw(ArgumentError("Give an omega target strictly between zero and one."))

    tol, res_tol = _solver_tolerances(g, solver.tol, 100)
    ktol = isnothing(solver.krylov_tol) ? max(tol / T(100), T(10) * eps(T)) :
           _check_positive_float(T, solver.krylov_tol, "krylov_tol")
    use_krylov = solver.linear_solver === :krylov ||
                 (solver.linear_solver === :auto && (g.M > 513 || T === BigFloat))

    function eval_aug(e_vec::Vector{T}, f2::T)
        r = babenko_residual(g, e_vec, f2; bond = Bo)
        if constraint === :froude
            return r, zero(T)
        elseif constraint === :amplitude
            return r, e_vec[1] - tgt
        else
            return r, (one(T) - f2 + T(2) * e_vec[1]) - tgt
        end
    end

    history = T[]
    r, rc = eval_aug(eta, F2)
    res_norm = max(maximum(abs, r), abs(rc))
    solver.record_history && push!(history, res_norm)
    niter = 0

    # For generalized capillary–gravity solitary waves (0 < Bo < 1/3, Fr² > 1),
    # linear resonances make pure undamped Newton sensitive to initial jumps; use
    # adaptive Levenberg–Marquardt transitioning smoothly to quadratic Newton.
    use_lm = (constraint === :froude) && !use_krylov && (zero(T) < Bo < one(T) / T(3)) && (F2 > one(T))
    lm_lambda = T(0.05)

    for it in 1:solver.maxiter
        isfinite(res_norm) ||
            throw(BabenkoConvergenceError("Nonfinite Newton residual", it - 1, res_norm))
        res_norm <= tol && break
        niter = it
        Ceta = apply_C(g, eta)
        eta_xi = iszero(Bo) ? nothing : apply_D_even(g, eta)

        if use_lm
            J = babenko_jacobian(g, eta, F2; bond = Bo)
            # Switch cleanly to pure Newton once well inside the quadratic basin.
            if res_norm < T(1e-5) && lm_lambda <= T(1e-10)
                F_lu = lu(J; check = false)
                if issuccess(F_lu)
                    deta = -(F_lu \ r)
                    eta_try = eta .+ deta
                    r_try, rc_try = eval_aug(eta_try, F2)
                    n_try = maximum(abs, r_try)
                    if isfinite(n_try) && n_try < res_norm
                        eta, r, rc, res_norm = eta_try, r_try, rc_try, n_try
                        solver.record_history && push!(history, res_norm)
                        continue
                    end
                end
            end
            JtJ = transpose(J) * J
            g_vec = -(transpose(J) * r)
            r2_cur = dot(r, r)
            accepted_lm = false
            for _ in 1:16
                A_lm = copy(JtJ)
                @inbounds for i in 1:g.M
                    A_lm[i, i] += lm_lambda
                end
                F_lm = lu(A_lm; check = false)
                if issuccess(F_lm)
                    d_lm = F_lm \ g_vec
                    eta_try = eta .+ d_lm
                    r_try, rc_try = eval_aug(eta_try, F2)
                    if all(isfinite, r_try) && dot(r_try, r_try) < r2_cur
                        eta, r, rc = eta_try, r_try, rc_try
                        res_norm = maximum(abs, r)
                        lm_lambda = max(lm_lambda * T(0.25), T(1e-14))
                        accepted_lm = true
                        solver.record_history && push!(history, res_norm)
                        break
                    end
                end
                lm_lambda = min(lm_lambda * T(5), T(1e8))
            end
            accepted_lm || break
            continue
        end

        if constraint === :froude
            if !use_krylov
                J = babenko_jacobian(g, eta, F2; bond = Bo)
                F_lu = lu(J; check = false)
                issuccess(F_lu) ||
                    throw(BabenkoConvergenceError("Singular Jacobian in Newton solver", it, res_norm))
                deta = -(F_lu \ r)
            else
                mv(v) = babenko_jvp(g, eta, F2, v; bond = Bo, Ceta = Ceta, eta_xi = eta_xi)
                pc(v) = babenko_precondition(g, eta, F2, v; bond = Bo)
                deta = _newton_step(mv, pc, -r, solver, ktol)
            end
            dF2 = zero(T)
        else
            # Bordered (M + 1) x (M + 1) system:
            #   [ J    Ceta ] [ deta ] = -[ r  ]
            #   [ c^T  d    ] [ dF2  ]    [ rc ]
            if !use_krylov
                M = g.M
                J = babenko_jacobian(g, eta, F2; bond = Bo)
                A_aug = zeros(T, M + 1, M + 1)
                A_aug[1:M, 1:M] .= J
                A_aug[1:M, M + 1] .= Ceta
                if constraint === :amplitude
                    A_aug[M + 1, 1] = one(T)
                    A_aug[M + 1, M + 1] = zero(T)
                else
                    A_aug[M + 1, 1] = T(2)
                    A_aug[M + 1, M + 1] = -one(T)
                end
                rhs_aug = Vector{T}(undef, M + 1)
                rhs_aug[1:M] .= -r
                rhs_aug[M + 1] = -rc
                F_lu = lu(A_aug; check = false)
                issuccess(F_lu) ||
                    throw(BabenkoConvergenceError("Singular bordered Jacobian in Newton solver", it, res_norm))
                sol = F_lu \ rhs_aug
                deta = sol[1:M]
                dF2 = sol[M + 1]
            else
                M = g.M
                function mv_aug(z::Vector{T})
                    v = @view z[1:M]
                    df = z[M + 1]
                    out = Vector{T}(undef, M + 1)
                    out[1:M] .= babenko_jvp(g, eta, F2, v; bond = Bo, Ceta = Ceta, eta_xi = eta_xi) .+ df .* Ceta
                    if constraint === :amplitude
                        out[M + 1] = v[1]
                    else
                        out[M + 1] = T(2) * v[1] - df
                    end
                    return out
                end
                function pc_aug(z::Vector{T})
                    out = Vector{T}(undef, M + 1)
                    out[1:M] .= babenko_precondition(g, eta, F2, @view(z[1:M]); bond = Bo)
                    out[M + 1] = constraint === :amplitude ? z[M + 1] : -z[M + 1]
                    return out
                end
                rhs_aug = Vector{T}(undef, M + 1)
                rhs_aug[1:M] .= -r
                rhs_aug[M + 1] = -rc
                sol = _newton_step(mv_aug, pc_aug, rhs_aug, solver, ktol)
                deta = sol[1:M]
                dF2 = sol[M + 1]
            end
        end

        all(isfinite, deta) && isfinite(dF2) ||
            throw(BabenkoConvergenceError("Nonfinite Newton step", it, res_norm))

        # Backtracking line search ensuring residual decrease and F2 > 0.
        α = one(T)
        accepted = false
        best_eta = eta
        best_F2 = F2
        best_r = r
        best_rc = rc
        best_norm = res_norm
        max_ls = solver.line_search ? 12 : 1
        for _ in 1:max_ls
            F2_try = F2 + α * dF2
            if isfinite(F2_try) && F2_try > zero(T)
                eta_try = eta .+ α .* deta
                r_try, rc_try = eval_aug(eta_try, F2_try)
                n_try = max(maximum(abs, r_try), abs(rc_try))
                if isfinite(n_try) && (n_try < res_norm || !solver.line_search || n_try <= tol)
                    best_eta = eta_try
                    best_F2 = F2_try
                    best_r = r_try
                    best_rc = rc_try
                    best_norm = n_try
                    accepted = true
                    break
                end
            end
            α *= T(0.5)
        end
        # Levenberg–Marquardt trust-region fallback for near-resonant capillary–gravity
        # generalized solitary waves (0 < Bo < 1/3) when pure Newton backtracking stalls.
        if !accepted && constraint === :froude && !use_krylov && !iszero(Bo)
            J = babenko_jacobian(g, eta, F2; bond = Bo)
            JtJ = transpose(J) * J
            g_vec = -(transpose(J) * r)
            r2_cur = dot(r, r)
            diag_scale = max(one(T), maximum(i -> abs(JtJ[i, i]), 1:g.M))
            λ = T(1e-4) * diag_scale
            for _ in 1:10
                A_lm = copy(JtJ)
                @inbounds for i in 1:g.M
                    A_lm[i, i] += λ
                end
                F_lm = lu(A_lm; check = false)
                if issuccess(F_lm)
                    d_lm = F_lm \ g_vec
                    eta_try = eta .+ d_lm
                    r_try, rc_try = eval_aug(eta_try, F2)
                    if all(isfinite, r_try) && dot(r_try, r_try) < r2_cur
                        best_eta = eta_try
                        best_F2 = F2
                        best_r = r_try
                        best_rc = rc_try
                        best_norm = maximum(abs, r_try)
                        accepted = true
                        break
                    end
                end
                λ *= T(10)
            end
        end
        if !accepted
            # Take a damped step if line search could not strictly decrease norm (near roundoff floor).
            F2_try = F2 + α * dF2
            if isfinite(F2_try) && F2_try > zero(T)
                best_eta = eta .+ α .* deta
                best_F2 = F2_try
                best_r, best_rc = eval_aug(best_eta, best_F2)
                best_norm = max(maximum(abs, best_r), abs(best_rc))
            end
        end

        step_norm = max(maximum(abs, best_eta .- eta), abs(best_F2 - F2))
        eta, F2, r, rc, res_norm = best_eta, best_F2, best_r, best_rc, best_norm
        solver.record_history && push!(history, res_norm)
        step_norm <= T(4) * eps(T) && res_norm <= res_tol && break
    end

    Fr = Fr_sign * sqrt(F2)
    method = constraint === :froude ? :newton : Symbol(:newton_, constraint)
    constraint_error = constraint === :omega ? one(T) - Fr^2 + T(2) * eta[1] - tgt : rc
    return _checked_solution(g, eta, Fr, Bo, physical, res_tol, niter, method, history;
                             constraint_error)
end

"""
    solitary_wave(prob::BabenkoProblem; froude = nothing, amplitude = nothing,
                  omega = nothing, method = :auto, initial = nothing,
                  tol = nothing, maxiter = nothing)
    solitary_wave(; T = Float64, depth = 1, gravity = 1, density = 1,
                  surface_tension = nothing, bond = nothing,
                  froude = nothing, amplitude = nothing, omega = nothing,
                  N = nothing, L = nothing, clustering = nothing,
                  method = :auto, initial = nothing, tol = nothing, maxiter = nothing)

Compute a steady gravity or capillary–gravity solitary wave over a flat bed.

Provide a [`BabenkoProblem`](@ref) or its physical and grid keywords. Choose
exactly one of the following wave parameters.

- The Froude number `froude = c / √(g d)` must exceed one for pure gravity.
  Obtain a left-moving gravity wave with `WaterWaveBase.apply_symmetry(WaterWaveBase.TimeReversal(), wave)`.
  For `0 < Bo ⩽ 1/3` give `abs(froude) > 1`. For a depression wave with
  `Bo > 1/3` give `0 < abs(froude) < 1`. Capillary waves require `froude`.
- The gravity crest `amplitude = a` is in the same physical units as `depth = d`.
  For instance, `amplitude = 0.4` at `depth = 2` means `a/d = 0.2`.
  Give `0 < a/d < 0.8332`. The highest waves require a resolution study.
- The dimensionless gravity parameter `omega = 1 − Fr² + 2a/d` lies between
  zero and one. It distinguishes waves across the speed folds discussed by
  [Tanaka (1986)](@cite:Tanaka1986).

The default `method = :auto` uses Petviashvili iteration for unseeded uniform
gravity waves with `froude ⩽ 1.292` or `a/d ⩽ 0.75` and Newton otherwise.
Explicit `:petviashvili` requires a uniform gravity grid and either a Froude
number or `a/d ⩽ 0.79`. Explicit `:newton` also supports clustering and `omega`.
The optional `initial` is a [`SolitaryWave`](@ref) to interpolate or a vector
of `N ÷ 2 + 1` dimensionless elevations on the requested half-grid.
The keyword constructor selects the grid from the regime and steepness,
using progressively finer clustered grids above `a/d = 0.78` or `omega = 0.90`.
An explicit `N`, `L` or `clustering` overrides that choice.

An explicit `tol` bounds the maximum discrete residual and target error.
See [`PetviashviliSolver`](@ref) and [`NewtonSolver`](@ref) for automatic
tolerances. The default `maxiter` is 50,000 for Petviashvili, 60 per gravity
Newton solve and 80 for capillary Newton. Invalid options raise `ArgumentError`.
A failed iteration or flat solution raises [`BabenkoConvergenceError`](@ref).
On clustered gravity grids the solver also rejects gross violations of the
virial identity. The automatic steep grid checks the surface stress, crest
velocity and spectral tail. These checks can detect poor resolution but
cannot bound the physical error. Check [`invariants`](@ref) under refinement.

```jldoctest
julia> using Babenko

julia> w = solitary_wave(froude = 1.25, N = 1024);

julia> round(invariants(w).amplitude; digits = 6)
0.600028
```
"""
function solitary_wave(
    prob::BabenkoProblem{T};
    froude::Union{Nothing, Real} = nothing,
    amplitude::Union{Nothing, Real} = nothing,
    omega::Union{Nothing, Real} = nothing,
    method::Symbol = :auto,
    initial::Union{Nothing, SolitaryWave, AbstractVector} = nothing,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Union{Nothing, Integer} = nothing,
) where {T<:AbstractFloat}
    chosen = (!isnothing(froude)) + (!isnothing(amplitude)) + (!isnothing(omega))
    chosen == 1 || throw(ArgumentError(
        "Specify exactly one of froude, amplitude, or omega (got $chosen)."))
    method in (:auto, :petviashvili, :newton) ||
        throw(ArgumentError("Got method = :$method. Choose :auto, :petviashvili, or :newton."))

    physical = _physical_parameters(T, prob.depth, prob.gravity, prob.density)
    Bo = _check_nonnegative_float(T, prob.bond, "bond")
    if method === :petviashvili
        iszero(Bo) && isone(prob.clustering) && isnothing(omega) || throw(ArgumentError(
            "Petviashvili requires a uniform gravity grid and a Froude or amplitude target."))
    end
    !iszero(Bo) && isnothing(froude) &&
        throw(ArgumentError("Capillary–gravity waves require a Froude number."))

    constraint, target = if !isnothing(froude)
        Fr = _check_froude(T, froude)
        if iszero(Bo)
            Fr > one(T) || throw(ArgumentError("Gravity solitary waves require Fr > 1."))
        elseif Bo <= one(T) / T(3)
            abs(Fr) > one(T) || throw(ArgumentError("For 0 < Bo ⩽ 1/3 give abs(Fr) > 1."))
        else
            abs(Fr) < one(T) || throw(ArgumentError("For Bo > 1/3 give 0 < abs(Fr) < 1."))
        end
        (:froude, Fr)
    elseif !isnothing(amplitude)
        a = _check_positive_float(T, amplitude, "amplitude") / prob.depth
        zero(T) < a < T(0.8332) ||
            throw(ArgumentError("Give a relative gravity crest height 0 < a/d < 0.8332."))
        (:amplitude, a)
    else
        ω = _check_positive_float(T, omega, "omega")
        ω < one(T) || throw(ArgumentError("Give omega strictly between zero and one."))
        (:omega, ω)
    end
    pet = method === :petviashvili || (method === :auto && iszero(Bo) &&
          isone(prob.clustering) && isnothing(initial) &&
          ((constraint === :froude && target <= T(1.292)) ||
           (constraint === :amplitude && target <= T(0.75))))
    wave = if pet
        ps = PetviashviliSolver(; tol, maxiter = something(maxiter, 50_000))
        solve = constraint === :froude ? solve_petviashvili : solve_petviashvili_amplitude
        eta0 = if initial isa SolitaryWave
            Fr0 = constraint === :froude ? target : grimshaw_froude(target)
            len = isnothing(prob.L) ? default_domain_length(Fr0; T) : prob.L
            _initial_on_grid(initial, BabenkoGrid(T, prob.N, len))
        else
            initial
        end
        solve(target; N = prob.N, L = prob.L, T, physical..., solver = ps, initial = eta0)
    elseif constraint === :froude
        Fr = target
        ns = NewtonSolver(; tol, maxiter = something(maxiter, iszero(Bo) ? 60 : 80))
        len = isnothing(prob.L) ? default_domain_length(Fr; bond = Bo, T) : prob.L
        g = BabenkoGrid(T, prob.N, len; clustering = prob.clustering)
        eta0 = if !isnothing(initial)
            _initial_on_grid(initial, g)
        elseif iszero(Bo) && T(1.18) < Fr <= T(1.2935)
            # A coarse gravity solve keeps Newton in the nontrivial basin.
            ps = PetviashviliSolver(tol = max(T(1e-6), 100eps(T)), maxiter = 5000)
            warm = solve_petviashvili(Fr; N = clamp(prob.N, 256, 1024), L = len, T, solver = ps)
            _initial_on_grid(warm, g)
        else
            kdv_profile(g.xi_half, Fr; bond = Bo)
        end
        solve_newton(g, eta0, Fr; bond = Bo, physical..., solver = ns)
    else
        _solve_steep_gravity(prob, constraint, target; initial, tol, maxiter)
    end
    _, res_tol = _solver_tolerances(wave.grid, tol, pet ? 10 : 100)
    achieved = constraint === :froude ? wave.froude : constraint === :amplitude ?
               wave.eta_half[1] : _gravity_omega(wave.eta_half, wave.froude^2)
    _require_convergence(max(wave.residual, abs(achieved - target)), res_tol, wave.iterations,
                         "The solitary wave missed its target")
    lo, hi = extrema(wave.eta_half)
    isfinite(hi - lo) && hi - lo > 32eps(T) * max(one(T), abs(hi), abs(lo)) ||
        throw(BabenkoConvergenceError("The iteration reached a flat state", wave.iterations, wave.residual))
    if iszero(Bo) && !isone(wave.grid.clustering)
        _require_convergence(invariants(wave).virial_residual, max(T(1e-5), 4sqrt(eps(T))),
                             wave.iterations, "Unresolved gravity virial identity. Increase N or use less clustering")
    end
    return wave
end

function _check_steep_resolution(wave::SolitaryWave{T}, inv = invariants(wave)) where {T}
    ω = _gravity_omega(wave.eta_half, wave.froude^2)
    defect = max(abs(inv.omega - ω), inv.bernoulli_residual, _spectral_tail(wave.grid, wave.eta_half))
    _require_convergence(defect, max(T(1e-8), 4sqrt(eps(T))), wave.iterations,
                         "The default grid does not resolve this crest. Refine the grid or increase precision")
end

# Solve at fixed relative height or fixed gravity crest-velocity parameter.
function _solve_steep_gravity(
    prob::BabenkoProblem{T},
    constraint::Symbol,
    target_val::T;
    initial::Union{Nothing, SolitaryWave, AbstractVector} = nothing,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Union{Nothing, Integer} = nothing,
) where {T<:AbstractFloat}
    ns = NewtonSolver(; tol, maxiter = something(maxiter, 60))
    scales = (depth = prob.depth, gravity = prob.gravity, density = prob.density)
    height = constraint === :amplitude
    moderate = target_val <= (height ? T(0.55) : T(0.60))
    a0 = height ? target_val : target_val / (one(T) + T(0.2) * target_val)
    Fr0 = initial isa SolitaryWave ? _check_froude(T, initial.froude, "initial.froude") :
          grimshaw_froude(min(a0, T(0.79)))
    len = if !isnothing(prob.L)
        prob.L
    elseif initial isa SolitaryWave
        T(initial.grid.L)
    else
        max(default_domain_length(Fr0; T), T(40))
    end
    g = BabenkoGrid(T, prob.N, len; clustering = prob.clustering)
    if moderate || !isnothing(initial)
        eta0 = isnothing(initial) ? kdv_amplitude_profile(g.xi_half, a0) : _initial_on_grid(initial, g)
        return solve_newton(g, eta0, Fr0; constraint, target = target_val, scales..., solver = ns)
    end

    # Use the same C⁻¹-preconditioned bordered Newton corrections as the
    # branch tracer. The last correction and raw-residual polish keep the
    # requested constraint fixed, including across speed folds.
    z = _gravity_seed(g, min(a0, T(0.831)); maxiter = ns.maxiter)
    if !height || a0 > T(0.831)
        β = height ? zero(T) : T(0.5)
        target = height ? target_val : (target_val - one(T)) / 2
        z = _gravity_correct(g, z.u, z.p, target; β, maxiter = ns.maxiter)
    end
    step_tol, _ = _solver_tolerances(g, ns.tol, 100)
    return _gravity_wave(g, z, scales; fixed_crest = height, method = Symbol(:newton_, constraint),
                         polish_tol = step_tol)
end

function solitary_wave(;
    T::Type{<:AbstractFloat} = Float64,
    depth::Real = one(T),
    gravity::Real = one(T),
    density::Real = one(T),
    surface_tension::Union{Nothing, Real} = nothing,
    bond::Union{Nothing, Real} = nothing,
    froude::Union{Nothing, Real} = nothing,
    amplitude::Union{Nothing, Real} = nothing,
    omega::Union{Nothing, Real} = nothing,
    N::Union{Nothing, Integer} = nothing,
    L::Union{Nothing, Real} = nothing,
    clustering::Union{Nothing, Real} = nothing,
    method::Symbol = :auto,
    initial::Union{Nothing, SolitaryWave, AbstractVector} = nothing,
    tol::Union{Nothing, Real} = nothing,
    maxiter::Union{Nothing, Integer} = nothing,
)
    d = _check_positive_float(T, depth, "depth")
    a = isnothing(amplitude) ? zero(T) : _check_positive_float(T, amplitude, "amplitude") / d
    ω = isnothing(omega) ? zero(T) : _check_positive_float(T, omega, "omega")
    capillary = (!isnothing(bond) && bond > 0) || (!isnothing(surface_tension) && surface_tension > 0)
    n, q = if method === :petviashvili
        4096, one(T)
    elseif capillary
        512, one(T)
    elseif a > T(0.78) || ω > T(0.90)
        _steep_grid(a, ω)
    elseif a > T(0.76) || ω > T(0.85)
        1536, T(0.075)
    else
        2048, one(T)
    end
    prob = BabenkoProblem(
        T; depth = depth, gravity = gravity, density = density,
        surface_tension = surface_tension, bond = bond,
        N = something(N, n), L = L, clustering = something(clustering, q),
    )
    wave = solitary_wave(prob; froude, amplitude, omega, method, initial, tol, maxiter)
    if (a > T(0.78) || ω > T(0.90)) && method !== :petviashvili &&
       isnothing(N) && isnothing(L) && isnothing(clustering)
        _check_steep_resolution(wave)
    end
    return wave
end
