# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Conformal Babenko spectral operators on uniform (q = 1) and Möbius crest-clustered
# (0 < q < 1) periodic grids in generic floating-point precision (Float32, Float64,
# Double64, BigFloat), together with exact gravity and capillary–gravity Babenko
# residuals and analytical Fréchet derivatives.

function _make_fft_plans(::Type{T}, N::Int) where {T<:AbstractFloat}
    if T <: Union{Float32, Float64}
        z = zeros(Complex{T}, N)
        return FFTW.plan_fft(z; flags = FFTW.ESTIMATE | FFTW.UNALIGNED), FFTW.plan_ifft(z; flags = FFTW.ESTIMATE | FFTW.UNALIGNED)
    else
        return nothing, nothing
    end
end

@inline function _fft_forward(g::BabenkoGrid{T}, v::AbstractVector{Complex{T}}) where {T}
    return isnothing(g.forward) ? GenericFFT.fft(v) : g.forward * v
end

@inline function _fft_backward(g::BabenkoGrid{T}, v̂::AbstractVector{Complex{T}}) where {T}
    return isnothing(g.backward) ? GenericFFT.ifft(v̂) : g.backward * v̂
end

# Overflow- and cancellation-free finite-depth bed remainder symbol:
#   σ_bed(k) = k coth(k) − |k| = 2|k| / (exp(2|k|) − 1),  σ_bed(0) = 1.
@inline function _bed_symbol(k::T) where {T<:AbstractFloat}
    ak = abs(k)
    ak == zero(T) && return one(T)
    x = T(2) * ak
    if x < T(1)
        return x / expm1(x)
    else
        e = exp(-x)
        return (x * e) / (one(T) - e)
    end
end

@inline function _c_symbol(k::T) where {T<:AbstractFloat}
    ak = abs(k)
    ak == zero(T) && return one(T)
    return ak + _bed_symbol(ak)
end

@inline function _cinv_symbol(k::T) where {T<:AbstractFloat}
    ak = abs(k)
    ak == zero(T) && return one(T)
    ak < sqrt(eps(T)) && return one(T) - ak^2 / T(3) + T(2) * ak^4 / T(15)
    return tanh(ak) / ak
end

@inline function _coth_safe(k::T) where {T<:AbstractFloat}
    ak = abs(k)
    ak == zero(T) && return zero(T)
    x = T(2) * ak
    e = exp(-x)
    val = (one(T) + e) / (one(T) - e)
    return k > zero(T) ? val : -val
end

"""
    BabenkoGrid(N, L; clustering = 1, T = Float64)
    BabenkoGrid(T, N, L; clustering = 1)

Construct a periodic conformal grid for the even Babenko equation.

Choose a concrete floating-point type `T`, an even full grid size `N ⩾ 8` and
a positive half-length `L` in units of depth. The half-grid `xi_half` contains
`M = N ÷ 2 + 1` samples on `[0, L]`.

Set `clustering = 1` for a uniform grid or `0 < clustering < 1` to cluster nodes
near the crest `ξ = 0` via the conformal circle automorphism
`tan(π ξ(u) / (2L)) = q tan(u / 2)` ([Lushnikov et al. (2017)](@cite:Lushnikov2017)).
The multiplier of [Dutykh and Clamond (2014)](@cite:Dutykh2013b) splits into
the deep-water operator and a smooth finite-depth remainder. The first is
applied in the uniform angle, the second by cosine quadrature in ξ.

Strong clustering can leave too few nodes in the tail. For a check on
smooth nonlocal data, compare `sum(g.weights_half)` with `2g.L`, `g.C_one`
with ones, and `apply_C(g, f)` with `k * coth(k) .* f` for `k = π/g.L` and
`f = cos.(k .* g.xi_half)`. A localized profile can converge sooner.
Check its physical observables separately under refinement.

```jldoctest
julia> using Babenko

julia> g = BabenkoGrid(Float64, 128, 20; clustering = 0.25);

julia> spacing = diff(g.xi_half);

julia> first(spacing) < last(spacing)
true
```
"""
function BabenkoGrid(::Type{T}, N_in::Integer, L_in::Real; clustering::Real = one(T)) where {T<:AbstractFloat}
    isconcretetype(T) || throw(ArgumentError("Got non-concrete floating-point type $T."))
    N = _check_even_size(N_in)
    M = N ÷ 2 + 1
    L = _check_positive_float(T, L_in, "L")
    q = _check_clustering(T, clustering)
    piT = T(pi)
    du = T(2) * piT / T(N)

    u_half = Vector{T}(undef, M)
    xi_half = Vector{T}(undef, M)
    theta_prime = Vector{T}(undef, M)
    xi_prime = Vector{T}(undef, M)
    weights_half = Vector{T}(undef, M)

    for j in 1:M
        u = j == M ? piT : T(j - 1) * du
        u_half[j] = u
        if j == M
            θ = piT
            dθ = inv(q)
        elseif q == one(T)
            θ = u
            dθ = one(T)
        else
            s, c = sincos(u / T(2))
            θ = T(2) * atan(q * s, c)
            # Cancellation-free derivative dθ/du = q / (cos²(u/2) + q² sin²(u/2)).
            dθ = q / (c^2 + (q * s)^2)
        end
        xi_half[j] = j == M ? L : (L / piT) * θ
        theta_prime[j] = dθ
        xi_prime[j] = (L / piT) * dθ
        factor = (j == 1 || j == M) ? one(T) : T(2)
        weights_half[j] = factor * du * xi_prime[j]
    end

    # Full-grid wavenumbers k_m = m π / L for uniform mode and integer m for u-transforms.
    k_full = Vector{T}(undef, N)
    C_sym = Vector{T}(undef, N)
    Cinv_sym = Vector{T}(undef, N)
    T_sym = Vector{Complex{T}}(undef, N)
    I_sym = Vector{Complex{T}}(undef, N)
    hilbert_u = Vector{Complex{T}}(undef, N)
    deriv_u = Vector{Complex{T}}(undef, N)

    for j in 1:N
        m = j - 1 < N ÷ 2 ? (j - 1) : (j - 1 - N)
        km = T(m) * piT / L
        k_full[j] = km
        C_sym[j] = _c_symbol(km)
        Cinv_sym[j] = _cinv_symbol(km)
        if j == 1
            T_sym[j] = zero(Complex{T})
            I_sym[j] = zero(Complex{T})
            hilbert_u[j] = zero(Complex{T})
            deriv_u[j] = zero(Complex{T})
        elseif j == M
            # Nyquist mode: zero odd symbols so real transforms stay strictly real.
            T_sym[j] = zero(Complex{T})
            I_sym[j] = zero(Complex{T})
            hilbert_u[j] = zero(Complex{T})
            deriv_u[j] = zero(Complex{T})
        else
            T_sym[j] = complex(zero(T), tanh(km))
            I_sym[j] = complex(zero(T), -_coth_safe(km))
            hilbert_u[j] = complex(zero(T), m > 0 ? -one(T) : one(T))
            deriv_u[j] = complex(zero(T), T(m))
        end
    end

    # At Float64 the last retained wavenumber is at least 22. Increase
    # the cutoff with the working precision, including for arbitrary precision.
    k_cut = ceil(Int, (-log(eps(T)) + T(7)) / 2)
    P = isone(q) ? 0 : max(1, ceil(Int, k_cut * L / piT))
    bed_k = Vector{T}(undef, P)
    bed_sigma = similar(bed_k)
    bed_cos = Matrix{T}(undef, M, P)
    bed_sin = similar(bed_cos)
    U = similar(bed_cos)
    V = similar(U)
    for m in 1:P
        km = T(m) * piT / L
        bed_k[m] = km
        bed_sigma[m] = _bed_symbol(km)
        scale = sqrt(bed_sigma[m] / L)
        for j in 1:M
            s, c = j == M ? (zero(T), isodd(m) ? -one(T) : one(T)) : sincos(km * xi_half[j])
            bed_cos[j, m] = c
            bed_sin[j, m] = s
            U[j, m] = scale * c
        end
    end

    fwd, bwd = _make_fft_plans(T, N)
    dct = if T <: Union{Float32, Float64}
        FFTW.plan_r2r(zeros(T, M), FFTW.REDFT00; flags = FFTW.ESTIMATE | FFTW.UNALIGNED)
    end
    abs_m = T.(0:(M - 1))
    inv_m = [iszero(m) ? zero(T) : inv(m) for m in abs_m]
    sum_w = sum(weights_half)
    C_one = isone(q) ? ones(T, M) : sum_w / (2L) .+ U * (transpose(U) * weights_half)
    grid(H) = BabenkoGrid(
        N, M, L, q, du, u_half, xi_half, theta_prime, xi_prime, weights_half,
        k_full, C_sym, Cinv_sym, T_sym, I_sym, hilbert_u, deriv_u,
        bed_k, bed_sigma, bed_cos, bed_sin, fwd, bwd, fwd, bwd, dct,
        abs_m, inv_m, sum_w, U, V, H, C_one,
    )
    # Form V = G U with the inverse G of the deep part plus the mean.
    base = grid(nothing)
    for m in 1:P
        V[:, m] .= _deep_inverse(base, view(U, :, m))
    end
    # The two Woodbury forms are equivalent. On a tiny grid at high
    # precision, factor the M by M form instead of a much larger P by P one.
    H = P <= M ? transpose(U) * (weights_half .* V) : V * transpose(weights_half .* U)
    for j in axes(H, 1)
        H[j, j] += one(T)
    end
    return grid(lu(H))
end

BabenkoGrid(N::Integer, L::Real; clustering::Real = 1.0, T::Type{<:AbstractFloat} = Float64) =
    BabenkoGrid(T, N, L; clustering = clustering)

# Expand even half-grid vector (length M = N÷2 + 1) to full periodic vector (length N).
function _expand_even(g::BabenkoGrid{T}, v::AbstractVector{T}) where {T}
    length(v) == g.M || throw(DimensionMismatch("Expected even vector of length $(g.M), got $(length(v))."))
    full = Vector{Complex{T}}(undef, g.N)
    @inbounds for j in 1:g.M
        full[j] = complex(v[j], zero(T))
    end
    @inbounds for j in 2:(g.M - 1)
        full[g.N + 2 - j] = complex(v[j], zero(T))
    end
    return full
end

# Expand odd half-grid vector (v[1] == 0, v[M] == 0) to full periodic vector (length N).
function _expand_odd(g::BabenkoGrid{T}, v::AbstractVector{T}) where {T}
    length(v) == g.M || throw(DimensionMismatch("Expected odd vector of length $(g.M), got $(length(v))."))
    full = Vector{Complex{T}}(undef, g.N)
    @inbounds full[1] = zero(Complex{T})
    @inbounds full[g.M] = zero(Complex{T})
    @inbounds for j in 2:(g.M - 1)
        full[j] = complex(v[j], zero(T))
        full[g.N + 2 - j] = complex(-v[j], zero(T))
    end
    return full
end

# Periodic trapezoidal quadrature for ∫_{-L}^{L} f(ξ) dξ for an even function on the half-grid.
function integrate_even(g::BabenkoGrid{T}, f::AbstractVector{T}) where {T}
    length(f) == g.M || throw(DimensionMismatch("Expected $(g.M) even samples."))
    A = WaterWaveBase.accumulator_precision(T)
    acc = zero(A)
    @inbounds for j in 1:g.M
        acc += A(g.weights_half[j]) * A(f[j])
    end
    return T(acc)
end

function inner_even(g::BabenkoGrid{T}, f::AbstractVector{T}, h::AbstractVector{T}) where {T}
    length(h) == g.M || throw(DimensionMismatch("Expected $(g.M) even samples."))
    length(f) == g.M || throw(DimensionMismatch("Expected $(g.M) even samples."))
    A = WaterWaveBase.accumulator_precision(T)
    acc = zero(A)
    @inbounds for j in 1:g.M
        acc += A(g.weights_half[j]) * A(f[j]) * A(h[j])
    end
    return T(acc)
end

# Derivative ∂_ξ f for an even vector f -> odd vector on 1:M.
function apply_D_even(g::BabenkoGrid{T}, f::AbstractVector{T}) where {T}
    f̂ = _fft_forward(g, _expand_even(g, f))
    if g.clustering == one(T)
        @inbounds for j in 1:g.N
            f̂[j] *= complex(zero(T), j == g.M ? zero(T) : g.k_full[j])
        end
        res_full = _fft_backward(g, f̂)
        out = Vector{T}(undef, g.M)
        out[1] = zero(T)
        out[g.M] = zero(T)
        @inbounds for j in 2:(g.M - 1)
            out[j] = real(res_full[j])
        end
        return out
    else
        @inbounds for j in 1:g.N
            f̂[j] *= g.deriv_u[j]
        end
        df_du = _fft_backward(g, f̂)
        out = Vector{T}(undef, g.M)
        out[1] = zero(T)
        out[g.M] = zero(T)
        @inbounds for j in 2:(g.M - 1)
            out[j] = real(df_du[j]) / g.xi_prime[j]
        end
        return out
    end
end

# Derivative ∂_ξ f for an odd vector f -> even vector on 1:M.
function apply_D_odd(g::BabenkoGrid{T}, f::AbstractVector{T}) where {T}
    f̂ = _fft_forward(g, _expand_odd(g, f))
    if g.clustering == one(T)
        @inbounds for j in 1:g.N
            f̂[j] *= complex(zero(T), j == g.M ? zero(T) : g.k_full[j])
        end
        res_full = _fft_backward(g, f̂)
        return T[real(res_full[j]) for j in 1:g.M]
    else
        @inbounds for j in 1:g.N
            f̂[j] *= g.deriv_u[j]
        end
        df_du = _fft_backward(g, f̂)
        return T[real(df_du[j]) / g.xi_prime[j] for j in 1:g.M]
    end
end

# Periodic Hilbert transform H_ξ[f] of an odd vector f -> even zero-ξ-mean vector on 1:M.
function apply_H_odd(g::BabenkoGrid{T}, f::AbstractVector{T}) where {T}
    f̂ = _fft_forward(g, _expand_odd(g, f))
    @inbounds for j in 1:g.N
        f̂[j] *= g.hilbert_u[j]
    end
    hu = _fft_backward(g, f̂)
    out = T[real(hu[j]) for j in 1:g.M]
    if g.clustering < one(T)
        # Enforce zero ξ-mean: ∫_{-L}^{L} H_ξ[f](ξ) dξ = 0 via exact conformal shift.
        mean_val = integrate_even(g, out) / (T(2) * g.L)
        out .-= mean_val
    end
    return out
end

# Periodic Hilbert transform H_ξ[f] of an even vector f -> odd vector on 1:M.
function apply_H_even(g::BabenkoGrid{T}, f::AbstractVector{T}) where {T}
    f̂ = _fft_forward(g, _expand_even(g, f))
    @inbounds for j in 1:g.N
        f̂[j] *= g.hilbert_u[j]
    end
    hu = _fft_backward(g, f̂)
    out = Vector{T}(undef, g.M)
    out[1] = zero(T)
    out[g.M] = zero(T)
    @inbounds for j in 2:(g.M - 1)
        out[j] = real(hu[j])
    end
    return out
end

# The unnormalised DCT-I squares to N times the identity, including at
# both ends. The even extension gives exactly the same transform for
# scalar types for which FFTW cannot create a real-to-real plan.
function _cosine_transform(g::BabenkoGrid{T}, v::AbstractVector{T}) where {T}
    length(v) == g.M || throw(DimensionMismatch("Expected $(g.M) even samples."))
    if isnothing(g.dct_plan)
        full = GenericFFT.fft(_expand_even(g, v))
        return real.(view(full, 1:g.M))
    end
    data = v isa StridedVector{T} && stride(v, 1) == 1 ? v : collect(v)
    return g.dct_plan * data
end

function _dct1_apply(g::BabenkoGrid{T}, v::AbstractVector{T}, mult::AbstractVector{T}) where {T}
    a = _cosine_transform(g, v)
    a .*= mult
    out = _cosine_transform(g, a)
    out ./= T(g.N)
    return out
end

# Solve (J⁻¹ |Dᵤ| + 1 wᵀ/(2L)) y = f. Subtracting the weighted mean makes
# J(f − α) have zero angular mean. Fix the missing constant by wᵀy = 2Lα.
function _deep_inverse(g::BabenkoGrid{T}, f::AbstractVector{T}) where {T}
    # Accumulate adjacent samples so opposite Nyquist signs cancel.
    α = integrate_even(g, f) / g.sum_w
    y = _dct1_apply(g, g.xi_prime .* (f .- α), g.inv_m)
    y .+= (2g.L * α - dot(g.weights_half, y)) / g.sum_w
    return y
end

"""
    apply_C(grid, f)

Apply the finite-depth Babenko operator to an even vector of `grid.M` samples.

The uniform symbol of [Dutykh and Clamond (2014)](@cite:Dutykh2013b) is
`k coth(k)` with mean symbol one.
On a clustered grid the discrete operator is `J⁻¹|Dᵤ| + 1 wᵀ/(2L) + U Uᵀ W`,
where `J = dξ/du`, `w = grid.weights_half`, `W = diag(w)` and `U` contains
scaled bed cosines. The weights already count both halves of the period.
The even multiplier retains the alternating cosine at Nyquist.

```jldoctest
julia> using Babenko

julia> g = BabenkoGrid(128, π);

julia> v = cos.(g.xi_half);

julia> maximum(abs, apply_C(g, v) .- coth(1.0) .* v) < 1e-12
true
```
"""
function apply_C(g::BabenkoGrid{T}, f::AbstractVector{T}) where {T}
    if isone(g.clustering)
        return _dct1_apply(g, f, view(g.C_sym, 1:g.M))
    end
    y = _dct1_apply(g, f, g.abs_m)
    y .= y ./ g.xi_prime .+ dot(g.weights_half, f) / (2g.L)
    coeffs = transpose(g.bed_U) * (g.weights_half .* f)
    return mul!(y, g.bed_U, coeffs, one(T), one(T))
end

"""
    apply_Cinv(grid, f)

Invert the discrete operator [`apply_C`](@ref) on even half-grid samples.
The uniform inverse uses `tanh(k)/k` with mean symbol one. On a clustered
grid, the inverse of the deep part plus the mean is corrected by a
prefactored system for the same finite-depth modes used in `apply_C`.
A successful round trip checks the discrete inverse only. It can coexist
with large quadrature errors on very sparse tails.

```jldoctest
julia> using Babenko

julia> g = BabenkoGrid(128, 12.0; clustering = 0.4);

julia> v = exp.(-g.xi_half .^ 2);

julia> maximum(abs, apply_Cinv(g, apply_C(g, v)) .- v) < 1e-12
true
```
"""
function apply_Cinv(g::BabenkoGrid{T}, f::AbstractVector{T}) where {T}
    if isone(g.clustering)
        return _dct1_apply(g, f, view(g.Cinv_sym, 1:g.M))
    end
    y = _deep_inverse(g, f)
    if length(g.bed_k) > g.M
        return g.bed_H \ y
    end
    coeffs = g.bed_H \ (transpose(g.bed_U) * (g.weights_half .* y))
    return mul!(y, g.bed_V, coeffs, -one(T), one(T))
end

"""
    reconstruct_x(grid, eta)

Return the dimensionless horizontal coordinate along the even half-grid.
The primitive of [Dutykh and Clamond (2014)](@cite:Dutykh2013b) satisfies
`x_s(0) = 0` and `dx_s/dξ = 1 + Cη`. On a clustered grid, integrate each
bed cosine in ξ and the deep part in the uniform angle. The Nyquist sine
vanishes at every node, so differentiating the sampled primitive alone
cannot recover a nonzero Nyquist cosine. Use `1 .+ apply_C(grid, eta)`
for the derivative at the nodes.

```jldoctest
julia> using Babenko

julia> g = BabenkoGrid(128, 20.0);

julia> x = reconstruct_x(g, fill(0.25, g.M));

julia> maximum(abs, x .- 1.25 .* g.xi_half) < 1e-12
true
```
"""
function reconstruct_x(g::BabenkoGrid{T}, eta::AbstractVector{T}) where {T}
    mean = integrate_even(g, eta) / (2g.L)
    if isone(g.clustering)
        coeffs = _fft_forward(g, _expand_even(g, eta))
        coeffs .*= g.I_sym
        osc = real.(view(_fft_backward(g, coeffs), 1:g.M))
    else
        osc = apply_H_even(g, eta)
        c = transpose(g.bed_cos) * (g.weights_half .* eta)
        c .*= g.bed_sigma ./ (g.L .* g.bed_k)
        mul!(osc, g.bed_sin, c, one(T), one(T))
    end
    osc[1] = osc[end] = zero(T)
    return (one(T) + mean) .* g.xi_half .+ osc
end

# For a positive horizontal tangent, rationalize the small difference.
@inline _capillary_S(X, Y, R) = X > zero(X) ? Y^2 / (R * (R + X)) : one(X) - X / R

"""
    babenko_residual(grid, eta, Fr2; bond = 0)

Return the dimensionless Babenko residual on the even half-grid.

Both `eta` and the output contain `M = grid.N ÷ 2 + 1` samples. The arguments
`Fr2` and `bond` give the squared Froude number and nonnegative Bond number.
The two residual formulas use `R = √((1 + Cη)² + η_ξ²)` as in
[Clamond and Dutykh (2013)](@cite:Clamond2013) and
[Dutykh et al. (2016)](@cite:Dutykh2016a).

```text
Bo = 0:  B(η, Fr²) = Fr² Cη − η − ½ C(η²) − η Cη
Bo > 0:  B(η, Fr², Bo) = C(Fr² η − ½ η² + Bo (1 − (1 + Cη)/R)) − η (1 + Cη) + Bo ∂_ξ(η_ξ / R)
```

```jldoctest
julia> using Babenko

julia> w = solitary_wave(froude = 1.1, N = 256, L = 40.0);

julia> r = babenko_residual(w.grid, w.eta_half, w.froude^2);

julia> maximum(abs, r) < 1e-10
true
```
"""
function babenko_residual(
    g::BabenkoGrid{T},
    eta::AbstractVector{T},
    Fr2::T;
    bond::T = zero(T),
) where {T<:AbstractFloat}
    Ceta = apply_C(g, eta)
    if iszero(bond)
        if !isone(g.clustering)
            # Center the square at the crest. This combines two large
            # terms into (Fr² − 2a) Cη there and avoids differentiating
            # the roundoff in η² where ξ′ is smallest. Retain C1 exactly
            # for this quadrature, even on underresolved mapped grids.
            a = eta[1]
            centered = apply_C(g, (eta .- a) .^ 2)
            return (Fr2 .- a .- eta) .* Ceta .- eta .+
                   (a^2 .* g.C_one .- centered) ./ 2
        end
        Ceta2 = apply_C(g, eta .* eta)
        return Fr2 .* Ceta .- eta .- T(0.5) .* Ceta2 .- eta .* Ceta
    end
    eta_xi = apply_D_even(g, eta)
    A = one(T) .+ Ceta
    R = hypot.(A, eta_xi)
    inner_arg = Fr2 .* eta .- T(0.5) .* (eta .* eta) .+ bond .* _capillary_S.(A, eta_xi, R)
    return apply_C(g, inner_arg) .- eta .* A .+ bond .* apply_D_odd(g, eta_xi ./ R)
end

"""
    babenko_jvp(grid, eta, Fr2, v; bond = 0)

Apply the analytical derivative of the Babenko residual to a perturbation `v`.

The vectors `eta`, `v` and the result have `grid.M` even half-grid samples.
The operator is self-adjoint for the quadrature inner product
`sum(grid.weights_half .* v .* w)`. Clustered grids add bed-mode contractions
to the FFT work, with cost proportional to `grid.M * length(grid.bed_k)`.

```jldoctest
julia> using Babenko

julia> g = BabenkoGrid(128, 20.0);

julia> y = babenko_jvp(g, zeros(g.M), 1.25, ones(g.M));

julia> maximum(abs, y .- 0.25) < 1e-12
true
```
"""
function babenko_jvp(
    g::BabenkoGrid{T},
    eta::AbstractVector{T},
    Fr2::T,
    v::AbstractVector{T};
    bond::T = zero(T),
    Ceta::Union{Nothing, AbstractVector{T}} = nothing,
    eta_xi::Union{Nothing, AbstractVector{T}} = nothing,
) where {T<:AbstractFloat}
    Ce = isnothing(Ceta) ? apply_C(g, eta) : Ceta
    Cv = apply_C(g, v)
    if iszero(bond)
        return Fr2 .* Cv .- (one(T) .+ Ce) .* v .- apply_C(g, eta .* v) .- eta .* Cv
    end
    ex = isnothing(eta_xi) ? apply_D_even(g, eta) : eta_xi
    vx = apply_D_even(g, v)
    A = one(T) .+ Ce
    R = hypot.(A, ex)
    invR3 = inv.(R .^ 3)
    # Orthogonal tangent projection: δ(A/R) = (ex² Cv − A ex vx) / R³,
    # δ(ex/R) = (−A ex Cv + A² vx) / R³.
    d_one_minus_A_over_R = -(ex .^ 2 .* Cv .- A .* ex .* vx) .* invR3
    d_ex_over_R = (-A .* ex .* Cv .+ A .^ 2 .* vx) .* invR3
    return apply_C(g, (Fr2 .- eta) .* v .+ bond .* d_one_minus_A_over_R) .-
           A .* v .- eta .* Cv .+ bond .* apply_D_odd(g, d_ex_over_R)
end

"""
    babenko_jacobian(grid, eta, Fr2; bond = 0)

Assemble the exact `M × M` analytical Jacobian matrix `∂B / ∂η` on the even
half-grid `grid` (used by direct Newton and `WaveContinuation.BEMBordered`).

```jldoctest
julia> using Babenko

julia> g = BabenkoGrid(128, 12.0);

julia> eta = 0.2 .* exp.(-g.xi_half .^ 2);

julia> v = cos.(g.u_half);

julia> J = babenko_jacobian(g, eta, 1.3; bond = 0.2);

julia> maximum(abs, J * v .- babenko_jvp(g, eta, 1.3, v; bond = 0.2)) < 1e-12
true
```
"""
function babenko_jacobian(
    g::BabenkoGrid{T},
    eta::AbstractVector{T},
    Fr2::T;
    bond::T = zero(T),
) where {T<:AbstractFloat}
    M = g.M
    Ceta = apply_C(g, eta)
    eta_xi = iszero(bond) ? nothing : apply_D_even(g, eta)
    J = Matrix{T}(undef, M, M)
    e = zeros(T, M)
    @inbounds for j in 1:M
        e[j] = one(T)
        col = babenko_jvp(g, eta, Fr2, e; bond = bond, Ceta = Ceta, eta_xi = eta_xi)
        J[:, j] .= col
        e[j] = zero(T)
    end
    return J
end

# Preconditioned linear action for matrix-free Krylov solves of D_η B[v] = rhs.
# Uniform grids use the regularized linear symbol. On a clustered grid
# separate the local gravity scaling from an approximate Fourier inverse.
function babenko_precondition(
    g::BabenkoGrid{T},
    eta::AbstractVector{T},
    Fr2::T,
    r::AbstractVector{T};
    bond::T = zero(T),
) where {T<:AbstractFloat}
    if g.clustering == one(T)
        # The odd derivative vanishes at Nyquist, so omit its capillary term there.
        f̂ = _fft_forward(g, _expand_even(g, r))
        @inbounds for j in 1:g.N
            k = g.k_full[j]
            denom = Fr2 * g.C_sym[j] - one(T) - (j == g.M ? zero(T) : bond * k^2)
            # Guard near linear resonance zeros for generalized solitary waves.
            if abs(denom) < T(0.1)
                denom = copysign(T(0.1), iszero(denom) ? one(T) : denom)
            end
            f̂[j] /= denom
        end
        out = _fft_backward(g, f̂)
        return T[real(out[j]) for j in 1:g.M]
    else
        # Scale by ξ′(u)/max(Fr² − 2η, 0.05), then divide each angular mode
        # by 1 + k_eff + Bo k_eff² with k_eff = π|m|/L.
        scaled = Vector{T}(undef, g.M)
        @inbounds for j in 1:g.M
            denom = max(Fr2 - T(2) * eta[j], T(0.05))
            scaled[j] = r[j] * g.xi_prime[j] / denom
        end
        f̂ = _fft_forward(g, _expand_even(g, scaled))
        @inbounds for j in 1:g.N
            m = g.abs_m[min(j, g.N + 2 - j)]
            k_eff = m * T(pi) / g.L
            f̂[j] /= (k_eff + one(T) + bond * k_eff^2)
        end
        out = _fft_backward(g, f̂)
        return T[real(out[j]) for j in 1:g.M]
    end
end

"""
    regrid_even(old_grid, eta_old, new_grid)

Interpolate an even elevation profile between two conformal half-grids.

Supply `old_grid.M` dimensionless samples in `eta_old`. Both grids and the
profile must share the same floating-point type. The result has `new_grid.M`
samples. Interpolation evaluates the old angular cosine series and continues
the endpoint value outside the original interval. Verify that this value
is negligible before extending a localized solitary wave.

```jldoctest
julia> using Babenko

julia> g = BabenkoGrid(128, π);

julia> h = BabenkoGrid(256, π; clustering = 0.4);

julia> v = regrid_even(g, cos.(g.xi_half), h);

julia> maximum(abs, v .- cos.(h.xi_half)) < 1e-12
true
```
"""
function regrid_even(
    g_old::BabenkoGrid{T},
    eta_old::AbstractVector{T},
    g_new::BabenkoGrid{T},
) where {T<:AbstractFloat}
    length(eta_old) == g_old.M || throw(DimensionMismatch("Expected $(g_old.M) even samples."))
    if g_old.N == g_new.N && g_old.L == g_new.L && g_old.clustering == g_new.clustering
        return collect(eta_old)
    end
    a = _cosine_transform(g_old, eta_old)
    a .*= T(2) / g_old.N
    a[1] /= 2
    a[end] /= 2
    out = Vector{T}(undef, g_new.M)
    out[1] = eta_old[1]
    @inbounds for j in 2:g_new.M
        ξ = g_new.xi_half[j]
        if ξ >= g_old.L
            out[j] = eta_old[end]
            continue
        end
        θ = T(pi) * ξ / (2g_old.L)
        s, c = sincos(θ)
        u = 2atan(s, g_old.clustering * c)
        z = 2cos(u)
        b, d = zero(T), zero(T)
        for m in g_old.M:-1:2
            b, d = muladd(z, b, a[m] - d), b
        end
        out[j] = muladd(z / 2, b, a[1] - d)
    end
    return out
end
