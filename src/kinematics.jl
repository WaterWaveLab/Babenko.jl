# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Exact subsurface kinematics (velocity, acceleration, dynamic/total pressure,
# complex potential, and streamfunction), exact moving-frame streamlines,
# Lagrangian particle trajectories, and closed-form Stokes drift.
#
# Primary engine: exact overflow-free holomorphic conformal strip extension
# z(α + iβ) for −d ⩽ β ⩽ 0 with quadratic Newton inversion (exact to full
# machine precision all the way to the free surface β → 0⁻ and bed β = −d,
# using an exact Möbius-disk deep-water plus low-mode bed-reflection split
# on clustered grids so zero aliasing occurs even at q = 0.004).
# Secondary engine: Schwarz-reflected Cauchy boundary integral (Dutykh & Clamond
# 2014, pp. 89–90, Eq. (2.9) and following formulas) with Gaussian-windowed
# barycentric stabilization for velocity, acceleration, and complex potential.

struct _UniformStripCache{T<:AbstractFloat}
    a0::T
    a::Vector{T}
    ks::Vector{T}
end

struct _MobiusStripCache{T<:AbstractFloat}
    c0::T
    c::Vector{T}
    a0_mob::T
    eta0::T
    ks::Vector{T}
    etam::Vector{T}
    L::T
end

# Evaluate F_disk(W) = c0 + ∑_{m=1}^n c[m] W^m together with F'(W) and F''(W)
# in a single O(n) Horner sweep.
@inline function _eval_disk_poly(c0::Acc, c::AbstractVector, W::Complex{Acc}) where {Acc<:AbstractFloat}
    val = zero(Complex{Acc})
    d1 = zero(Complex{Acc})
    d2 = zero(Complex{Acc})
    @inbounds for m in length(c):-1:1
        cm = Acc(c[m])
        d2 = d2 * W + Acc(2) * d1
        d1 = d1 * W + val
        val = val * W + cm
    end
    F0 = c0 + W * val
    F1 = W * d1 + val
    F2 = W * d2 + Acc(2) * d1
    return F0, F1, F2
end

# Build the exact holomorphic strip cache for either a uniform (q = 1) or
# Möbius-clustered (q < 1) solitary wave.
function _build_strip_cache(wave::SolitaryWave{T}) where {T<:AbstractFloat}
    g = wave.grid
    piT = T(pi)
    if g.clustering == one(T)
        f̂ = _fft_forward(g, _expand_even(g, wave.eta_half))
        N = g.N
        M = g.M
        a0 = real(f̂[1]) / T(N)
        a = Vector{T}(undef, M - 1)
        ks = Vector{T}(undef, M - 1)
        @inbounds for m in 1:(M - 2)
            a[m] = T(2) * real(f̂[m + 1]) / T(N)
            ks[m] = T(m) * piT / g.L
        end
        a[M - 1] = real(f̂[M]) / T(N)
        ks[M - 1] = T(M - 1) * piT / g.L
        # Trim negligible trailing modes below eps(T)/4 to accelerate bulk queries.
        thresh = eps(T) / T(4) * max(one(T), maximum(abs, a))
        last_sig = findlast(v -> abs(v) > thresh, a)
        m_keep = isnothing(last_sig) ? 0 : last_sig
        return _UniformStripCache{T}(a0, a[1:m_keep], ks[1:m_keep])
    else
        # Exact Möbius-disk deep-water + smooth bed-reflection split:
        #   Z_θ(ζ) = exp(-i π ζ / L),  W(ζ) = (Z_θ - a0_mob) / (1 - a0_mob Z_θ)
        # maps the strip −1 ⩽ β ⩽ 0 inside |W| ⩽ 1 with exact boundary trace W(α) = exp(-i u(α)).
        f̂ = _fft_forward(g, _expand_even(g, wave.eta_half))
        N = g.N
        n = g.M - 1
        c0 = real(f̂[1]) / T(N)
        c = Vector{T}(undef, n)
        @inbounds for m in 1:(n - 1)
            c[m] = T(2) * real(f̂[m + 1]) / T(N)
        end
        c[n] = real(f̂[n + 1]) / T(N)
        q = g.clustering
        a0_mob = (one(T) - q) / (one(T) + q)
        Acc = WaterWaveBase.accumulator_precision(T)
        F_center, _, _ = _eval_disk_poly(Acc(c0), c, complex(-Acc(a0_mob), zero(Acc)))
        eta0 = T(real(F_center))

        # Smooth bed-reflection remainder decays as exp(-k) even on the bed β = -1,
        # so K_bulk = ceil(-log(eps(T)) + 6) achieves full machine precision everywhere in [-1, 0].
        K_bulk = ceil(Int, -Float64(log(eps(T))) + 6.0)
        P_bulk = max(length(g.bed_k), ceil(Int, K_bulk * Float64(g.L) / pi))
        ks = Vector{T}(undef, P_bulk)
        etam = Vector{T}(undef, P_bulk)
        wf = g.weights_half .* wave.eta_half
        invL = inv(Acc(g.L))
        @inbounds for m in 1:P_bulk
            km = T(m) * piT / g.L
            ks[m] = km
            kmA = Acc(km)
            s = zero(Acc)
            for j in 1:g.M
                s += Acc(wf[j]) * cos(kmA * Acc(g.xi_half[j]))
            end
            etam[m] = T(s * invL)
        end
        return _MobiusStripCache{T}(c0, c, a0_mob, eta0, ks, etam, g.L)
    end
end

@inline function _eval_strip_map(cache::_UniformStripCache{T}, α::T, β::T) where {T<:AbstractFloat}
    Acc = WaterWaveBase.accumulator_precision(T)
    oneA = one(Acc)
    twoA = Acc(2)
    αA = Acc(α)
    βA = Acc(β)
    a0A = Acc(cache.a0)

    x = (oneA + a0A) * αA
    y = (oneA + a0A) * (βA + oneA) - oneA
    xα = oneA + a0A
    yα = zero(Acc)
    xαα = zero(Acc)
    yαα = zero(Acc)

    a = cache.a
    ks = cache.ks
    @inbounds for m in eachindex(a, ks)
        am = Acc(a[m])
        iszero(am) && continue
        k = Acc(ks[m])
        e1 = exp(k * βA)              # β <= 0 => <= 1
        e2 = exp(-k * (βA + twoA))    # β >= -1 => <= exp(-k)
        denom = -expm1(-twoA * k)     # cancellation-free 1 - exp(-2k)
        sh = (e1 - e2) / denom        # sinh(k(β+1)) / sinh(k)
        ch = (e1 + e2) / denom        # cosh(k(β+1)) / sinh(k)

        sa, ca = sincos(k * αA)
        k_am = k * am
        k2_am = k * k_am

        x += am * ch * sa
        y += am * sh * ca
        xα += k_am * ch * ca
        yα -= k_am * sh * sa
        xαα -= k2_am * ch * sa
        yαα -= k2_am * sh * ca
    end
    return (;
        z = complex(T(x), T(y)),
        dz = complex(T(xα), T(yα)),
        d2z = complex(T(xαα), T(yαα)),
    )
end

@inline function _eval_strip_map(cache::_MobiusStripCache{T}, α::T, β::T) where {T<:AbstractFloat}
    Acc = WaterWaveBase.accumulator_precision(T)
    oneA = one(Acc)
    twoA = Acc(2)
    αA = Acc(α)
    βA = Acc(β)
    cpi = Acc(pi) / Acc(cache.L)
    a0m = Acc(cache.a0_mob)
    eta0A = Acc(cache.eta0)

    # Deep-water disk holomorphic part via inverse Möbius map W = (Z - a0_mob) / (1 - a0_mob Z).
    Z = exp(complex(cpi * βA, -cpi * αA))
    dZ = complex(zero(Acc), -cpi) * Z
    d2Z = -(cpi^2) * Z
    denom = oneA - a0m * Z
    inv_d = inv(denom)
    om_a2 = oneA - a0m^2
    W = (Z - a0m) * inv_d
    dWdZ = om_a2 * (inv_d^2)
    d2WdZ2 = twoA * a0m * om_a2 * (inv_d^3)
    dW = dWdZ * dZ
    d2W = d2WdZ2 * (dZ^2) + dWdZ * d2Z

    F0, F1, F2 = _eval_disk_poly(Acc(cache.c0), cache.c, W)
    imA = complex(zero(Acc), oneA)
    zeta = complex(αA, βA)
    z = zeta + eta0A * (zeta + imA) + imA * (F0 - eta0A)
    dz = complex(oneA + eta0A, zero(Acc)) + imA * F1 * dW
    d2z = imA * (F2 * (dW^2) + F1 * d2W)

    # Smooth bed-reflection remainder: decays as exp(-k(2+β)) <= exp(-k) across [-1, 0].
    ks = cache.ks
    etam = cache.etam
    @inbounds for m in eachindex(ks, etam)
        am = Acc(etam[m])
        iszero(am) && continue
        k = Acc(ks[m])
        bm = am / (-expm1(-twoA * k))
        sa, ca = sincos(k * αA)
        e1 = exp(-k * (twoA - βA))
        e2 = exp(-k * (twoA + βA))
        T1 = complex(e1 * ca, -e1 * sa)
        T2 = complex(e2 * ca, e2 * sa)
        z += imA * bm * (T1 - T2)
        dz += k * bm * (T1 + T2)
        d2z += -imA * (k^2) * bm * (T1 - T2)
    end
    return (;
        z = complex(T(real(z)), T(imag(z))),
        dz = complex(T(real(dz)), T(imag(dz))),
        d2z = complex(T(real(d2z)), T(imag(d2z))),
    )
end

"""
    conformal_map(wave::SolitaryWave, α, β)

Evaluate the dimensionless holomorphic conformal mapping `z(ζ) = x(α, β) + i y(α, β)`
and its first two derivatives `z'(ζ)` and `z''(ζ)` at `ζ = α + i β` in the
strip `−1 ⩽ β ⩽ 0` (in units of still-water depth `d`), using overflow-free
exponential ratios `(exp(k β) ± exp(−k(β + 2))) / (1 − exp(−2 k))` on uniform
grids and an exact Möbius-disk plus smooth bed-reflection split on clustered
grids.

Throws `DomainError` when `α` or `β` is non-finite or when `β` lies outside
`[-1, 0]`. Returns `(; z, dz, d2z)` in dimensionless depth units.

```jldoctest
julia> using Babenko

julia> w = solve_petviashvili(1.1; N = 512);

julia> crest = conformal_map(w, 0.0, 0.0);

julia> round(imag(crest.z); digits = 6)
0.212764
```
"""
function conformal_map(wave::SolitaryWave{T}, α::Real, β::Real) where {T<:AbstractFloat}
    αT = T(α)
    βT = T(β)
    isfinite(αT) && isfinite(βT) ||
        throw(DomainError((α, β), "Conformal coordinates (α, β) must be finite."))
    slack = T(16) * eps(T)
    (-one(T) - slack <= βT <= slack) ||
        throw(DomainError(β, "Conformal depth coordinate β = $β lies outside the fluid strip [-1, 0]."))
    β_clamped = clamp(βT, -one(T), zero(T))
    cache = _build_strip_cache(wave)
    return _eval_strip_map(cache, αT, β_clamped)
end

# Compute the exact dimensionless free-surface map point at horizontal physical coordinate X_dim
# by safeguarded Newton-bisection on real(z(α, 0)) = X_dim (valid on both uniform and clustered grids).
function _surface_at_x(
    wave::SolitaryWave{T},
    cache,
    X_dim::T,
) where {T<:AbstractFloat}
    g = wave.grid
    xs = wave.xs_half
    X_end = xs[end]
    # Map X_dim periodically into [-X_end, X_end] only to locate the cell, keeping the period shift.
    period = T(2) * X_end
    n_per = floor((X_dim + X_end) / period)
    X_local = X_dim - n_per * period
    sgn = X_local < zero(T) ? -one(T) : one(T)
    ax = abs(X_local)

    idx = clamp(searchsortedlast(xs, ax), 1, g.M - 1)
    lo = g.xi_half[idx]
    hi = g.xi_half[idx + 1]
    frac = iszero(xs[idx + 1] - xs[idx]) ? T(0.5) : (ax - xs[idx]) / (xs[idx + 1] - xs[idx])
    α = lo + frac * (hi - lo)
    tol = T(32) * eps(T) * max(one(T), ax)
    m = _eval_strip_map(cache, α, zero(T))
    for _ in 1:50
        err = real(m.z) - ax
        abs(err) <= tol && break
        if err < zero(T)
            lo = α
        else
            hi = α
        end
        dx = real(m.dz)
        α_try = dx > zero(T) ? α - err / dx : T(0.5) * (lo + hi)
        α = (lo < α_try < hi) ? α_try : T(0.5) * (lo + hi)
        m = _eval_strip_map(cache, α, zero(T))
        abs(hi - lo) <= tol && break
    end
    α_full = sgn * α + n_per * (T(2) * g.L)
    m_full = _eval_strip_map(cache, α_full, zero(T))
    return α_full, imag(m_full.z), m_full
end

# Invert z(α + iβ) = X_dim + i Y_dim for ζ = α + iβ in the strip −1 ⩽ β ⩽ 0.
# Expects X_dim and Y_dim to be finite and already validated against the bed and free surface.
function _invert_conformal(
    wave::SolitaryWave{T},
    cache,
    X_dim::T,
    Y_dim::T,
    α_surf::T,
    η_surf::T,
    m_surf,
) where {T<:AbstractFloat}
    tol_bound = T(64) * eps(T) * max(one(T), abs(η_surf))
    if abs(Y_dim - η_surf) <= tol_bound
        return α_surf, zero(T), m_surf
    end
    on_bed = abs(Y_dim + one(T)) <= tol_bound

    α = α_surf
    β = on_bed ? -one(T) : clamp((Y_dim - η_surf) / max(one(T) + η_surf, T(0.05)), -one(T), zero(T))
    Z_target = complex(X_dim, Y_dim)
    tol = T(32) * eps(T)
    scale = max(one(T), abs(Z_target))
    for _ in 1:60
        m = _eval_strip_map(cache, α, β)
        diff = m.z - Z_target
        abs(diff) <= tol * scale && return α, β, m
        step = diff / m.dz
        λ = one(T)
        accepted = false
        for _ in 1:12
            α_try = α - λ * real(step)
            β_try = on_bed ? -one(T) : β - λ * imag(step)
            if -one(T) - T(1e-3) <= β_try <= T(1e-3)
                β_try = clamp(β_try, -one(T), zero(T))
                m_try = _eval_strip_map(cache, α_try, β_try)
                if abs(m_try.z - Z_target) < abs(diff) || λ < T(1e-2)
                    α, β = α_try, β_try
                    accepted = true
                    break
                end
            end
            λ *= T(0.5)
        end
        accepted || break
    end
    m_fin = _eval_strip_map(cache, α, β)
    res_inv = abs(m_fin.z - Z_target)
    if res_inv > max(T(1e-8), T(256) * tol) * scale
        throw(BabenkoConvergenceError(
            "Conformal map inversion failed to converge at (x, z) = ($(X_dim * wave.depth), $(Y_dim * wave.depth)).",
            60, res_inv))
    end
    return α, β, m_fin
end

# Evaluate bulk complex fields (W, dW, F) by the Schwarz-reflected Cauchy boundary integral
# of Dutykh & Clamond (2014), pp. 89–90, Eq. (2.9) and following formulas, with optional
# Gaussian-windowed barycentric stabilization for W(Z), W_Z(Z), and F(Z).
function _cauchy_bulk_point(
    wave::SolitaryWave{T},
    Z_dim::Complex{T},
    Q_dim::T,
    A_xi::AbstractVector{T},
    eta_xixi::AbstractVector{T};
    barycentric::Bool = false,
) where {T<:AbstractFloat}
    g = wave.grid
    Acc = WaterWaveBase.accumulator_precision(T)
    QA = Acc(Q_dim)
    Z = complex(Acc(real(Z_dim)), Acc(imag(Z_dim)))
    two_i = complex(zero(Acc), Acc(2))
    one_i = complex(zero(Acc), one(Acc))

    sum_W = zero(Complex{Acc})
    sum_dW = zero(Complex{Acc})
    sum_F = zero(Complex{Acc})
    sum_Wb = zero(Complex{Acc})
    sum_dWb = zero(Complex{Acc})
    sum_Fb = zero(Complex{Acc})
    sum_1b = zero(Complex{Acc})
    xs_end = Acc(wave.xs_half[end])
    # Entire Gaussian window ψ(z) = exp(-γ z²) decays below eps(Acc) at ±xs_end,
    # suppressing truncated-strip end-cap errors while cancelling near-surface poles.
    γ_win = Acc(42) / (xs_end^2)

    @inbounds for j in 1:g.M
        w_j = Acc(g.weights_half[j])
        xi = Acc(g.xi_half[j])
        xs = Acc(wave.xs_half[j])
        η = Acc(wave.eta_half[j])
        Cη = Acc(wave.Ceta_half[j])
        ηξ = Acc(wave.eta_xi_half[j])
        Axi = Acc(A_xi[j])
        exx = Acc(eta_xixi[j])

        if j == 1
            zs = complex(xs, η)
            zs_img = conj(zs) - two_i
            dzm1 = complex(Cη, ηξ)
            dzs = one(Acc) + dzm1
            dz = zs - Z
            dz_img = zs_img - Z
            if barycentric
                d2zs = complex(Axi, exx)
                Wd = QA * dzm1
                dWd = QA * d2zs / (dzs^2)
                Fd = QA * (zs - xi) * dzs
                ψ_top = exp(-γ_win * zs^2)
                ψ_bot = exp(-γ_win * zs_img^2)
                sum_Wb += w_j * (ψ_top * Wd / dz - ψ_bot * conj(Wd) / dz_img)
                sum_dWb += w_j * (ψ_top * dWd / dz - ψ_bot * conj(dWd) / dz_img)
                sum_Fb += w_j * (ψ_top * Fd / dz - ψ_bot * conj(Fd) / dz_img)
                sum_1b += w_j * (ψ_top * dzs / dz - ψ_bot * conj(dzs) / dz_img)
            else
                sum_W += w_j * (dzm1 / dz - conj(dzm1) / dz_img)
                sum_dW += w_j * (dzm1 / dz^2 - conj(dzm1) / dz_img^2)
                sum_F += w_j * (dzm1 * log((zs + one_i) / dz) -
                                conj(dzm1 * log((zs + one_i) / (zs + two_i - conj(Z)))))
            end
        else
            wt = w_j / Acc(2)
            # +ξ branch
            zs_p = complex(xs, η)
            zs_pi = conj(zs_p) - two_i
            dzm1_p = complex(Cη, ηξ)
            dzs_p = one(Acc) + dzm1_p
            dz_p = zs_p - Z
            dz_pi = zs_pi - Z
            # -ξ branch (even η, Cη, η_ξξ; odd x_s, η_ξ, A_ξ)
            zs_m = complex(-xs, η)
            zs_mi = conj(zs_m) - two_i
            dzm1_m = complex(Cη, -ηξ)
            dzs_m = one(Acc) + dzm1_m
            dz_m = zs_m - Z
            dz_mi = zs_mi - Z
            if barycentric
                d2zs_p = complex(Axi, exx)
                d2zs_m = complex(-Axi, exx)
                Wd_p = QA * dzm1_p
                Wd_m = QA * dzm1_m
                dWd_p = QA * d2zs_p / (dzs_p^2)
                dWd_m = QA * d2zs_m / (dzs_m^2)
                Fd_p = QA * (zs_p - xi) * dzs_p
                Fd_m = QA * (zs_m + xi) * dzs_m
                ψ_tp = exp(-γ_win * zs_p^2)
                ψ_bp = exp(-γ_win * zs_pi^2)
                ψ_tm = exp(-γ_win * zs_m^2)
                ψ_bm = exp(-γ_win * zs_mi^2)
                sum_Wb += wt * (ψ_tp * Wd_p / dz_p - ψ_bp * conj(Wd_p) / dz_pi +
                                ψ_tm * Wd_m / dz_m - ψ_bm * conj(Wd_m) / dz_mi)
                sum_dWb += wt * (ψ_tp * dWd_p / dz_p - ψ_bp * conj(dWd_p) / dz_pi +
                                 ψ_tm * dWd_m / dz_m - ψ_bm * conj(dWd_m) / dz_mi)
                sum_Fb += wt * (ψ_tp * Fd_p / dz_p - ψ_bp * conj(Fd_p) / dz_pi +
                                ψ_tm * Fd_m / dz_m - ψ_bm * conj(Fd_m) / dz_mi)
                sum_1b += wt * (ψ_tp * dzs_p / dz_p - ψ_bp * conj(dzs_p) / dz_pi +
                                ψ_tm * dzs_m / dz_m - ψ_bm * conj(dzs_m) / dz_mi)
            else
                sum_W += wt * (dzm1_p / dz_p - conj(dzm1_p) / dz_pi +
                               dzm1_m / dz_m - conj(dzm1_m) / dz_mi)
                sum_dW += wt * (dzm1_p / dz_p^2 - conj(dzm1_p) / dz_pi^2 +
                                dzm1_m / dz_m^2 - conj(dzm1_m) / dz_mi^2)
                sum_F += wt * (dzm1_p * log((zs_p + one_i) / dz_p) -
                               conj(dzm1_p * log((zs_p + one_i) / (zs_p + two_i - conj(Z)))) +
                               dzm1_m * log((zs_m + one_i) / dz_m) -
                               conj(dzm1_m * log((zs_m + one_i) / (zs_m + two_i - conj(Z)))))
            end
        end
    end

    if barycentric && abs(sum_1b) > Acc(1e-12)
        W = sum_Wb / sum_1b
        dW = sum_dWb / sum_1b
        F = sum_Fb / sum_1b
    elseif barycentric
        # Rare fallback if Z lies far in the Gaussian tail where |ψ(Z)| < 1e-12.
        return _cauchy_bulk_point(wave, Z_dim, Q_dim, A_xi, eta_xixi; barycentric = false)
    else
        pref = complex(zero(Acc), QA / (Acc(2) * Acc(pi)))
        W = pref * sum_W
        dW = pref * sum_dW
        F = pref * sum_F
    end
    W_T = complex(T(real(W)), T(imag(W)))
    dW_T = complex(T(real(dW)), T(imag(dW)))
    F_T = complex(T(real(F)), T(imag(F)))
    return (; W = W_T, dW = dW_T, F = F_T)
end

"""
    bulk_fields(wave::SolitaryWave, points; method = :conformal)

Evaluate interior and boundary kinematics of `wave` at each physical point
`(x, z)` in `points` (with `−d ⩽ z ⩽ η(x)`, `z` positive upwards, in the wave's
physical units).

Returns a vector of named tuples with fields `velocity = (u, w)` (m/s),
`acceleration = (ax, az)` (m/s²), `pressure` (dynamic pressure excess over
hydrostatic pressure, Pa), `total_pressure` (gauge pressure `p_dyn − ρ g z`,
Pa), `potential` (velocity potential `φ`, m²/s), and `streamfunction`
(lab-frame streamfunction `ψ`, m²/s). For periodic-tail generalized solitary
waves, velocity and pressure use the exact strip flux invariant
`Q² = (Fr² − 2 η/d + 2 Bo K) R²` so the dynamic surface condition holds to
spectral precision.

All three methods validate finite coordinates and throw `DomainError` when
`z < −d` or `z > η(x)`. Choose `method = :conformal` (default, recommended for
clustered grids and boundary points), `method = :cauchy` (plain
Schwarz-reflected Cauchy integral of
[Dutykh and Clamond (2014)](@cite:Dutykh2013b), pp. 89–90, Eq. (2.9), suitable
for strict interior queries away from surface nodes), or
`method = :cauchy_barycentric` (Gaussian-windowed barycentric stabilization of
velocity, acceleration, and complex potential near the free surface).

```jldoctest
julia> using Babenko

julia> w = solve_petviashvili(1.1; N = 512);

julia> bed = only(bulk_fields(w, [(1.0, -1.0)]));

julia> abs(bed.velocity[2]) < 1e-12 && bed.total_pressure ≈ bed.pressure + 1
true
```
"""
function bulk_fields(
    wave::SolitaryWave{T},
    points;
    method::Symbol = :conformal,
) where {T<:AbstractFloat}
    method in (:conformal, :cauchy, :cauchy_barycentric) ||
        throw(ArgumentError("Got method = :$method. Choose :conformal, :cauchy, or :cauchy_barycentric."))
    d = wave.depth
    grav = wave.gravity
    ρ = wave.density
    Fr = wave.froude
    Q_dim = _wave_flux_froude(wave)
    F2 = Fr^2
    Q2 = Q_dim^2
    u_scale = sqrt(grav * d)
    p_scale = ρ * grav * d
    phi_scale = d * u_scale

    cache = _build_strip_cache(wave)
    # Precompute surface second derivatives once when barycentric Cauchy is selected.
    A_xi = T[]
    eta_xixi = T[]
    if method === :cauchy_barycentric
        g = wave.grid
        A_s = one(T) .+ wave.Ceta_half
        A_xi = apply_D_even(g, A_s)
        eta_xixi = apply_D_odd(g, wave.eta_xi_half)
    end

    pts = collect(points)
    out = Vector{@NamedTuple{
        velocity::Tuple{T, T},
        acceleration::Tuple{T, T},
        pressure::T,
        total_pressure::T,
        potential::T,
        streamfunction::T,
    }}(undef, length(pts))

    for (idx, pt) in enumerate(pts)
        length(pt) == 2 || throw(ArgumentError("Each query point must be a 2-tuple (x, z), got $pt."))
        x_in, z_in = pt[1], pt[2]
        isfinite(x_in) && isfinite(z_in) ||
            throw(DomainError((x_in, z_in), "Query point coordinates must be finite."))
        X_dim = T(x_in) / d
        Y_dim = T(z_in) / d

        # Unified bed and exact native free-surface domain validation for all three methods.
        tol_bed = T(64) * eps(T)
        Y_dim >= -one(T) - tol_bed ||
            throw(DomainError(z_in, "Query vertical coordinate z = $z_in lies below the flat bed z = -$d."))
        α_surf, η_surf, m_surf = _surface_at_x(wave, cache, X_dim)
        tol_surf = T(64) * eps(T) * max(one(T), abs(η_surf))
        Y_dim <= η_surf + tol_surf ||
            throw(DomainError((x_in, z_in),
                              "Query point lies above the free surface η(x) = $(η_surf * d)."))

        on_surface = abs(Y_dim - η_surf) <= tol_surf
        if method === :conformal || on_surface
            α, β, m = on_surface ? (α_surf, zero(T), m_surf) :
                      _invert_conformal(wave, cache, X_dim, Y_dim, α_surf, η_surf, m_surf)
            inv_dz = inv(m.dz)
            W = Q_dim * (one(T) - inv_dz)
            dW = Q_dim * m.d2z * inv_dz^3
            F = Q_dim * (m.z - complex(α, β))
        else
            c_res = _cauchy_bulk_point(wave, complex(X_dim, Y_dim), Q_dim, A_xi, eta_xixi;
                                       barycentric = (method === :cauchy_barycentric))
            W, dW, F = c_res.W, c_res.dW, c_res.F
        end
        u_dim = real(W)
        w_dim = -imag(W)
        A = dW * (conj(W) - Q_dim)
        ax_dim = real(A)
        az_dim = -imag(A)
        # Exact Bernoulli dynamic pressure: ½(Fr² - |W - Q|²) = ½(Fr² - Q²) + Q u - ½(u² + w²).
        pdyn_dim = T(0.5) * (F2 - Q2) + Q_dim * u_dim - T(0.5) * (u_dim^2 + w_dim^2)
        ptot_dim = pdyn_dim - Y_dim

        out[idx] = (
            velocity = (u_dim * u_scale, w_dim * u_scale),
            acceleration = (ax_dim * grav, az_dim * grav),
            pressure = pdyn_dim * p_scale,
            total_pressure = ptot_dim * p_scale,
            potential = real(F) * phi_scale,
            streamfunction = imag(F) * phi_scale,
        )
    end
    return out
end

"""
    streamline(wave::SolitaryWave, level; α = nothing)

Return the exact moving-frame streamline `(; x, z)` in physical length units
(meters when `wave.depth` is in meters) at normalized conformal depth
`level ∈ [-1, 0]` (`level = 0` is the free surface, `level = -1` is the flat
bed `z = −d`).

In the conformal strip `ζ = α + i β`, streamlines in the wave-moving frame are
identically the horizontal lines `β = level` ([Dutykh and Clamond (2014)](@cite:Dutykh2013b),
p. 88), evaluated directly via the holomorphic strip map without root-finding.

```jldoctest
julia> using Babenko

julia> w = solve_petviashvili(1.1; N = 512);

julia> line = streamline(w, -0.5; α = [-2.0, 0.0, 2.0]);

julia> round.(Tuple(line.z); digits = 4)
(-0.4466, -0.3987, -0.4466)
```
"""
function streamline(
    wave::SolitaryWave{T},
    level::Real;
    α::Union{Nothing, AbstractVector{<:Real}} = nothing,
) where {T<:AbstractFloat}
    β = T(level)
    isfinite(β) && -one(T) <= β <= zero(T) ||
        throw(ArgumentError("Got streamline level = $level. Give a dimensionless conformal level in [-1, 0] (-1 is bed, 0 is surface)."))
    cache = _build_strip_cache(wave)
    g = wave.grid
    d = wave.depth
    α_grid = if isnothing(α)
        vcat(-reverse(g.xi_half[2:end]), g.xi_half)
    else
        T.(collect(α))
    end
    xs = Vector{T}(undef, length(α_grid))
    zs = Vector{T}(undef, length(α_grid))
    for (i, al) in enumerate(α_grid)
        m = _eval_strip_map(cache, al, β)
        xs[i] = real(m.z) * d
        zs[i] = imag(m.z) * d
    end
    return (x = xs, z = zs)
end

"""
    streamlines(wave::SolitaryWave, levels = range(-1.0, 0.0; length = 6); α = nothing)

Return a vector of `(; level, x, z)` moving-frame streamlines in physical length
units for each normalized conformal depth in `levels ⊂ [-1, 0]`.

```jldoctest
julia> using Babenko

julia> w = solve_petviashvili(1.1; N = 512);

julia> bed, mid, top = streamlines(w, [-1.0, -0.5, 0.0]; α = [0.0]);

julia> bed.z[1] < mid.z[1] < 0 < top.z[1]
true
```
"""
function streamlines(
    wave::SolitaryWave{T},
    levels = range(-one(T), zero(T); length = 6);
    α::Union{Nothing, AbstractVector{<:Real}} = nothing,
) where {T<:AbstractFloat}
    return [(level = T(lv), streamline(wave, lv; α = α)...) for lv in levels]
end

"""
    stokes_drift(wave::SolitaryWave, level = 0.0)

Return the signed net horizontal Lagrangian displacement (Stokes drift) `Δx_S`
in physical length units (meters when `wave.depth` is in meters) experienced by
a fluid particle on the conformal streamline `level ∈ [-1, 0]` (`level = 0` is
the free surface, `level = -1` is the flat bed) during one passage of a
localized solitary wave.

Uses the exact closed-form conformal integral
`Δx_S(β₀) = sign(c) d ∫_{-L}^{L} (abs(z'(α + i β₀))² − x_α(α, β₀)) dα`
derived from `dα/dt = −c / (d abs(z'(α + i β₀))²)` along the invariant
streamline `β(t) ≡ β₀`. For periodic-tail generalized solitary waves, this
integral measures the finite-cell displacement over `[-L, L]`.

```jldoctest
julia> using Babenko

julia> w = solve_petviashvili(1.1; N = 512);

julia> round(stokes_drift(w, -0.5); digits = 6)
1.131738
```
"""
function stokes_drift(wave::SolitaryWave{T}, level::Real = zero(T)) where {T<:AbstractFloat}
    β = T(level)
    isfinite(β) && -one(T) <= β <= zero(T) ||
        throw(ArgumentError("Got level = $level. Give a dimensionless conformal streamline level in [-1, 0]."))
    g = wave.grid
    d = wave.depth
    sgn = wave.froude < zero(T) ? -one(T) : one(T)
    if β == zero(T)
        A = one(T) .+ wave.Ceta_half
        integrand = abs2.(A) .+ abs2.(wave.eta_xi_half) .- A
        return sgn * d * integrate_even(g, integrand)
    end
    cache = _build_strip_cache(wave)
    integrand = Vector{T}(undef, g.M)
    @inbounds for j in 1:g.M
        m = _eval_strip_map(cache, g.xi_half[j], β)
        integrand[j] = abs2(m.dz) - real(m.dz)
    end
    return sgn * d * integrate_even(g, integrand)
end

"""
    particle_trajectory(wave::SolitaryWave, x0, z0, tspan; steps = 400)

Compute a fourth-order Runge–Kutta laboratory-frame Lagrangian trajectory
`(; t, x, z, streamline_level)` of a fluid particle located at `(x0, z0)` at
`t = first(tspan)` under the passing solitary wave `wave` (traveling at speed
`c = Fr √(g d)` with crest at `x = c t`).

In the wave-moving conformal strip, the particle stays identically on its
initial streamline `β(t) ≡ β₀`, and its dimensionless conformal coordinate
satisfies `dα / dt = −Q / (d abs(z'(α + i β₀))²)` (where `Q = c` for localized
waves), integrated numerically by classical fourth-order Runge–Kutta over
`steps` equal time steps. Throws `DomainError` if `(x0, z0)` lies outside the
fluid domain `−d ⩽ z ⩽ η(x0 − c t0)`.

```jldoctest
julia> using Babenko

julia> w = solve_petviashvili(1.1; N = 512);

julia> path = particle_trajectory(w, 0.0, -0.5, (-24.0, 24.0); steps = 240);

julia> round.((path.x[end], path.z[end]); digits = 6)
(1.131738, -0.5)
```
"""
function particle_trajectory(
    wave::SolitaryWave{T},
    x0::Real,
    z0::Real,
    tspan::Tuple{Real, Real};
    steps::Integer = 400,
) where {T<:AbstractFloat}
    steps >= 1 || throw(ArgumentError("Got steps = $steps. Give an integer ⩾ 1."))
    isfinite(x0) && isfinite(z0) && isfinite(tspan[1]) && isfinite(tspan[2]) ||
        throw(DomainError((x0, z0, tspan), "Initial coordinates and time span must be finite."))
    d = wave.depth
    grav = wave.gravity
    Q_dim = _wave_flux_froude(wave)
    t_scale = sqrt(d / grav)
    t0 = T(tspan[1]) / t_scale
    t1 = T(tspan[2]) / t_scale

    cache = _build_strip_cache(wave)
    X_mov0 = T(x0) / d - Q_dim * t0
    Y_dim0 = T(z0) / d
    tol_bed = T(64) * eps(T)
    Y_dim0 >= -one(T) - tol_bed ||
        throw(DomainError(z0, "Initial vertical coordinate z0 = $z0 lies below the flat bed z = -$d."))
    α_surf, η_surf, m_surf = _surface_at_x(wave, cache, X_mov0)
    tol_surf = T(64) * eps(T) * max(one(T), abs(η_surf))
    Y_dim0 <= η_surf + tol_surf ||
        throw(DomainError((x0, z0), "Initial particle position lies above the free surface η = $(η_surf * d)."))
    α, β, _ = _invert_conformal(wave, cache, X_mov0, Y_dim0, α_surf, η_surf, m_surf)

    @inline function dα_dt(al::T)
        m = _eval_strip_map(cache, al, β)
        return -Q_dim / abs2(m.dz)
    end

    dt = (t1 - t0) / T(steps)
    ts = Vector{T}(undef, steps + 1)
    xs = Vector{T}(undef, steps + 1)
    zs = Vector{T}(undef, steps + 1)

    m0 = _eval_strip_map(cache, α, β)
    ts[1] = t0 * t_scale
    xs[1] = (real(m0.z) + Q_dim * t0) * d
    zs[1] = imag(m0.z) * d

    t_cur = t0
    for k in 1:steps
        k1 = dα_dt(α)
        k2 = dα_dt(α + T(0.5) * dt * k1)
        k3 = dα_dt(α + T(0.5) * dt * k2)
        k4 = dα_dt(α + dt * k3)
        α += (dt / T(6)) * (k1 + T(2) * k2 + T(2) * k3 + k4)
        t_cur = t0 + T(k) * dt
        mk = _eval_strip_map(cache, α, β)
        ts[k + 1] = t_cur * t_scale
        xs[k + 1] = (real(mk.z) + Q_dim * t_cur) * d
        zs[k + 1] = imag(mk.z) * d
    end
    return (t = ts, x = xs, z = zs, streamline_level = β)
end
