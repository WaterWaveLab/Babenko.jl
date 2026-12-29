# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Linear dispersion, asymptotic tail decay rates (monotone and oscillatory),
# generalized solitary wave radiation wavenumbers, and weakly nonlinear
# solitary-wave initial profiles (KdV, Grimshaw 1971, Fenton 1972).

@inline function _sinc_rad(x::T) where {T<:AbstractFloat}
    abs(x) < sqrt(eps(T)) && return one(T) - x^2 / T(6) + x^4 / T(120)
    return sin(x) / x
end

@inline function _sinc_rad(z::Complex{T}) where {T<:AbstractFloat}
    abs(z) < sqrt(eps(T)) && return one(z) - z^2 / T(6) + z^4 / T(120)
    return sin(z) / z
end

"""
    tail_decay_rate(Fr; bond = 0)

Return the dimensionless spatial decay rate `κ > 0` (in units of `1 / d`)
governing the exponential tail `exp(−κ |ξ|)` of a localized steady solitary
wave of Froude number `Fr` and Bond number `bond = Bo ⩾ 0`.

For pure gravity waves (`Bo = 0`, `abs(Fr) > 1`), `κ ∈ (0, π/2)` is the unique
positive root of `tan(κ) = Fr² κ`, equivalently `sin(κ)/κ − Fr² cos(κ) = 0`
([Dutykh and Clamond (2014)](@cite:Dutykh2013b), p. 90, Eq. (3.3); note that
[Clamond and Dutykh (2013)](@cite:Clamond2013), p. 36, Eq. (3.1b), prints a
product instead of the quotient `tan(κd)/(κd)`).

For supercritical capillary–gravity waves (`0 < Bo ⩽ 1/3`, `abs(Fr) > 1`),
returns the pure-gravity reference decay scale solving `tan(κ) = Fr² κ`, used
to size the conformal half-length and core initial guess as in
[Dutykh et al. (2016)](@cite:Dutykh2016a), p. 4 (note that generalized solitary
waves carry non-decaying capillary ripples of linear wavenumber
[`radiation_wavenumber`](@ref) rather than an exponentially decaying tail).

For subcritical depression capillary–gravity waves (`Bo > 1/3`,
`0 < abs(Fr) < 1`), solves `(1 − Bo κ²) sin(κ)/κ − Fr² cos(κ) = 0`: returns the
smallest positive real root in `(0, π)` when `Bo ⩾ b_c(Fr²)` (monotone tail),
or `Re(κ)` of the slowest-decaying complex conjugate pair `κ = κ_r ± i κ_i`
when `1/3 < Bo < b_c(Fr²) ⩽ 4/π²` (damped oscillatory tail). Call
[`tail_decay_roots`](@ref) to inspect the complex root and radiation wavenumber
directly.

```jldoctest
julia> using Babenko

julia> κ = tail_decay_rate(1.25);

julia> abs(tan(κ) - 1.25^2 * κ) < 1e-12
true
```
"""
function tail_decay_rate(Fr::T; bond::Real = zero(T)) where {T<:AbstractFloat}
    r = tail_decay_roots(Fr; bond = T(bond))
    return real(r.kappa)
end

tail_decay_rate(Fr::Real; bond::Real = 0.0) =
    tail_decay_rate(float(promote_type(typeof(Fr), typeof(bond)))(Fr); bond = bond)

"""
    tail_decay_roots(Fr; bond = 0)

Return a named tuple `(; kappa, oscillatory, radiation_wavenumber)` classifying
the linear spatial spectrum for Froude number `Fr` and Bond number `bond = Bo`.

Fields in the promoted floating-point precision `T` of `Fr` and `bond`:

- `kappa::Complex{T}`: slowest-decaying spatial eigenvalue (`Re(kappa) > 0`,
  `Im(kappa) ⩾ 0`) of `(1 − Bo κ²) sin(κ)/κ = Fr² cos(κ)` for pure gravity
  (`Bo = 0`, `abs(Fr) > 1`) and subcritical depression waves (`Bo > 1/3`,
  `0 < abs(Fr) < 1`); for supercritical capillary–gravity waves (`0 < Bo ⩽ 1/3`,
  `abs(Fr) > 1`), stores the pure-gravity core length scale solving
  `tan(κ) = Fr² κ` (not a root of the capillary decay equation).
- `oscillatory::Bool`: `true` when `Im(kappa) > 0` (subcritical depression
  solitary wave with damped oscillatory tails for `1/3 < Bo < b_c(Fr²) ⩽ 4/π²`).
- `radiation_wavenumber::Union{Nothing, T}`: unique positive real wavenumber
  `k_rad > 0` solving `Fr² = (1/k + Bo k) tanh(k)` when `Bo > 0` and
  `abs(Fr) > 1`, or `nothing` for pure gravity and subcritical depressions.

Supported regimes are supercritical elevation/generalized waves (`abs(Fr) > 1`,
`0 ⩽ Bo ⩽ 1/3`) and subcritical depression waves (`0 < abs(Fr) < 1`,
`Bo > 1/3`); other `(Fr, Bo)` pairs throw `ArgumentError`.

```jldoctest
julia> using Babenko

julia> modes = tail_decay_roots(-0.7; bond = 0.36);

julia> modes.oscillatory && isnothing(modes.radiation_wavenumber)
true
```
"""
function tail_decay_roots(Fr_in::Real; bond::Real = zero(Fr_in))
    T = float(promote_type(typeof(Fr_in), typeof(bond)))
    Fr = T(Fr_in)
    Bo = _check_nonnegative_float(T, bond, "bond")
    isfinite(Fr) || throw(ArgumentError("Got Fr = $Fr_in. Give a finite Froude number."))
    F2 = Fr^2
    if F2 > one(T)
        Bo <= one(T) / T(3) + T(10) * eps(T) ||
            throw(ArgumentError("Supercritical solitary waves (abs(Fr) > 1) require 0 ⩽ Bo ⩽ 1/3 (got Fr = $Fr, Bo = $Bo)."))
        κ = _gravity_decay_root(F2)
        krad = Bo > zero(T) ? radiation_wavenumber(Fr, Bo) : nothing
        return (; kappa = complex(κ, zero(T)), oscillatory = false, radiation_wavenumber = krad)
    elseif zero(T) < F2 < one(T)
        Bo > one(T) / T(3) ||
            throw(ArgumentError("Subcritical depression solitary waves (0 < abs(Fr) < 1) require Bo > 1/3 (got Fr = $Fr, Bo = $Bo)."))
        κc, osc = _depression_decay_root(F2, Bo)
        return (; kappa = κc, oscillatory = osc, radiation_wavenumber = nothing)
    else
        throw(ArgumentError("Got Fr = $Fr, Bo = $Bo. Give abs(Fr) > 1 with 0 ⩽ Bo ⩽ 1/3 (elevation) or 0 < abs(Fr) < 1 with Bo > 1/3 (depression)."))
    end
end

# Unique root κ ∈ (0, π/2) of f(κ) = sin(κ)/κ − F2 cos(κ) = 0 for F2 > 1.
function _gravity_decay_root(F2::T) where {T<:AbstractFloat}
    halfpi = T(pi) / T(2)
    f(q) = _sinc_rad(q) - F2 * cos(q)
    df(q) = (cos(q) - _sinc_rad(q)) / q + F2 * sin(q)
    # Tight bracket: f(0) = 1 - F2 < 0, f(π/2) = 2/π > 0.
    lo = zero(T)
    hi = halfpi
    # Asymptotic initial guess: near F2 -> 1, tan(q)/q ≈ 1 + q²/3 => q ≈ sqrt(3(F2 - 1));
    # near large F2, q ≈ π/2 - 1/(F2 * π/2).
    q = F2 - one(T) < T(0.25) ? sqrt(T(3) * (F2 - one(T))) :
        halfpi - one(T) / (F2 * halfpi)
    q = clamp(q, T(1e-6), hi - T(1e-6))
    tol = T(4) * eps(T)
    for _ in 1:200
        fq = f(q)
        if fq < zero(T)
            lo = q
        else
            hi = q
        end
        abs(fq) <= tol * max(one(T), F2) && abs(hi - lo) <= tol * max(one(T), q) && return q
        dq = df(q)
        q_new = iszero(dq) ? (lo + hi) / T(2) : q - fq / dq
        if !(lo < q_new < hi)
            q_new = (lo + hi) / T(2)
        end
        if abs(q_new - q) <= tol * max(one(T), q)
            return q_new
        end
        q = q_new
    end
    return (lo + hi) / T(2)
end

# Slowest decay root of f(q) = (1 - Bo*q^2)*sin(q)/q - F2*cos(q) = 0 for 0 < F2 < 1, Bo > 1/3.
# Uses exact convexity of B_s(t) = (1 - F2 * sqrt(t) * cot(sqrt(t))) / t on t ∈ (0, π²):
# its unique stationary point q_min ∈ (0, π) solves h(q) = F2 * q * (q + sin(q) * cos(q)) - 2 sin(q)^2 = 0.
function _depression_decay_root(F2::T, Bo::T) where {T<:AbstractFloat}
    piT = T(pi)
    tol = T(8) * eps(T)
    f(q) = (one(T) - Bo * q^2) * _sinc_rad(q) - F2 * cos(q)
    df(q) = -T(2) * Bo * q * _sinc_rad(q) + (one(T) - Bo * q^2) * (cos(q) - _sinc_rad(q)) / q + F2 * sin(q)

    # Step 1: Locate the unique stationary point q_min ∈ (0, π) of B_s(q²) to full precision T.
    # h(q) = F2 * q * (q + sin(q) * cos(q)) - 2 * sin(q)^2 satisfies h(0+) < 0, h(π) = F2 * π² > 0.
    h(q) = F2 * q * (q + sin(q) * cos(q)) - T(2) * sin(q)^2
    dh(q) = F2 * (T(2) * q + sin(q) * cos(q) + q * (cos(q)^2 - sin(q)^2)) - T(4) * sin(q) * cos(q)
    lo_m = T(1e-6)
    hi_m = piT - T(1e-6)
    while h(lo_m) >= zero(T)
        lo_m /= T(2)
    end
    qm = T(0.5) * piT
    for _ in 1:200
        hq = h(qm)
        if hq < zero(T)
            lo_m = qm
        else
            hi_m = qm
        end
        abs(hi_m - lo_m) <= tol * max(one(T), qm) && break
        dhq = dh(qm)
        q_new = iszero(dhq) ? T(0.5) * (lo_m + hi_m) : qm - hq / dhq
        if !(lo_m < q_new < hi_m)
            q_new = T(0.5) * (lo_m + hi_m)
        end
        if abs(q_new - qm) <= tol * max(one(T), qm)
            qm = q_new
            break
        end
        qm = q_new
    end

    # Evaluate b_c(F2) = B_s(qm^2) = (1 - F2 * qm * cot(qm)) / qm^2 and f(qm).
    sq, cq = sincos(qm)
    bc = (one(T) - F2 * qm * (cq / sq)) / (qm^2)
    fqm = f(qm)

    # Step 2: Monotone decay (Bo > b_c) or double real root (Bo == b_c within roundoff).
    if fqm <= zero(T) || Bo >= bc - T(4) * eps(T) * max(one(T), bc)
        if fqm > zero(T)
            # Tangent / double real root at qm within floating-point tolerance.
            return complex(qm, zero(T)), false
        end
        # Guaranteed strict bracket (0, qm] because f(0) = 1 - F2 > 0 and f(qm) <= 0.
        lo = zero(T)
        hi = qm
        q = T(0.5) * (lo + hi)
        for _ in 1:250
            fq = f(q)
            if fq > zero(T)
                lo = q
            else
                hi = q
            end
            abs(hi - lo) <= tol * max(one(T), q) && return complex(q, zero(T)), false
            dq = df(q)
            q_new = iszero(dq) ? T(0.5) * (lo + hi) : q - fq / dq
            if !(lo < q_new < hi)
                q_new = T(0.5) * (lo + hi)
            end
            if abs(q_new - q) <= tol * max(one(T), q)
                return complex(q_new, zero(T)), false
            end
            q = q_new
        end
        return complex(T(0.5) * (lo + hi), zero(T)), false
    end

    # Step 3: Oscillatory-decay band (1/3 < Bo < b_c(F2) <= 4/π²).
    # Near coalescence (bc - Bo small), f(qm + i y) ≈ f(qm) - ½ f''(qm) y² = 0 gives an exact seed!
    # Also retain a fallback grid of seeds for large bc - Bo.
    d2f_est = max(T(1e-6), (f(qm + T(1e-4)) - T(2) * fqm + f(qm - T(1e-4))) / T(1e-8))
    y_coal = sqrt(max(zero(T), T(2) * fqm / d2f_est))
    seed_list = Tuple{T, T}[(qm, max(y_coal, sqrt(eps(T))))]
    for xr in (0.3, 0.8, 1.4, 2.0, 2.6), yi in (0.05, 0.2, 0.5, 1.1)
        push!(seed_list, (T(xr), T(yi)))
    end

    best = nothing
    best_re = T(Inf)
    res_accept = max(T(1e-10), T(1024) * eps(T))
    for (xr, yi) in seed_list
        z = complex(xr, yi)
        for _ in 1:150
            fz = f(z)
            abs(fz) <= tol * max(one(T), abs(z)) && break
            dz = df(z)
            iszero(dz) && break
            step = fz / dz
            z -= step
            abs(step) <= tol * max(one(T), abs(z)) && break
        end
        if isfinite(z) && abs(f(z)) <= res_accept * max(one(T), abs(z)^2) &&
           zero(T) < real(z) < piT && imag(z) > zero(T)
            if real(z) < best_re
                best_re = real(z)
                best = z
                # First converged seed from exact coalescence estimate is already optimal in (0, π).
                break
            end
        end
    end
    isnothing(best) &&
        throw(BabenkoConvergenceError("Failed to locate linear decay root for Fr^2 = $F2, Bo = $Bo", 150, T(NaN)))
    # Final polish in full precision T.
    z = best
    for _ in 1:60
        fz = f(z)
        abs(fz) <= tol * max(one(T), abs(z)) && break
        dz = df(z)
        iszero(dz) && break
        z -= fz / dz
    end
    return z, true
end

"""
    radiation_wavenumber(Fr, Bo)

Return the unique positive real wavenumber `k_rad > 0` (in units of `1 / d`)
solving the capillary–gravity phase-speed resonance condition
`Fr² = (1/k + Bo k) tanh(k)` for `abs(Fr) > 1` and `Bo > 0`
([Dutykh et al. (2016)](@cite:Dutykh2016a), p. 3, Eq. (2.8);
[Clamond et al. (2015)](@cite:Clamond2015a), p. 666).

For `0 < Bo < 1/3`, this wavenumber sets the linear wavelength
`λ_tail = 2π / k_rad` of the non-decaying capillary ripples flanking a
generalized solitary wave.

```jldoctest
julia> using Babenko

julia> round(radiation_wavenumber(1.2, 0.25); digits = 6)
4.95298
```
"""
function radiation_wavenumber(Fr_in::Real, Bo_in::Real)
    T = float(promote_type(typeof(Fr_in), typeof(Bo_in)))
    Fr = T(Fr_in)
    isfinite(Fr) || throw(ArgumentError("Got Fr = $Fr_in. Give a finite Froude number with abs(Fr) > 1."))
    Bo = _check_positive_float(T, Bo_in, "Bo")
    F2 = Fr^2
    F2 > one(T) ||
        throw(ArgumentError("Radiation wavenumber exists for abs(Fr) > 1 and Bo > 0 (got Fr = $Fr, Bo = $Bo)."))
    # g(k) = (1/k + Bo*k)*tanh(k) - F2; as k -> 0+, g(k) -> 1 - F2 < 0; as k -> ∞, g(k) ~ Bo*k -> +∞.
    g(k) = (one(T) / k + Bo * k) * tanh(k) - F2
    dg(k) = (-one(T) / k^2 + Bo) * tanh(k) + (one(T) / k + Bo * k) * sech(k)^2
    hi = max(F2 / Bo + one(T), T(2))
    while g(hi) <= zero(T)
        hi *= T(2)
    end
    lo = min(T(1e-4), hi / T(100))
    while g(lo) >= zero(T)
        lo /= T(2)
    end
    k = clamp(F2 / Bo, lo + (hi - lo) / T(4), hi - (hi - lo) / T(4))
    tol = T(8) * eps(T)
    for _ in 1:200
        gk = g(k)
        if gk < zero(T)
            lo = k
        else
            hi = k
        end
        abs(hi - lo) <= tol * max(one(T), k) && return k
        dk = dg(k)
        k_new = iszero(dk) ? (lo + hi) / T(2) : k - gk / dk
        if !(lo < k_new < hi)
            k_new = (lo + hi) / T(2)
        end
        if abs(k_new - k) <= tol * max(one(T), k)
            return k_new
        end
        k = k_new
    end
    return (lo + hi) / T(2)
end

"""
    default_domain_length(Fr; bond = 0, T = Float64)

Choose a dimensionless conformal half-length `L` so that the solitary-wave tail
`exp(−κ L)` drops safely below the roundoff level of `T` (generalizing
`L = 17 ln(10) / κ` in [Clamond and Dutykh (2013)](@cite:Clamond2013) to
generic precision `Float32`, `Float64`, `Double64`, and `BigFloat`).

```jldoctest
julia> using Babenko

julia> L = default_domain_length(1.25);

julia> exp(-tail_decay_rate(1.25) * L) < eps(Float64)
true
```
"""
function default_domain_length(Fr::Real; bond::Real = 0.0, T::Type{<:AbstractFloat} = Float64)
    κ = tail_decay_rate(T(Fr); bond = T(bond))
    # Target tail magnitude <= eps(T) / 10 (for Float64 this is ~39/κ ≈ 17 ln(10)/κ).
    safety = -log(eps(T)) + T(3)
    return safety / κ
end

"""
    grimshaw_froude(a_over_d)

Return the third-order asymptotic Froude number `Fr = c / √(gd)` of a gravity
solitary wave of relative amplitude `ε = a / d` from
[Grimshaw (1971)](@cite:Grimshaw1971) and [Fenton (1972)](@cite:Fenton1972):

```text
Fr² = 1 + ε − (1/20) ε² − (3/70) ε³.
```

```jldoctest
julia> using Babenko

julia> round(grimshaw_froude(0.1); digits = 6)
1.04855
```
"""
function grimshaw_froude(eps_in::Real)
    T = float(typeof(eps_in))
    ε = T(eps_in)
    ε >= zero(T) || throw(ArgumentError("Got amplitude ratio ε = $eps_in. Give ε ⩾ 0."))
    F2 = one(T) + ε - ε^2 / T(20) - T(3) * ε^3 / T(70)
    return sqrt(F2)
end

"""
    fenton_froude(a_over_d)

Return the ninth-order asymptotic Froude number `Fr = c / √(gd)` of a gravity
solitary wave of relative amplitude `ε = a / d`, using exact rational
coefficients from [Fenton (1972)](@cite:Fenton1972) (Table 1) and verified
against [Pennell and Su (1984)](@cite:Pennell1984) (Table 3).

Supports `Float16`, `Float32`, `Float64`, `Double64`, and `BigFloat`,
evaluating `Fr² = 1 + ε − (1/20) ε² − (3/70) ε³ − (6/175) ε⁴ − (2427/77000) ε⁵
− (410307/14014000) ε⁶ − (18810339/700700000) ε⁷ − (1802470521/59559500000) ε⁸
− (3475072641657/158428270000000) ε⁹` via Horner's rule.

```jldoctest
julia> using Babenko

julia> round(fenton_froude(0.1); digits = 6)
1.048548
```
"""
function fenton_froude(eps_in::Real)
    T = float(typeof(eps_in))
    W = promote_type(T, Float64)
    ε = W(eps_in)
    ε >= zero(W) || throw(ArgumentError("Got amplitude ratio ε = $eps_in. Give ε ⩾ 0."))
    # Evaluate in at least Float64 so large integer numerators/denominators never overflow Float16/Float32.
    c9 = -W(3475072641657) / W(158428270000000)
    c8 = -W(1802470521) / W(59559500000)
    c7 = -W(18810339) / W(700700000)
    c6 = -W(410307) / W(14014000)
    c5 = -W(2427) / W(77000)
    c4 = -W(6) / W(175)
    c3 = -W(3) / W(70)
    c2 = -one(W) / W(20)
    F2 = one(W) + ε * (one(W) + ε * (c2 + ε * (c3 + ε * (c4 + ε * (c5 + ε * (c6 + ε * (c7 + ε * (c8 + ε * c9))))))))
    F2 > zero(W) || throw(DomainError(eps_in, "Ninth-order Fenton series became non-positive at ε = $eps_in."))
    return T(sqrt(F2))
end

"""
    kdv_profile(xi, Fr; bond = 0)

Evaluate the leading-order weakly nonlinear solitary-wave elevation profile
`(Fr² − 1) sech²(κ ξ / 2)` (in units of depth `d`) on any real coordinate
vector `xi`, used as the initial guess for Petviashvili and Newton iterations
([Clamond and Dutykh (2013)](@cite:Clamond2013);
[Dutykh et al. (2016)](@cite:Dutykh2016a)).

```jldoctest
julia> using Babenko

julia> η = kdv_profile([-2.0, 0.0, 2.0], 1.1);

julia> round.(Tuple(η); digits = 6)
(0.131816, 0.21, 0.131816)
```
"""
function kdv_profile(xi::AbstractVector{<:Real}, Fr::Real; bond::Real = zero(Fr))
    T = float(promote_type(eltype(xi), typeof(Fr), typeof(bond)))
    F = T(Fr)
    κ = tail_decay_rate(F; bond = T(bond))
    amp = F^2 - one(T)
    return [amp * sech(T(0.5) * κ * T(x))^2 for x in xi]
end

"""
    kdv_amplitude_profile(xi, a_over_d)

Evaluate the leading-order elevation profile `a sech²(κ ξ / 2)` on any real
coordinate vector `xi`, with `κ` computed from the Grimshaw third-order Froude
number for relative amplitude `a_over_d`.

```jldoctest
julia> using Babenko

julia> η = kdv_amplitude_profile([-2.0, 0.0, 2.0], 0.2);

julia> round.(Tuple(η); digits = 6)
(0.128153, 0.2, 0.128153)
```
"""
function kdv_amplitude_profile(xi::AbstractVector{<:Real}, a_over_d::Real)
    T = float(promote_type(eltype(xi), typeof(a_over_d)))
    a = _check_positive_float(T, a_over_d, "amplitude")
    Fr = grimshaw_froude(a)
    κ = tail_decay_rate(Fr)
    return [a * sech(T(0.5) * κ * T(x))^2 for x in xi]
end
