# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Exact integral invariants, Starr / Longuet-Higgins–Fenton virial checks,
# dynamic free-surface Bernoulli residual, and spectral-tail diagnostics.

# Exact moving-frame strip flux speed Q (dimensionless, equal to Fr for localized waves
# and solving Q² = (Fr² − 2 η + 2 Bo K) R² for periodic-tail generalized solitary waves).
function _wave_flux_froude(wave::SolitaryWave{T}) where {T<:AbstractFloat}
    Fr = wave.froude
    F2 = Fr^2
    Bo = wave.bond
    is_localized = iszero(Bo) || (Bo > one(T) / T(3) && F2 < one(T))
    is_localized && return Fr
    g = wave.grid
    η = wave.eta_half
    A = one(T) .+ wave.Ceta_half
    ηξ = wave.eta_xi_half
    R = hypot.(A, ηξ)
    A_ξ = apply_D_even(g, A)
    η_ξξ = apply_D_odd(g, ηξ)
    κ_curv = (A .* η_ξξ .- A_ξ .* ηξ) ./ (R .^ 3)
    Q2_vals = (F2 .- T(2) .* η .+ T(2) .* Bo .* κ_curv) .* (R .^ 2)
    Q2 = sum(Q2_vals) / T(length(Q2_vals))
    return Q2 > zero(T) ? copysign(sqrt(Q2), Fr) : Fr
end

"""
    invariants(wave::SolitaryWave)

Return a named tuple of integral invariants, geometric diagnostics, and
free-surface accuracy checks for `wave` in its physical units (`depth = d`,
`gravity = g`, `density = ρ`, `surface_tension = τ`), following
[Dutykh and Clamond (2014)](@cite:Dutykh2013b), pp. 88–89, and
[Clamond et al. (2015)](@cite:Clamond2015a), pp. 666–671.

Returned fields:

- `amplitude`: maximum surface elevation `a = max(η)` (m)
- `wave_height`: crest-to-trough height `max(η) − min(η)` (m)
- `froude`: nominal dimensionless Froude number `Fr = c / √(g d)`
- `bond`: dimensionless Bond number `Bo = τ / (ρ g d²)`
- `speed`: nominal phase velocity `c = Fr √(g d)` (m/s)
- `flux_speed`: exact moving-frame strip flux speed `Q √(g d)` (m/s), equal to
  `speed` for localized waves and solving `Q² = (Fr² − 2 η/d + 2 Bo K) R²` for
  periodic-tail generalized solitary waves
- `omega`: crest-velocity parameter `ω = 1 − Fr² q_c² / c²`, reducing to the
  [Longuet-Higgins and Fenton (1974)](@cite:Longuet-Higgins1974) /
  [Tanaka (1986)](@cite:Tanaka1986) parameter `1 − Fr² + 2 (a / d)` on resolved
  pure-gravity waves
- `crest_velocity_ratio`: dimensionless relative speed at the symmetry centre
  `1 / √((1 + Cη(0))² + η_ξ(0)²)` (`0` at the limiting 120° gravity corner)
- `max_slope`: maximum surface slope `max abs(∂η / ∂x)`
- `mass`: excess mass per unit span `M = ρ ∫ η dx` (kg/m; finite-cell integral
  for periodic-tail waves)
- `excess_volume`: excess water area `∫ η dx = M / ρ` (m²)
- `circulation`: surface circulation `Γ = c ∫ Cη dα` (m²/s)
- `impulse`: horizontal impulse per unit span `I = c M` (kg/s)
- `kinetic_energy`: kinetic energy `K = ½ ρ c² ∫ η Cη dα` (J/m)
- `gravitational_energy`: gravitational potential energy `V_g = ½ ρ g ∫ η² (1 + Cη) dα` (J/m)
- `capillary_energy`: capillary surface energy `V_c = τ ∫ (√((1+Cη)² + η_α²) − (1+Cη)) dα` (J/m)
- `potential_energy`: total potential energy `V = V_g + V_c` (J/m)
- `energy`: total mechanical energy `E = K + V` (J/m)
- `energy_flux`: energy flux `F = c E` (W/m)
- `virial_residual`: normalized defect `abs(3 V_g + V_c − (c² − g d) M) / (g d abs(M))`
  in the generalized [Starr (1947)](@cite:Starr1947) virial law for localized
  gravity (`Bo = 0`) and depression (`Bo > 1/3`, `abs(Fr) < 1`) solitary waves,
  or `NaN` for periodic-tail generalized solitary waves
- `bernoulli_residual`: maximum dimensionless free-surface dynamic stress defect
  `max abs(½ Q² / R² + η/d − Bo K − ½ Fr²)`, verifying `p_tot + (τ / ρ) K_phys = 0`
  using the exact strip flux `Q`
- `raw_bernoulli_residual`: maximum dimensionless surface defect computed with
  nominal `Fr` in place of `Q` (coincides with `bernoulli_residual` for
  localized waves; exposes the periodic-tail flux shift for generalized waves)
- `babenko_residual`: maximum norm of the discrete Babenko equation residual

```jldoctest
julia> using Babenko

julia> w = solve_petviashvili(1.1; N = 512);

julia> checks = invariants(w);

julia> checks.virial_residual < 1e-12 && checks.bernoulli_residual < 1e-10
true
```
"""
function invariants(wave::SolitaryWave{T}) where {T<:AbstractFloat}
    g = wave.grid
    η = wave.eta_half
    Cη = wave.Ceta_half
    ηξ = wave.eta_xi_half
    Fr = wave.froude
    F2 = Fr^2
    Bo = wave.bond
    d = wave.depth
    grav = wave.gravity
    ρ = wave.density

    # Dimensionless integral invariants (d = g = ρ = 1).
    A = one(T) .+ Cη
    M_dim = integrate_even(g, η .* A)
    Γ_dim = Fr * integrate_even(g, Cη)
    I_dim = Fr * M_dim
    K_dim = T(0.5) * F2 * integrate_even(g, η .* Cη)
    Vg_dim = T(0.5) * integrate_even(g, (η .^ 2) .* A)
    R = hypot.(A, ηξ)
    # Cancellation-free excess arc length: R - A = ηξ² / (R + A) whenever A > 0.
    Vc_dim = if iszero(Bo)
        zero(T)
    else
        excess = [A[j] > zero(T) ? (ηξ[j]^2) / (R[j] + A[j]) : (R[j] - A[j]) for j in eachindex(A)]
        Bo * integrate_even(g, excess)
    end
    V_dim = Vg_dim + Vc_dim
    E_dim = K_dim + V_dim

    # Extremal geometry and symmetry-centre diagnostics.
    a_dim = maximum(η)
    h_dim = a_dim - minimum(η)
    q_crest_over_c = inv(hypot(A[1], ηξ[1]))
    ω = one(T) - F2 * q_crest_over_c^2
    max_slope = maximum(abs.(ηξ ./ A))

    # Dynamic free-surface Bernoulli check:
    #   ½ Q² / R² + η − Bo * K − ½ Fr² = 0,  where K = (A η_ξξ − A_ξ η_ξ) / R³.
    is_localized = iszero(Bo) || (Bo > one(T) / T(3) && F2 < one(T))
    if iszero(Bo)
        Q_dim = Fr
        raw_bern = maximum(abs, T(0.5) * F2 .* (inv.(R .^ 2) .- one(T)) .+ η)
        bern = raw_bern
    else
        A_ξ = apply_D_even(g, A)
        η_ξξ = apply_D_odd(g, ηξ)
        κ_curv = (A .* η_ξξ .- A_ξ .* ηξ) ./ (R .^ 3)
        raw_b = T(0.5) * F2 .* (inv.(R .^ 2) .- one(T)) .+ η .- Bo .* κ_curv
        raw_bern = maximum(abs, raw_b)
        if is_localized
            Q_dim = Fr
            bern = raw_bern
        else
            Q2_vals = (F2 .- T(2) .* η .+ T(2) .* Bo .* κ_curv) .* (R .^ 2)
            Q2 = sum(Q2_vals) / T(length(Q2_vals))
            Q_dim = Q2 > zero(T) ? copysign(sqrt(Q2), Fr) : Fr
            bern = maximum(abs, T(0.5) .* (Q2 ./ (R .^ 2) .- F2) .+ η .- Bo .* κ_curv)
        end
    end

    # Generalized Starr virial identity: (Fr² - 1) M = 3 V_g + V_c for localized waves.
    virial = if is_localized && !iszero(M_dim)
        abs(T(3) * Vg_dim + Vc_dim - (F2 - one(T)) * M_dim) / abs(M_dim)
    else
        T(NaN)
    end

    # Scale to physical units (d, grav, ρ).
    u_scale = sqrt(grav * d)
    c_phys = Fr * u_scale
    flux_phys = Q_dim * u_scale
    E_scale = ρ * grav * d^3
    return (;
        amplitude = a_dim * d,
        wave_height = h_dim * d,
        froude = Fr,
        bond = Bo,
        speed = c_phys,
        flux_speed = flux_phys,
        omega = ω,
        crest_velocity_ratio = q_crest_over_c,
        max_slope = max_slope,
        mass = ρ * d^2 * M_dim,
        excess_volume = d^2 * M_dim,
        circulation = d * u_scale * Γ_dim,
        impulse = ρ * d^2 * u_scale * I_dim,
        kinetic_energy = E_scale * K_dim,
        gravitational_energy = E_scale * Vg_dim,
        capillary_energy = E_scale * Vc_dim,
        potential_energy = E_scale * V_dim,
        energy = E_scale * E_dim,
        energy_flux = c_phys * E_scale * E_dim,
        virial_residual = virial,
        bernoulli_residual = bern,
        raw_bernoulli_residual = raw_bern,
        babenko_residual = wave.residual,
    )
end

# Measure the outer-quarter spectral tail ratio of η in the periodic u-coordinate.
function _spectral_tail(g::BabenkoGrid{T}, eta::AbstractVector{T}) where {T}
    f̂ = _fft_forward(g, _expand_even(g, eta))
    n = g.M
    peak = maximum(j -> abs(f̂[j]), 1:n)
    iszero(peak) && return zero(T)
    start = max(2, Int(cld(3 * n, 4)))
    tail = maximum(j -> abs(f̂[j]), start:n)
    return tail / peak
end

# Construct a SolitaryWave cleanly from a converged even half-grid elevation η.
function _build_wave(
    g::BabenkoGrid{T},
    eta::Vector{T},
    Fr::T;
    bond::T = zero(T),
    depth::T = one(T),
    gravity::T = one(T),
    density::T = one(T),
    iterations::Int = 0,
    residual::Union{Nothing, T} = nothing,
    method::Symbol = :unknown,
    history::Vector{T} = T[],
) where {T<:AbstractFloat}
    Ceta = apply_C(g, eta)
    eta_xi = apply_D_even(g, eta)
    xs = reconstruct_x(g, eta)
    # Always store the exact raw Babenko residual at the returned (eta, Fr).
    raw_res = maximum(abs, babenko_residual(g, eta, Fr^2; bond = bond))
    res = isfinite(raw_res) ? raw_res : (isnothing(residual) ? raw_res : residual)
    τ = bond * density * gravity * depth^2
    return SolitaryWave{T, typeof(g)}(
        g, eta, Ceta, eta_xi, xs, Fr, bond, depth, gravity, density, τ,
        iterations, res, method, history,
    )
end
