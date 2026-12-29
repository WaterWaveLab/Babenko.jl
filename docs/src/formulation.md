<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Formulation and invariants

The conformal map replaces the unknown fluid domain by a fixed strip, so a single equation for the surface elevation determines a steady wave.

## The surface equation

Use depth units and the strip `−1 ⩽ β ⩽ 0`. Write `η(ξ)` for dimensionless surface elevation and `s = Fr²`. The gravity equation of [Babenko1987a](@cite), in the solitary-wave formulation of [Clamond2013](@cite) and [Dutykh2013b](@cite), reads

```math
\mathrm{Fr}^2 C\eta - \eta - \frac{1}{2} C(\eta^2) - \eta\, C\eta = 0.
```

The Fourier symbol of `C` is `abs(k) coth(abs(k))` at nonzero wavenumber and one at zero. Define `X = 1 + Cη`, `Y = ∂_ξ η` and `R = √(X² + Y²)`. The horizontal differential is `dx_s = X dξ` and the arc element is `R dξ`. Surface tension adds `Bo [C(1 − X/R) + ∂_ξ(Y/R)]` to the left side, following [Clamond2015a](@cite) and [Dutykh2016a](@cite). See [sec-formulation](@manual) for the derivation from the variational principle of [Luke1967](@cite).

## Check a localized wave

The gravity integrals follow [Dutykh2013b](@cite), pp. 88–89. The call [`invariants`](@ref) returns excess mass `M`, circulation `Γ`, impulse `I = cM`, kinetic energy `K`, gravitational energy `V_g`, capillary energy `V_c` and total energy `E = K + V_g + V_c` per unit span. For a localized wave the capillary extension of the gravity balance of [Starr1947](@cite) takes the following dimensionless form.

```math
(\mathrm{Fr}^2 - 1)\,M = 3 V_g + V_c.
```

With dimensional outputs use `(c² − gd)M = 3V_g + V_c`. The field `virial_residual` divides the absolute difference by `gd abs(M)`. Both sides are about 701606 J/m for the four-metre example. The separate horizontal scaling identity in [sec-formulation](@manual) has a different surface term. Persistent ripples invalidate the isolated-wave test.

For a localized wave the field `babenko_residual` measures the maximum absolute discrete equation error. The field `bernoulli_residual` measures the maximum absolute surface defect in `((u−c)² + w²)/2 + gη − (τ/ρ)κ_s − c²/2` divided by `gd`. Here `η` is physical elevation and `κ_s = η_xx/(1 + η_x²)^(3/2)` is signed curvature. Check all three defects and refine the grid. A small integral defect can coexist with a large local error.

## Estimate the tails and speed

For a decaying conformal tail `exp(−κ abs(ξ))` the linear relation is `(1 − Bo κ²) sin(κ)/κ = s cos(κ)`. For gravity this gives `tan(κ)/κ = Fr²`. The denominator matters in the printed equation discussed on the [capillary–gravity page](capillary-gravity.md). Use [`tail_decay_roots`](@ref) to distinguish real decay, oscillatory decay and radiation.

The heuristic `L = 17 ln(10)/Re(κ)` attenuates a unit exponential by seventeen decimal orders. At `Fr = 1.25` it yields about 39.03807 depths. The automatic Float64 length from [`default_domain_length`](@ref) is about 38.93805, using `(−ln eps + 3)/κ`. Neither rule bounds the discretization error.

For gentle gravity waves [`grimshaw_froude`](@ref) uses the cubic speed expansion of [Grimshaw1971](@cite). The ninth-order approximation [`fenton_froude`](@ref) follows [Fenton1972](@cite), pp. 262–263, and [Pennell1984](@cite), pp. 437–439. The manual derives the rational coefficients of the squared-speed series. The truncated series cannot locate the speed fold reliably.

## Interpret the convergence plot

The comparison curve at `a/d = 0.75` uses the long-wave profile of [Korteweg1895](@cite), p. 424, with a finite-amplitude width convention. For `h = a/d` and `r = x/d` the plotted profile is `h sech²(r √(3h/(1+h))/2)`. The factor `1/(1+h)` in the squared inverse width goes beyond leading order.

[Exact Euler solitary wave profiles compared with Korteweg–de Vries alongside Petviashvili and exact-Jacobian Newton residual histories at Fr = 1.25.](@drawing:solitary-convergence)

The fixed-point history uses `N = 4096`, `L ≈ 38.93805` and `q = 1`. Newton uses `N = 512`, `L = 36` and `q = 0.5` after seven preliminary fixed-point updates on a uniform grid. The first fixed-point entry precedes its update. Newton starts at index zero and omits the preliminary work. These curves illustrate convergence on different grids and do not compare runtime.

## Choose an iteration

The gravity iteration [`solve_petviashvili`](@ref) follows [Petviashvili1976](@cite). Set `A = s C − Id` and `N(η) = η Cη + C(η²)/2`. The package multiplies `A⁻¹N(η)` by the square of `⟨η,Aη⟩/⟨η,N(η)⟩`. The printed iterations in [Clamond2013](@cite), p. 36, and [Dutykh2013b](@cite), p. 90, use preconditioned equations inside the scalar products. The root is unchanged, but the normalization can differ.

For a prescribed relative height [`solve_petviashvili_amplitude`](@ref) uses `Fr² = 1 + 3V_g/M` in unit scales. Near a fold use [bordered continuation](continuation.md) or a Newton solve at fixed height. Convergence depends on the initial state and mesh.
