<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Verification matrix

Every mathematical claim, numerical method, and interface guarantee in
`Babenko.jl` is verified across nine automated test groups in `test/runtests.jl`
on both Julia 1.10 and Julia 1.13, complemented by an independent 100-digit
arbitrary-precision reference calculation and four assertion-checked tutorials.

| Domain | Independent standard | Test file | Achieved accuracy |
| :--- | :--- | :--- | :--- |
| Tail dispersion & radiation | Exact transcendental root & interval winding enclosures | `test/test_dispersion.jl` | `< 10⁻¹⁴` (`Float64`), `< 10⁻⁷⁴` (`BigFloat`) |
| Ninth-order Fenton speed | Twice-derived exact rational perturbation series | `test/test_dispersion.jl` | `< 10⁻³⁰` (`Double64`) |
| Conformal `C`, `C⁻¹`, & Möbius split | Exact Fourier eigenfunctions, Nyquist test, Woodbury identity | `test/test_operators.jl` | `< 10⁻¹⁴` on resolved test grids, exact self-adjointness |
| Analytical Fréchet Jacobians | Central differences (suite) & independent complex-step check (`Bo ⩾ 0`) | `test/test_operators.jl` | `< 10⁻¹³` (JVP vs matrix, self-adjointness) |
| Gravity benchmarks | Clamond & Dutykh (2013), Dutykh & Clamond (2014), independent 100-digit reference | `test/test_solvers.jl` | 12+ digits (`virial < 10⁻¹³`) |
| Turning-point branch | Tanaka (1986) Table II brackets & Maklakov (2002) limiting values | `test/test_continuation.jl` | All 8 extrema confirmed under stage refinement |
| Capillary–gravity waves | Clamond, Dutykh & Durán (2015); Dutykh et al. (2016); exact flux & virial laws | `test/test_capillary_gravity.jl` | Localized virial `< 10⁻¹²`; flux Bernoulli `< 10⁻¹⁰` |
| Subsurface kinematics & drift | Exact Möbius-disk conformal map vs Gaussian barycentric Cauchy & RK4 orbits | `test/test_kinematics.jl` | `< 10⁻¹³` velocity & potential at `a − 10⁻¹⁰ d`; `< 10⁻⁹` RK4 drift |
| Arbitrary precision ladder | Independent 34-digit reference table across `Float32` to 192-bit `BigFloat` | `test/test_precision.jl` | `< 10⁻²⁸` (`Double64`), `< 10⁻⁵⁵` (`BigFloat` virial) |
| `WaterWaveBase` & quality | Traits, symmetries, `escalate_precision`, `Aqua`, `ExplicitImports`, doctests | `test/test_interface.jl`, `test/test_quality.jl` | Zero warnings, zero stale imports |
