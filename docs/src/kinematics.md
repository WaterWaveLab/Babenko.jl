<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Subsurface kinematics and Stokes drift

Use the conformal map to evaluate a pressure probe on the bed, follow a particle or estimate its net displacement after a solitary wave passes.

## Evaluate a physical point

Supply physical `(x,z)` pairs to [`bulk_fields`](@ref) with `−d ⩽ z ⩽ η(x)`. The horizontal coordinate is relative to the moving centre. The velocity is measured in the laboratory. For a single probe use `only` on the returned vector.

```text
using Babenko
w = solitary_wave(froude = 1.25, N = 4096)
a = invariants(w).amplitude
point = (0.0, a - 1e-8 * w.depth)
f = only(bulk_fields(w, [point]; method = :conformal))
(f.velocity, f.acceleration, f.pressure, f.total_pressure)
```

The horizontal velocity is about 0.647966 and the dynamic pressure about 0.600028 in unit scales. For SI inputs `pressure` is the excess over hydrostatic pressure in Pa. The gauge pressure `total_pressure = pressure − ρgz` vanishes at a gravity free surface. At a capillary surface the gauge value is `−τκ_s` with the [signed curvature](formulation.md). The fields `potential` and `streamfunction` have units m²/s.

## Map the strip to the water

The call [`conformal_map`](@ref) takes dimensionless coordinates `ζ = α + iβ` with `−1 ⩽ β ⩽ 0`. Its fields `z`, `dz` and `d2z` are the dimensionless complex map `Z` and its first two derivatives. Physical position is `d Z`. For positive dimensionless wavenumbers the factors `exp(kβ)` and `exp(−k(β+2))` stay bounded on the strip. Computing the denominator as `-expm1(-2k)` avoids subtracting nearly equal numbers. The mean mode is handled separately.

Set `J = Z′` and `W = u − iw`. The laboratory velocity is `W = c(1 − 1/J)`. The material acceleration satisfies `a_x − i a_z = (conj(W) − c)c Z″/(d J³)`. The dynamic pressure is `ρ(cu − abs(W)²/2)`. These expressions use the isolated-wave flux. For persistent ripples the field evaluator uses the [calibrated strip flux](capillary-gravity.md) for velocity and pressure.

Choose `:conformal` for either boundary, acceleration and near-surface probes. On strongly clustered meshes compare `imag(conformal_map(w,0.0,0.0).z)` with `w.eta_half[1]` and refine before trusting the bulk projection. A resolved angular boundary alone does not guarantee resolved derivatives in the interior.

## Cross-check velocity near the crest

The option `:cauchy` uses the reflected boundary integral of [Dutykh2013b](@cite), pp. 89–90, Eq. (2.9) and the formulas that follow. The option `:cauchy_barycentric` uses Gaussian-windowed ratios to stabilize velocity, acceleration and complex potential near the free surface. A finite contour leaves an end correction. Use Cauchy sums as interior checks. At a source node the bare kernel has a pole. Use the conformal method on boundaries. Points above the surface or below the bed raise `DomainError`.

The following absolute velocity differences use `:conformal` on the same uniform `Fr = 1.25` grid as the comparator. The norm is Euclidean in units of `√(gd)`. The last row is the nearest recorded plot sample to the requested distance.

| Full N | Distance below crest in depths | Plain Cauchy | Barycentric |
|---:|---:|---:|---:|
| 2048 | 10⁻¹⁰ | 8.14 × 10⁷ | about 3 × 10⁻¹⁵ |
| 4096 | 10⁻¹⁰ | 4.07 × 10⁷ | about 1.05 × 10⁻¹³ |
| 4096 | 1.2087958 × 10⁻¹⁰ | [plainCauchyCrestErr](@number) | [baryCrestErr](@number) |

These numbers measure agreement on one discrete surface at a time. The velocity normalization gives no corresponding accuracy guarantee for the potential or differentiated sums. See [Tutorial 3](tutorial-kinematics.md) for a separate comparison of velocity, acceleration and pressure at three interior points.

[Interior speed contours with moving-frame streamlines under the Fr = 1.25 solitary wave and near-crest velocity error comparing plain Cauchy against Gaussian-windowed barycentric quadrature.](@drawing:subsurface-kinematics)

## Follow a particle

The functions [`streamline`](@ref) and [`streamlines`](@ref) follow constant `β₀` in the moving frame. The label `β₀ = −1` denotes the bed and zero denotes the surface. In physical time the particle satisfies `dα/dt = −c/(d abs(J)²)` at that level. The fourth-order Runge–Kutta solution [`particle_trajectory`](@ref) returns `t`, `x`, `z` and `streamline_level`. Its positions are in the laboratory frame.

For a localized wave [`stokes_drift`](@ref) gives the signed displacement per passage, in metres for SI inputs. The integral derived in [sec-kinematics](@manual) is

```math
\Delta x_S(\beta_0) = \mathrm{sign}(c)\,d \int_{-\infty}^{\infty} (\lvert Z'(\alpha + i\beta_0)\rvert^2 - x_{\alpha}(\alpha, \beta_0))\,d\alpha.
```

Here `x = Re(Z)` is dimensionless. Numerical quadrature uses `−L ⩽ α ⩽ L`. For persistent ripples a finite-interval integral has no isolated-wave passage interpretation. Reversing propagation reverses the displacement. The plotted profile compares 21 integral values with five Runge–Kutta markers using 500 steps from time −20 to 20. The displayed particle paths use every fourth sample of 600 steps from −18 to 18. Four evolve both coordinates. The surface marker evolves horizontally along the known surface.

[Laboratory-frame Lagrangian particle orbits at five undisturbed depths and depth profile of net Stokes drift comparing closed-form conformal integration with 2D RK4 particle tracking.](@drawing:stokes-drift)
