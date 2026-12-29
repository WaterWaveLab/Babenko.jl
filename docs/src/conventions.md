<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Conventions and units

Choose a depth, gravity and density once, then use physical coordinates for probes and dimensionless coordinates for the conformal grid.

## Coordinates, signs and scales

Take the still surface at `z = 0`, the bed at `z = −d` and the vertical axis positive upwards. The water lies in `−d ⩽ z ⩽ η(x)`. At time zero the symmetry centre is at `x = 0`. For a laboratory point `(X,z)` at time `t`, pass `(X − ct,z)` to [`bulk_fields`](@ref). Velocities are measured in the laboratory frame. The signed speed is `c = Fr √(gd)`, positive to the right.

Use metres, seconds and kilograms for SI data. Set `depth = d` in m, `gravity = g` in m/s², `density = ρ` in kg/m³ and either `surface_tension = τ` in N/m or `bond = Bo = τ/(ρgd²)`. The default scales are `d = g = ρ = 1` with `τ = 0`. Length, velocity, acceleration and pressure scales are `d`, `√(gd)`, `g` and `ρgd`. Excess mass, impulse and energy per unit span scale as `ρd²`, `ρd²√(gd)` and `ρgd³`.

The conformal strip uses dimensionless `ζ = α + iβ` with `−1 ⩽ β ⩽ 0`. On its top edge `α = ξ`. Multiply the real and imaginary parts of `conformal_map(w,α,β).z` by `w.depth` to obtain physical coordinates. The surface arrays `eta_half` and `xs_half` also use depth units. In the equations, `η` denotes elevation divided by depth unless SI units are specified.

[waves](@notation)

## Choose a wave parameter

For a right-moving gravity wave specify exactly one of `froude > 1`, physical `amplitude` with `0 < a/d < 0.8332` or `0 < omega < 1` in [`solitary_wave`](@ref). The lower-level `solve_petviashvili_amplitude`, the branch option `start_amplitude` and the amplitude target of `solve_newton` take the ratio `a/d`. The crest parameter `ω = 1 − q_c²/(gd) = 1 − Fr² + 2a/d` uses the dimensional relative crest speed `q_c`. For this gravity wave the dimensionless ratio `r_c = q_c/∣c∣` is returned as `crest_velocity_ratio`. The elevation identity and the stated range apply to gravity elevation waves only.

For [capillary–gravity waves](capillary-gravity.md) specify the signed Froude number. The elevation solver takes `abs(Fr) > 1` for `0 < Bo ⩽ 1/3`. Depression waves require `Bo > 1/3` and `0 < abs(Fr) < 1`. The field `invariants(w).amplitude` is the maximum sampled elevation. Use `wave_height` for the sampled maximum minus minimum, or `w.depth * minimum(w.eta_half)` for the signed trough elevation. The maximum of a localized depression can be nearly zero.

## Store and resample the surface

Choose even `N ⩾ 8`. The [`BabenkoGrid`](@ref) half-grid has `M = N/2 + 1` entries from `ξ = 0` through `L` inclusive. Here `M` counts samples. In the virial law it denotes excess mass. Index one is the symmetry centre, which may be a crest, a trough or a point between off-centre peaks. Symmetry fixes the horizontal phase.

The call `x, η = surface_nodes(w)` returns physical coordinates on the full period. Each abscissa is the mapped value `d x_s(ξ_j)`. The ordering omits the left endpoint, includes the right endpoint and puts the symmetry centre at Julia index `N ÷ 2`. Even a uniform conformal mesh generally gives uneven physical spacing. In the four-metre example `dL ≈ 155.7522 m` while the right endpoint is about `158.5310 m`.

For one full period on a uniform physical grid, omit one copy of the seam. The surface must be a single-valued graph.

```text
using Babenko
w = solitary_wave(froude = 1.25, depth = 4.0, gravity = 9.80665,
                  density = 1025.0, N = 4096)
X = w.depth * w.xs_half[end]
n = w.grid.N
grid = range(-X, X; length = n + 1)[1:end-1]
data = sample_uniform(w, collect(grid))
```

The returned fields `x` and `eta` are in m, `psi` is surface velocity potential in m²/s and `u` and `w` are horizontal and vertical velocities in m/s. The graph flux `flux = w − u η_x = −c η_x` in m/s uses the unnormalised normal. The bulk streamfunction is a separate field named `streamfunction`.

## Interoperate with WaterWaveBase

Construct `prob = BabenkoProblem(Float64; N = 4096)` and `w = solitary_wave(prob; froude = 1.25)` for the unit example. Both `residual(prob,w)` and `jacobian_action(prob,w,v)` return half-grid vectors. Supply a perturbation `v` of length `w.grid.M` in dimensionless elevation units. The [reference](reference.md) lists diagnostic and branch fields.

Use `apply_symmetry(prob, TimeReversal(), w)` to obtain a left-moving gravity wave. The symmetry `SpatialReflection()` also changes the sign of propagation for an even profile. The flag `capabilities(prob).time_reversible` is false because it refers to time integration. These steady states have no time stepper.

Use `escalate_precision(prob,w,S)` to convert both objects at fixed grid size, length and clustering. Narrowing raises `ArgumentError`. To recover accuracy by solving again, use [`refine_precision`](@ref) on a localized wave. See [Tutorial 4](tutorial-capillary-gravity.md) for the distinction.
