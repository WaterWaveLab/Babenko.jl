<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Turning-point continuation

A solitary wave can grow taller while slowing down, so specifying the speed alone can leave several possible crest heights.

## Choose a continuation parameter

For gravity waves write `u = η/d` for the dimensionless profile, `p = Fr²` and `A = C⁻¹`. The general [`babenko_problem`](@ref) returns a `WaveContinuation.ZeroProblem` for the raw residual, with analytical derivatives, a quadrature-weighted metric and monitors. The specialized gravity trace uses a crest-weighted metric and the left-preconditioned equation `F(u,p) = (p − u/2)u − A(u(1 + Cu)) = 0`.

At a simple speed fold the square derivative `F_u` has a one-dimensional nullspace. Let `φ` and `ψ` be right and left null vectors. The parameter column must satisfy `ψᵀ F_p = ψᵀ u ≠ 0` and the extra row `rᵀ` must satisfy `rᵀ φ ≠ 0`. For a fixed crest this requires `φ₁ ≠ 0`. See [Keller1986](@cite), p. 67, Lemma 4.9, [Govaerts1991](@cite) and [prop-bordered-regularity](@manual).

The leading high-frequency multiplier is `p − 2u`. A diagonal right preconditioner uses its reciprocal with a lower cutoff on the denominator. The GMRES iteration of [Saad1986](@cite) depends on the mesh, state, right side and tolerance. In a fixed-crest tangent test on 56 states at tolerance `2 × 10⁻⁹` the count ranged from 10 to 20.

## Trace the branch

The crest parameter of [Longuet-Higgins1974](@cite), p. 481, Eqs. (5.1) and (5.2), also used by [Tanaka1986](@cite), is `ω = 1 − q_c²/(gd)`. Here `q_c` is the dimensional speed relative to the crest. The gravity constraint `ω = 1 − p + 2a/d` agrees with that velocity diagnostic on a resolved solution.

The default [`trace_gravity_branch`](@ref) starts at `a/d = 0.05` and uses eight stages. Each row gives the values in a custom `stages` tuple in order. The step controls continuation arclength. The increment in `ω` varies.

| Target ω | Full N | Clustering q | Half-length L | Step |
|---:|---:|---:|---:|---:|
| 0.16 | 1152 | 1 | 110 | 0.05 |
| 0.45 | 1152 | 0.46 | 68 | 0.05 |
| 0.70 | 1280 | 0.20 | 46 | 0.04 |
| 0.84 | 1536 | 0.075 | 40 | 0.015 |
| 0.925 | 2048 | 0.04 | 40 | 0.009 |
| 0.975 | 3584 | 0.02 | 40 | 0.005 |
| 0.990 | 6144 | 0.009 | 40 | 0.002 |
| 0.9961 | 12288 | 0.004 | 40 | 0.0005 |

The measured trace has 56 states. A higher `start_amplitude` can skip stages, as in [Tutorial 2](tutorial-turning-points.md). The limit `max_steps` applies per stage. Check the last `omega` against the requested endpoint. A starting wave already at or above the target gives a single state.

The derivative of each observable along the tangent brackets extrema by sign changes. On the positive branch the speed derivative is `Fr′ = p′/(2Fr)`. The routine `WaveContinuation.locate_fold` refines the bracket on the graph of the observable against height, following [Moore1980](@cite) and [Govaerts2000](@cite). The curves show speed, energy and scaled impulse. Only the impulse is divided by 2.6 for display. The table also gives the two mass extrema.

[Gravity solitary wave Froude number, total energy, and scaled impulse versus Tanaka parameter omega locating all eight turning points.](@drawing:turning-points)

The animation plays 24 distinct computed profiles forward and back in continuation order. Its frames represent different steady waves and carry no physical time scale. The last smooth wave has `ω` equal to [maxOmega](@number) and `a/d` about [maxHeight](@number).

[Smooth steepening of the gravity solitary wave branch from gentle waves past the mass, impulse, energy, and speed turning points toward the limiting crest.](@animation:anim-branch-steepening)

[turningPointsTable](@table)

Doubling stage resolutions and reducing the steps by 20 percent preserved the six displayed decimal places. Some twelfth decimals changed. The first impulse, energy and speed maxima lie in the brackets below Table II of [Tanaka1986](@cite), p. 652. The oscillations in Table 7 of [Maklakov2002](@cite), p. 88, provide context for the later extrema. Table 8 on p. 89 estimates the limiting height as `a/d ≈ 0.8331990844`. The last sampled wave reaches about 99.76 percent of it. The eight events are those found on this interval. See [sec-continuation](@manual).

## Continue a capillary–gravity wave

Start [`trace_capillary_gravity_branch`](@ref) from a converged wave. Choose `parameter = :froude_sq` for `Fr²` at fixed Bond number or `:bond` for the Bond number at fixed signed speed. Use `direction = 1` or `−1` for the initial parameter direction. Specify `parameter_bounds = (lower, upper)` in that parameter, `step` for the initial arclength step and `max_steps` for the step budget. A parameter bound can end the trace before the step budget is spent. For a negative seed, increasing `Fr²` increases the magnitude of the speed. Inspect `br.froude`, `br.bond` and `br.turning_points.folds`. Each detected parameter fold has `kind = :LP`, a `point` with `state` and `parameter`, and a `bracket` of branch indices. Check `converged` and `residual`. An empty list means that no fold was detected on the computed segment.
