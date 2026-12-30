<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 2. Trace the gravity branch through its speed folds

Find where mass, impulse, energy and speed turn, then compute two waves with the same speed despite their different heights.

Run all five parts in order in a fresh session with `Babenko` and `WaterWaveBase`. Use unit depth, gravity and density throughout. The [continuation page](continuation.md) gives the full grid schedule.

## Predict the first maxima

At `a/d = 0.796` the ninth-order expression of [Fenton1972](@cite) and [Pennell1984](@cite) predicts `Fr ≈ 1.303185`. This extrapolation already exceeds the computed maximum. The first impulse, energy and speed brackets come from the text below Table II of [Tanaka1986](@cite), p. 652. The parameter `ω = 1 − Fr² + 2a/d` follows [Longuet-Higgins1974](@cite), p. 481, Eqs. (5.1) and (5.2).

[tut_turning_points-1](@example)

## Compare two prescribed crest parameters

Choose `ω = 0.90` before the speed maximum and `ω = 0.98333` after it. Both solves use `L = 40`. The first uses `N = 2048` and `q = 0.04`, the second `N = 1536` and `q = 0.015`. The second printout gives squared speed. Its checks allow `3 × 10⁻⁵` in squared speed and `3 × 10⁻⁴` in energy.

[tut_turning_points-2](@example)

## Change only the mesh

Hold `L = 40` and the target `ω = 0.90` fixed. Compare the two 512-node grids to the first solution in Part 2. The map of [Lushnikov2017](@cite) concentrates points near the crest. See [sec-operators](@manual).

[tut_turning_points-3](@example)

The absolute height error falls from about 0.00538 to `7.83 × 10⁻⁸`, an estimated factor of 68700 or 4.84 decimal orders. The clustered 512-node Bernoulli defect is still about `2.27 × 10⁻⁵`. A good height estimate alone is insufficient for pressure calculations.

[Only one uniform node falls in the crest window. The clustered nodes follow the reference profile, yet the Bernoulli defect remains much larger than the height error.](@drawing:tut_tp_mobius_zoom)

## Refine the eight extrema

Starting at `a/d = 0.35` skips the first stage of the default schedule. The returned `turning_points` groups events by observable. Check that each has one maximum followed by one minimum, that all eight are ordered in `ω` and that the three published brackets hold. The [continuation page](continuation.md) explains the refinement.

[tut_turning_points-4](@example)

The final height is about 99.76 percent of the limiting estimate 0.8331990844 in [Maklakov2002](@cite), p. 89, Table 8. The computation stops at a smooth wave. The 120-degree argument in [Stokes1880a](@cite), p. 227, assumes a limiting corner. See [sec-continuation](@manual).

The animation marks the maximum and minimum of each quantity. The right panels spread out the final turns by plotting the logarithm of the gap `1 − ω`. Each frame represents a separate steady solution.

[Successive steady waves sharpen as the crest parameter increases. The dashed curve shows the initial wave. The upper guide shows the limiting angle of 120° at equal axis scales. The energy maximum precedes the speed maximum, and the final crest remains smooth.](@animation:tut_tp_folds)

## Compare waves at the same speed

Take the full speed of the last wave at `ω = 0.9961` and solve at that speed on the lower branch with `N = 2048`, `L = 40` and `q = 0.10`. The two Froude numbers agree within `10⁻¹²` and round to 1.290850758. The heights round to 0.757797 and 0.831198. The taller wave carries less energy. These steady calculations give no stability test.

[tut_turning_points-5](@example)

[The two waves travel at the same speed. The taller wave narrows on both flanks and carries less mass, impulse and energy. The dimensionless energy falls from 1.0003 for the lower wave to 0.9723 for the taller one.](@drawing:tut_tp_twin_waves)
