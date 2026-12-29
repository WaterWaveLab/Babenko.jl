<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Numerical evidence

A small equation residual shows how accurately a discrete problem was solved. Comparing grids tests whether the physical quantities have converged.

## Gravity benchmarks

The calculations use prescribed Froude numbers 1.066365888477383, 1.25 and 1.290941713543984, followed by a prescribed relative height of 0.815. The numerical method and published profiles are described in [Clamond2013](@cite) and [Dutykh2013b](@cite), pp. 93–96. The values below come from the present calculations.

[benchmarkTable](@table)

At `Fr = 1.25` the uniform 4096-node grid has `L ≈ 38.9380463943`. The computed height, mass and energy in unit scales are about 0.600027628283, 1.938859078365 and 0.792782049527. At 2048 nodes the height rounds to 0.600027628285. The [first example](index.md) tests the height within `10⁻¹⁰` and the virial defect below `10⁻¹³`.

The last column divides the absolute virial mismatch by `gd abs(M)`. A useful test at `a/d = 0.815` uses `N = 1024`, `L = 36` and `q = 0.04`. The virial defect is below `10⁻¹²`, yet the Bernoulli defect is about `3.49 × 10⁻⁶` and the velocity estimate of `ω` rounds to 0.958432. With `N = 3072`, `L = 40` and `q = 0.015`, [Tutorial 1](tutorial-solitary.md) obtains 0.958433 and verifies all three defects below `10⁻¹⁰`.

## Compare four precisions

The target at decimal `Fr = 1.066365888477383` is the independently computed crest `0.1382189387245734239592556073767537`. In table order the uniform grids `(N,L)` are approximately `(1024,31.87368)`, `(2048,65.69734)`, `(2048,130)` and `(4096,160)`. The arithmetic, representation of the input and grid all change. The column `ε_mach` is the type's reported spacing at one.

[Babenko residual, Starr virial residual, and amplitude error across Float32, Float64, Double64, and 192-bit BigFloat precision.](@drawing:precision-ladder)

[precisionTable](@table)

From Float32 to 192-bit BigFloat the Babenko residual falls by about 49.2 decimal orders and the virial residual by about 50.7. The final residuals are about `2.95 × 10⁻⁵⁵` and `1.18 × 10⁻⁵⁶` respectively. The table and plot report `max(absolute height difference, 10⁻³⁴)`. The final raw difference of about `1.70 × 10⁻³⁵` lies below this floor. The 34-place reference limits what this comparison can establish about the exact wave.

The Double64 run agrees in 29 consecutive decimal places, with an absolute difference of about `1.84 × 10⁻³⁰`. Passing a rounded Float64 speed into [`refine_precision`](@ref) preserves its input error. Parse the speed directly at the target precision as in [Tutorial 4](tutorial-capillary-gravity.md).

## Scope of the checks

The automated tests cover selected cases and three brackets. In a separate comparison of the first twelve rows of Table II in [Tanaka1986](@cite), p. 652, 47 of 48 entries agree at printed precision. At relative crest speed `q_c/abs(c) = 0.15` the computed impulse is 2.55864293 and the printed value is 2.55865. The three first-maxima brackets in the accompanying text hold. Table 8 of [Maklakov2002](@cite), p. 89, estimates the limits `Fr ≈ 1.2908904558` and `a/d ≈ 0.8331990844`. The [turning points](continuation.md) are numerical refinements on a finite branch.

The derivative tests compare analytical actions with centred real differences at scaled tolerance `10⁻⁹` and assembled matrices at `10⁻¹³`. The weighted symmetry tolerance is `10⁻¹¹`. A separate complex-step calculation following [Squire1998](@cite) uses `N = 64`, `L = 18`, `Fr² = 1.35` and step `10⁻²⁵`. Its maximum discrepancy was about `1.46 × 10⁻¹⁵`. The [operator checks](operators.md) give both multiplication orders for one specified vector.

The [kinematics comparison](kinematics.md) separates velocity at a fixed distance from the nearest sample in the plot. The [particle example](tutorial-kinematics.md) checks mid-depth displacement with two time integrations. See [sec-evidence](@manual) for the precision study and [the capillary examples](capillary-gravity.md) for the different diagnostics required by ripples.
