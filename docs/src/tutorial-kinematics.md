<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 3. Measure velocity, pressure and Stokes drift

Check a submerged pressure probe, see how close to the surface a velocity comparison remains reliable and follow a particle during wave passage.

Run the five parts in order in a fresh session with `Babenko` and `WaterWaveBase`. The first four use a unit-scale gravity wave with `Fr = 1.25`, `N = 2048`, `L ≈ 38.93805` and uniform conformal spacing.

## Estimate the fluid velocity under the crest

Depth averaging gives `Fr a/(1+a) ≈ 0.468763` in unit scales. The computed crest velocity is about 0.647966. At the gravity surface the gauge pressure vanishes, so the dynamic excess over the still-water hydrostatic value is `ρga`.

[tut_kinematics-1](@example)

## Check three interior points

Compare the conformal map with the reflected Cauchy integral of [Dutykh2013b](@cite), pp. 89–90, and its Gaussian-windowed barycentric variant. Check the maximum Euclidean differences in velocity and material acceleration and the maximum absolute difference in dynamic pressure. All three must fall below `10⁻¹³` for each comparison on these points.

[tut_kinematics-2](@example)

The pressure excess at half depth under the crest is about 0.43050864. The comparison tests three locations and gives no uniform error bound near the surface.

## Move the probe to within a tiny fraction of a depth

Place the probe exactly `10⁻¹⁰ d` below the computed crest on this 2048-node grid. The plain Cauchy velocity differs by about `8.14 × 10⁷` from the conformal result. The barycentric velocity differs by less than `10⁻¹³`. This check concerns velocity only. Use `:conformal` for acceleration and boundary values.

[tut_kinematics-3](@example)

[Under the crest the horizontal velocity reaches 0.6480 against a depth average of 0.4688. The vertical velocity vanishes by symmetry. As the gap closes, only the plain Cauchy integral loses accuracy.](@drawing:tut_kin_cauchy_probe)

The second probe is `0.05 d` above the crest. Both `:conformal` and `:cauchy_barycentric` must raise `DomainError`. The [kinematics plot](kinematics.md) uses 4096 nodes and a logarithmic sequence of distances. Its closest sample to this target is at `1.2087958 × 10⁻¹⁰ d`.

## Compare the displacement with two particle integrations

The closed-form integral in [sec-kinematics](@manual) gives a signed displacement in depth units here. Reversing the wave reverses that displacement. The surface and bed values are about [fr125DriftSurface](@number) and [fr125DriftBed](@number). The mid-depth value is about 1.87420331.

At mid-depth compare the integral with 1600 scalar steps from time −28 to 28 and 400 two-dimensional Runge–Kutta steps from −20 to 20. The respective absolute tolerances are `10⁻⁸` and `10⁻⁶`. Shift the laboratory abscissa by `−ct` before evaluating the steady field. The separate [drift comparison](kinematics.md) uses 500 steps for its Runge–Kutta markers.

[tut_kinematics-4](@example)

Follow five levels from the surface to the bed with 2800 steps over the same interval from −28 to 28. Each final displacement agrees with its drift integral within `10⁻⁸ d`. The four views show the central passage.

[Five particles start in one vertical column. The tracks record past positions as the crest moves right. The surface particle advances 2.415 depths and the bed particle 1.790 depths.](@animation:tut_kin_drift)

## Evaluate a coastal bed sensor

Set the depth to 6 m and `Fr = 1.20`. The point `(0,−6)` lies on the bed below the crest. The result is about 20.753 kPa above hydrostatic pressure and 2.5538 m/s horizontally. The level `−0.5` is dimensionless and corresponds to an undisturbed depth of 3 m. Its maximum rise is about 1.1959 m.

[tut_kinematics-5](@example)

[The dashed streamline rises 1.1959 m from its initial depth of 3 m. Directly below it the bed pressure excess and horizontal velocity peak together. The vertical velocity stays zero along the bed.](@drawing:tut_kin_coastal_bed)
