<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Models

Choose a gravity wave to study a single crest, add surface tension for a depression or ripple train, and use the bulk model to predict a sensor reading.

All four descriptions assume steady, two-dimensional, inviscid, incompressible and irrotational flow over a flat impermeable bed. The still-water depth is `d`, density `ρ` and gravitational acceleration `g`. The dimensional surface tension is `τ = Bo ρgd²`. See [sec-models](@manual) for the catalogue.

[babenko-gravity](@model)

For a steep wave compare the [formulation](formulation.md), [mesh choice](operators.md) and [continuation method](continuation.md). A single speed can correspond to several heights.

[babenko-capillary-gravity](@model)

The calculation draws on [sec-formulation](@manual), [sec-operators](@manual) and [sec-capillary-gravity](@manual). The [capillary–gravity guide](capillary-gravity.md) distinguishes a localized trough from persistent waves and explains how to recover the mean depth and flux.

[babenko-dispersion](@model)

For `Bo > 1/3` and `0 < Fr² < 1` compare `Bo` with `b_c(Fr²)`. Decay is oscillatory below this curve, with a double root at equality. For generalized waves distinguish the linear radiation prediction from the measured ripple wavelength.

[babenko-kinematics](@model)

For pressures at the free surface or bed choose `method = :conformal`. Use the [kinematics guide](kinematics.md) to convert movement along a streamline into signed displacement in the laboratory.

## Check the calculation

For isolated waves compare the discrete residual, the local Bernoulli defect and the dimensional balance `(c² − gd)M = 3V_g + V_c`. Increase the resolution and check the quantity of interest. For ripples refine a seeded solution in the same box. The isolated-wave virial diagnostic is undefined.

The [numerical evidence](evidence.md) distinguishes the automated tests from separate high-precision comparisons. The three brackets below Table II in [Tanaka1986](@cite), p. 652, constrain the first impulse, energy and speed maxima. The limiting values in [Maklakov2002](@cite), p. 89, Table 8, provide a scale for the last computed crest. See [sec-evidence](@manual) for details.
