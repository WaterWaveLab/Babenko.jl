<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 4. Resolve capillary tails and refine precision

Learn when small waves on the flanks die away, when to preserve the computational interval and how to distinguish conversion from a more accurate solve.

Run all five parts in order in a fresh session. Install `DoubleFloats` alongside `Babenko` and `WaterWaveBase` as shown in the [installation guide](index.md). The first four parts use unit depth, gravity and density.

## Predict the tails

The dispersion relation in [Dutykh2016a](@cite), p. 3, Eq. (2.8), separates decaying modes from radiation. For subcritical depressions compare `Bo` with the speed-dependent minimum `b_c(Fr²)` defined on the [capillary–gravity page](capillary-gravity.md). At `Fr = −0.7` the threshold is about 0.362009501. The pair at `Bo = 0.36` is complex. At `Fr = 1.2` and `Bo = 0.25` the positive radiation wavenumber is a linear prediction.

[tut_capillary_gravity-1](@example)

## Check a localized depression

Use 512 nodes for `Bo = 0.46` and `Fr = −0.6`. The symmetry centre is a trough. Read `wave_height` to obtain the difference between the highest and lowest samples, about [cgDepHeight](@number) depths. Excess mass is negative and surface energy positive. The tests allow `10⁻⁶` in height and capillary energy and require a virial defect below `10⁻¹³`. These are numerical results for this case.

[tut_capillary_gravity-2](@example)

## Look for a sign change

The gravity-only iteration rejects positive surface tension with `ArgumentError`. Switch to the automatic solver. At `Bo = 0.36` and `Fr = −0.7` the quarter-period `π/(2 abs(Im κ))` is about 15.84 depths. The half-period `π/abs(Im κ)` is about 31.67 depths. The envelope is already near `10⁻¹⁴` at the quarter-period, so no positive lobe is reliably visible. The first zero also depends on phase.

At `Bo = 0.34` and `Fr = −0.75` a positive flank of about `1.459 × 10⁻⁶` depths is visible. Both speed and surface tension changed. See [sec-capillary-gravity](@manual).

[tut_capillary_gravity-3](@example)

[The square and triangle lie in the band of oscillatory decay. At a Bond number of 0.34 the surface rises 1.459 millionths of a depth above still water, about six depths from the trough.](@drawing:tut_cg_tails_regime)

## Refine a ripple train and two gravity waves

For the generalized wave keep `L ≈ 42.146317` fixed. Use `regrid_even` to transfer the 1024-node profile to 2048 nodes and seed `solve_newton` with it. The sampled height changes from about 0.387822 to 0.387948. The tolerance on each height is `5 × 10⁻⁶`. On the same dense grid the two interpolated heights agree within `10⁻⁷`. The localized virial check returns `NaN`. The package recalibrates the flux. Compare `raw_bernoulli_residual` with `bernoulli_residual` at both resolutions. Recover the mean depth before interpreting the far-field speed, as discussed by [Clamond2015a](@cite), pp. 674–675.

The linear wavenumber is about [gswRadK](@number). The dominant nonzero conformal mode lies at 4.8451, while a physical tail fit gives about 4.7929 in inverse nominal depths. The three values refer to different measurements.

For a localized gravity wave at the binary-exact speed 1.125, `refine_precision` widens the interval and solves again on 1024 nodes. For the separate decimal input `1.066365888477383`, construct the speed directly from a string in Double64. Use `N = 2048` and `L = 130`. The [precision study](evidence.md) supplies a 34-place comparison value. The measured difference was about `1.84 × 10⁻³⁰`, with 29 matching decimal places. The code counts matching leading digits and checks absolute error below `10⁻²⁸`.

[tut_capillary_gravity-4](@example)

Use the translation convention of `bulk_fields`. The depression moves at `−0.6` in depth units. For the generalized wave at nominal `Fr = 1.2`, use the recalibrated `flux_speed ≈ 1.19474` on 2048 nodes.

[The depression travels left and returns to still water on both flanks. The generalized wave travels right with persistent ripples. The curves show separate experiments.](@animation:tut_cg_transition)

## Convert a physical wave without solving again

Set depth to 4 mm, surface tension to 0.0728 N/m and density to 1000 kg/m³. The Bond number is about 0.464 and the trough elevation about −2.523 mm. The call `escalate_precision` converts both problem and state on the existing grid. It preserves the accuracy of the existing data. See [sec-evidence](@manual) for the effect of input precision.

[tut_capillary_gravity-5](@example)

For the gravity crest compare both precisions on the same grid with `N = 2048` and `L = 130`. Float64 stores about 15 significant decimal digits. The computed height matches the first 13 places after the decimal point in this run.

[The ripple profiles nearly coincide. Correcting the flux reveals the gain from refinement. The gravity crest agrees in 13 and 29 decimal places. The physical depression reaches 2.523 mm below still water.](@drawing:tut_cg_gsw_precision)
