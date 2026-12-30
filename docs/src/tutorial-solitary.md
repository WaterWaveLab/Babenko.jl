<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 1. Compute a gravity wave and resample it

Estimate the height of a solitary wave, test that estimate against the nonlinear solution and prepare the result for a coastal calculation.

Run the five parts in order in a fresh Julia session with `Babenko` and `WaterWaveBase`. The [installation guide](index.md) sets up that environment. The first four parts use `d = g = ρ = 1`.

## Predict the crest and tail

At `Fr = 1.25` the squared-speed long-wave estimate gives `a/d ≈ Fr² − 1 = 0.5625`. Using the first-order speed relation instead gives `2(Fr − 1) = 0.5`. Both agree at leading order as the amplitude vanishes. The squared hyperbolic secant profile of [Korteweg1895](@cite), p. 424, motivates the estimate. The [formulation page](formulation.md) also compares waves with a finite-amplitude correction to the width.

The dimensionless decay rate solves `tan(κ)/κ = Fr²`. Use the quotient in [Dutykh2013b](@cite), p. 90, Eq. (3.3). The product in [Clamond2013](@cite), p. 36, Eq. (3.1b), is a misprint. At trial height 0.60 compare the cubic and ninth-order speed estimates from [Grimshaw1971](@cite) and [Fenton1972](@cite). See [sec-formulation](@manual).

[tut_solitary-1](@example)

## Solve at fixed speed

Use the iteration of [Petviashvili1976](@cite) with 4096 uniform conformal nodes and automatic `L ≈ 38.93805`. The reference run gave `a/d ≈` [fr125Amp](@number). The code checks the height within `10⁻¹⁰`, the Babenko and Bernoulli defects below `10⁻¹⁰` and the virial defect of [Starr1947](@cite) below `10⁻¹³`.

[tut_solitary-2](@example)

The squared-speed estimate falls short by 6.25 percent. The linear speed estimate falls short by about 16.67 percent. The denominator in each comparison is the computed Euler height.

For this comparison use the leading KdV exponent `√(3a/d)` for each trial height. The circles use the exact exponent `κ` with the computed elevation at `x/d = 8` as the starting value.

[The squared and linear speed estimates fall short by 6.25 and 16.67 percent, respectively. The circles follow the Euler tail from eight depths out. The dashed curve decays too quickly.](@drawing:tut_solitary_kdv_vs_euler)

## Try a speed beyond the first maximum

The speed maximum lies near `Fr = 1.294211`, consistent with the bracket in [Tanaka1986](@cite), p. 652. At 1.30 the fixed-speed attempt on 512 nodes raises `BabenkoConvergenceError` within a budget of 500 iterations. This tests the solver's failure signal. The branch trace supplies the evidence for a fold.

[tut_solitary-3](@example)

## Prescribe height and resample the first wave

First prescribe `a/d = 0.815` with `N = 3072`, `L = 40` and `clustering = 0.015`. The bordered Newton solve gives `Fr ≈ 1.292891` and `ω ≈ 0.958433` past the first speed maximum. All three defects must be below `10⁻¹⁰`. See [sec-continuation](@manual).

Then return to `sol_wave`, the original `Fr = 1.25` wave. Sample the physical window from −12 to 12 depths on 257 equally spaced points. At index 129 the height must agree within `10⁻¹²` and the absolute graph flux must be below `10⁻¹³`.

[tut_solitary-4](@example)

## Convert the benchmark to SI units

With depth 4 m, gravity 9.80665 m/s² and density 1025 kg/m³, expect a crest about 2.4001 m high, phase speed 7.8289 m/s and energy 510.01 kJ/m of span. Check that the crest scales with depth, the spectral tail is below `10⁻¹⁴` and the virial defect is below `10⁻¹³`.

[tut_solitary-5](@example)

[The circles sample the lower wave at uniform physical spacing. The steeper wave lies past the speed maximum. In four metres of water the lower wave rises 2.4001 m above still water.](@drawing:tut_solitary_steep_si)

At fixed speed the crests would stay together. To test a speed prediction, take the estimated height of 2.25 m as input to `kdv_amplitude_profile`. Its KdV shape uses the decay rate at the cubic squared-speed estimate of [Grimshaw1971](@cite), p. 614. The resulting speed is 7.7699 m/s.

[The close-up follows the Euler crest. The lower crest starts at the same position and trails by 0.71 m after twelve seconds.](@animation:tut_solitary_travel)

For a full periodic input use the mapped physical span in [conventions and units](conventions.md). The conformal length `17 ln(10)/κ` estimates attenuation in depth units. It does not set the physical endpoints. Increase the interval and recheck the solution if periodic images matter.
