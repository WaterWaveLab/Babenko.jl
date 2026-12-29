<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Capillary–gravity waves and published comparisons

A small ripple can decay too slowly to see a change of sign, or it can persist indefinitely. The distinction determines which checks are meaningful.

## Decide whether the tail decays

Set `b = Bo = τ/(ρgd²)` and `s = Fr²`. The sign of `Fr` sets propagation direction. Compare profiles at equal speed magnitudes and retain the sign for velocities and impulse. For the physical families see [Dias1999](@cite), [Vanden-Broeck2010](@cite), [Clamond2015a](@cite) and [Dutykh2016a](@cite).

For a depression with `b > 1/3` and `0 < s < 1` the transition depends on speed. Define `B_s(t) = (1 − s√t cot(√t))/t`. The threshold `b_c(s)` is its minimum over `0 < t < π²`. At the minimum `B_s′(t) = 0` and `B_s″(t) > 0`. Above the threshold the leading decay exponent is real. At equality two roots coincide. Below it a complex conjugate pair gives damped oscillations. Evaluating at `t = π²/4` gives the upper bound `b_c(s) ⩽ 4/π²`. At `s = 0.49` the threshold is about 0.362009501, so `b = 0.40` gives real decay and `b = 0.36` gives oscillations.

The function [`tail_decay_roots`](@ref) reports `kappa`, `oscillatory` and `radiation_wavenumber` for supported cases. The minimum criterion distinguishes two closely spaced real roots that a uniform scan could miss. The routine accepts `0 ⩽ b ⩽ 1/3` with `s > 1` and `b > 1/3` with `0 < s < 1`. Other pairs raise `ArgumentError`.

For a generalized wave with `0 < b < 1/3` and `s > 1` the positive linear radiation wavenumber solves `P_b(k) = (1/k + b k)tanh(k) = s`. The crossing is on the increasing branch with `P_b′(k) > 0`. The returned `kappa` is a gravity-based length estimate for the core. The ripple persists. Its amplitude and phase depend on the computational interval.

## Compare depression profiles

At `Bo = 0.46` and `Fr = −0.6` the sampled height is [cgDepHeight](@number) depths. The 512-node calculation in [Tutorial 4](tutorial-capillary-gravity.md) gives a virial defect below `10⁻¹³`. A zero printed in one floating-point run indicates cancellation. The height and energy are measurements here. Figure 2 of [Dutykh2016a](@cite), p. 5, uses `Bo = 0.45`.

At `Bo = 0.36` and `Fr = −0.7` the leading pair is `κ ≈ 2.024829 ± 0.099184i`. The distance `π/(2 abs(Im κ)) ≈ 15.84` depths is a quarter-period. The envelope there is only about `1.18 × 10⁻¹⁴` of its initial value. The half-period or successive-zero spacing is about 31.67 depths. The first zero depends on phase. At `Bo = 0.34` and `Fr = −0.75` the positive flank reaches about `1.459 × 10⁻⁶` depths. A logarithmic plot of magnitudes hides the sign and omits values below its cutoff.

[Capillary–gravity depression solitary wave profiles and semilog tail slopes resolving the Bond-number and oscillatory-decay errata in Figures 3 and 5 of Dutykh, Clamond, and Durán (2016).](@drawing:depression-waves)

## Distinguish three ripple wavenumbers

The example at `Fr = 1.2` and `Bo = 0.25` uses `N = 1024` and `L = 17 ln(10)/tail_decay_rate(1.2) ≈ 42.146317`. The sampled height [gswHeight](@number) depends on that box. Using the automatic interval with 1024 nodes gives about 0.387187. To refine the same solution, keep `L` fixed, transfer the profile with [`regrid_even`](@ref) and correct it with [`solve_newton`](@ref). The sampled heights at 2048 and 4096 nodes are about 0.387948 and 0.387959. On the same 8192-node grid the first two interpolated profiles both give about 0.387971. An unseeded fine solve can fail or select a different solution.

The vertical reference line marks the linear prediction `k_rad` of [gswRadK](@number), corresponding to a wavelength of about 1.2686 nominal depths. The largest nonzero Fourier coefficient is mode 65 at `65π/L ≈ 4.8451` in the conformal coordinate. Fitting the tail in physical distance gives about `4.7929` in inverse nominal depths. The spectral peak is near the reference line and distinct from it.

[Generalized solitary wave profile at Fr = 1.2 and Bo = 0.25 together with its Fourier spectrum peaking sharply at the linear radiation wavenumber.](@drawing:generalized-wave)

## Recalibrate flux before interpreting pressure

For persistent ripples, `Fr²` is the nominal Bernoulli parameter. The squared flux factor `Q²` must be recovered independently. In nominal depth units evaluate `(s − 2η + 2bκ_s) abs(Z′)²` along the surface, where `κ_s` is signed curvature. Its half-grid mean is about 1.42739622 for this wave. Use that mean in the relative speed squared `Q²/abs(Z′)²`. The fields of `invariants(wave)` distinguish nominal `speed = 1.2` from `flux_speed ≈ 1.194736884` in unit scales. At 2048 nodes `raw_bernoulli_residual` is about 0.01265 with nominal flux, whereas the corrected `bernoulli_residual` falls below `10⁻¹⁰`. At 1024 nodes the corrected defect is still about `6.45 × 10⁻⁶`.

A fit using 18 harmonics for `x/d₀ > 25` gives `d∞/d₀ ≈ 1.028575`, `Fr∞ ≈ 1.159497` and `Bo∞ ≈ 0.236302` in the recalibrated far field. Here the signed Froude number uses the square root of the mean squared relative surface speed divided by `√(gd∞)`, with the sign of propagation. A speed based on zero mean discharge uses a different frame. Excess integrals depend on the cell and `virial_residual` returns `NaN`. See [sec-capillary-gravity](@manual). The method and recalibration follow [Clamond2015a](@cite), pp. 674–675. Its examples use other parameters.

## Read the published comparisons

The gravity exponent satisfies `tan(κd)/(κd) = Fr²` for dimensional `κ`. Equation (3.1b) of [Clamond2013](@cite), p. 36, prints a product. Equation (3.3) of [Dutykh2013b](@cite), p. 90, gives the quotient, whose long-wave limit is one.

The small crest printed on p. 93 of [Dutykh2013b](@cite) contains adjacent copies of `2457`. At the exact decimal speed `1.066365888477383` independent numerical solutions give `0.1382189387245734239592556073767537` to 34 decimal places. Removing one copy brings the printed value within `1.56 × 10⁻³⁰` of the calculation. The agreement suggests a transcription error.

The left panel of Figure 3 in [Dutykh2016a](@cite), p. 5, plots signed elevations on linear axes at speed magnitude 0.6. The caption and reported decay rate of 1.414 agree with `Bo = 0.46`. Three digitized markers agree within one percent with `Bo = 0.40`. The corresponding magnitudes at 0.46 are about ten to sixteen times larger.

The fitted slope of about −1.767 in Figure 5 of the same paper, p. 7, can describe part of the oscillating tail at `Bo = 0.36` and speed magnitude 0.7. The log slope of a damped cosine varies with phase. Its envelope slope is about −2.024829. A fit over a finite interval cannot establish a real asymptotic exponent.
