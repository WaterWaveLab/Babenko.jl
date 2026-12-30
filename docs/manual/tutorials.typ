// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set par(leading: 0.46em)
#pagebreak(weak: true)
= Four worked tutorials <sec-tutorials>

Each example starts with a physical prediction and a way to test it. Run the five blocks of a tutorial in order in the same Julia session. The examples use `Babenko` and `WaterWaveBase`. The last also uses `DoubleFloats`.

== From a long-wave estimate to a dimensional wave <sec-tut-solitary>

*Predict the crest and tail.* At $"Fr"=1.25$ take the squared-speed approximation $a/d approx "Fr"^2-1=0.5625$. The leading speed law alone gives $2("Fr"-1)=0.5$. The two choices agree to first order, as discussed with @fig-solitary-convergence. Check the gravity exponent from $tan kappa="Fr"^2 kappa$ (@sec-erratum-gravity). The expansions of @Grimshaw1971 and @Fenton1972 give two speed estimates for a prescribed crest.

#example("tut_solitary-1")

*Check the estimate against the Euler wave.* The iteration of @Petviashvili1976 gives $a/d=#number("fr125Amp")$. The squared-speed estimate is low by about $6.25%$ of the computed height. Check the virial identity of @Starr1947 independently.

#example("tut_solitary-2")

For this comparison use the leading KdV exponent $sqrt(3a/d)$ for each trial height. The circles use the exact exponent $kappa$ with the computed elevation at $x/d=8$ as the starting value.

#drawing("tut_solitary_kdv_vs_euler", placement: none, width: 98%, caption: [The squared and linear speed estimates fall short by 6.25 and 16.67 percent, respectively. The circles follow the Euler tail from eight depths out. The dashed curve decays too quickly.]) <fig-tut_solitary_kdv_vs_euler>

*Find the limit of a fixed-speed solve.* The trial at $"Fr"=1.30$ lies beyond the first speed maximum of @tab-turning-points. The failed iteration illustrates the limitation of this solver. A failure alone cannot prove nonexistence.

#example("tut_solitary-3")

*Prescribe the height and sample the reference wave.* The wave at $a/d=0.815$ lies past the first speed fold. Compare its speed and crest parameter with @tab-benchmarks. The separate sampling check uses `sol_wave`, the $"Fr"=1.25$ solution. Its 257 physical points include the crest at index 129, where symmetry gives zero flux by @eq-ev-flux.

#example("tut_solitary-4")

*Return to the four-metre channel.* Check that the speed, height and energy per unit span scale with $sqrt(g d)$, $d$ and $rho g d^3$, respectively.

#example("tut_solitary-5")

#drawing("tut_solitary_steep_si", placement: none, width: 98%, caption: [The circles sample the lower wave at uniform physical spacing. The steeper wave lies past the speed maximum. In four metres of water the lower wave rises 2.4001 m above still water.]) <fig-tut_solitary_steep_si>

#pagebreak(weak: true)
At fixed speed the crests would stay together. To test a speed prediction, take the estimated height of 2.25 m as input to `kdv_amplitude_profile`. Its KdV shape uses the decay rate at the cubic squared-speed estimate of #cite(<Grimshaw1971>, supplement: [p. 614]). The resulting speed is 7.7699 m/s.

#animation("tut_solitary_travel", placement: none, width: 98%, caption: [The close-up follows the Euler crest. The lower crest starts at the same position and trails by 0.71 m after twelve seconds. (Animated on the online tutorial page.)]) <fig-tut_solitary_travel>

Before initialising a wave tank, compare the spectral tail, the virial defect and the pointwise Bernoulli defect on two grids. A target $L=17 ln(10)/kappa$ estimates a dimensionless conformal half-length. Increasing it reduces interaction with periodic images. The physical half-width is $d x_s (L)$.

#pagebreak(weak: true)
== Following the first eight turning points <sec-tut-turning-points>

*Estimate the fastest speed.* Use @eq-fenton near $a/d=0.796$ as a first estimate. Compare the computed extrema with the numerical brackets below Table II of #cite(<Tanaka1986>, supplement: [p. 652]). The series has no error bound at this height.

#example("tut_turning_points-1")

*Compare waves on either side of the speed fold.* The second wave has the taller crest and lower energy. Its target $omega=0.98333$ differs slightly from the $0.983$ used in @fig-mobius-efficiency.

#example("tut_turning_points-2")

*Hold the node count fixed.* At $N=512$ and $omega=0.90$, compare with $N=2048$, $q=0.04$ on the same interval. The uniform error exceeds $0.005$. The change of angle of @Lushnikov2017 with $q=0.08$ brings it below $10^(-7)$, a gain of nearly five orders of magnitude.

#example("tut_turning_points-3")

#drawing("tut_tp_mobius_zoom", placement: none, width: 98%, caption: [Only one uniform node falls in the crest window. The clustered nodes follow the reference profile, yet the Bernoulli defect remains much larger than the height error.]) <fig-tut_tp_mobius_zoom>

*Locate extrema of four observables.* The trace starts at $a/d=0.35$ and skips the first stage of @sec-cont-schedule. Compare the ordering in the two groups of extrema with @tab-turning-points.

#example("tut_turning_points-4")

#pagebreak(weak: true)
The limiting angle follows #cite(<Stokes1880a>, supplement: [p. 227]). The animation marks the maximum and minimum of each quantity. The right panels spread out the final turns by plotting the logarithm of the gap $1-omega$. Each frame represents a separate steady solution.

#animation("tut_tp_folds", placement: none, width: 98%, caption: [Successive steady waves sharpen as the crest parameter increases. The dashed curve shows the initial wave. The upper guide shows the limiting angle of 120° at equal axis scales. The energy maximum precedes the speed maximum, and the final crest remains smooth. (Animated on the online tutorial page.)]) <fig-tut_tp_folds>

#pagebreak(weak: true)
*Hold speed fixed.* Use the last wave’s unrounded speed to find a lower wave. Heights and energies distinguish the solutions even when the speeds agree.

#example("tut_turning_points-5")

#drawing("tut_tp_twin_waves", placement: none, width: 98%, caption: [The two waves travel at the same speed. The taller wave narrows on both flanks and carries less mass, impulse and energy. The dimensionless energy falls from 1.0003 for the lower wave to 0.9723 for the taller one.]) <fig-tut_tp_twin_waves>

#pagebreak(weak: true)
== Velocity, pressure and particle drift <sec-tut-kinematics>

*Compare a depth average with the surface speed.* At $"Fr"=1.25$ the depth-average estimate at the crest is about $0.469 sqrt(g d)$. Compare it with the surface velocity on a uniform grid of 2048 points and $L approx 38.93805$. The gauge pressure on the gravity surface is zero. The excess over still-water pressure there is $rho g a$.

#example("tut_kinematics-1")

*Check the interior.* Compare velocity, acceleration and dynamic pressure at three specified points with the reflected Cauchy integral of @Dutykh2013b and the Gaussian ratio of @sec-barycentric. The tolerance below applies to these three points in depth units.

#example("tut_kinematics-2")

*Move the target towards the crest.* At exactly $10^(-10)d$ below this 2048-node crest the plain velocity difference is about $8.14 times 10^7$. The regularised value stays close to the strip result. The grid in @fig-subsurface-kinematics has twice as many nodes. Check separately that points above the surface are rejected.

#example("tut_kinematics-3")

#drawing("tut_kin_cauchy_probe", placement: none, width: 98%, caption: [Under the crest the horizontal velocity reaches 0.6480 against a depth average of 0.4688. The vertical velocity vanishes by symmetry. As the gap closes, only the plain Cauchy integral loses accuracy.]) <fig-tut_kin_cauchy_probe>

#pagebreak(weak: true)
*Track one particle in two coordinate systems.* At mid-depth compare @eq-drift with the conformal trajectory and with a 400-step integration of both laboratory coordinates. The integration interval and step count affect the endpoint error. The surface check in @fig-stokes-drift evolves only the horizontal position.

#example("tut_kinematics-4")

#pagebreak(weak: true)
Follow five levels from the surface to the bed with 2800 steps over the same interval from $-28$ to $28$. Each final displacement agrees with its drift integral within $10^(-8)d$. The four views show the central passage.

#animation("tut_kin_drift", placement: none, width: 98%, caption: [Five particles start in one vertical column. The tracks record past positions as the crest moves right. The surface particle advances 2.415 depths and the bed particle 1.790 depths. (Animated on the online tutorial page.)]) <fig-tut_kin_drift>

#pagebreak(weak: true)
*Place a sensor on the bed.* In six metres of water the vertical velocity must vanish at the bed. Compare the dynamic pressure below the crest with the rise of the streamline initially halfway up the column.

#example("tut_kinematics-5")

#drawing("tut_kin_coastal_bed", placement: none, width: 98%, caption: [The dashed streamline rises 1.1959 m from its initial depth of 3 m. Directly below it the bed pressure excess and horizontal velocity peak together. The vertical velocity stays zero along the bed.]) <fig-tut_kin_coastal_bed>

#pagebreak(weak: true)
== Capillary–gravity waves and extended precision <sec-tut-capillary-gravity>

*Classify the tail.* Start with the linear roots. The first two cases have a real exponent and a complex pair respectively. The third permits a persistent wave train. The nominal radiation wavenumber predicts an infinitesimal ripple on still water.

#example("tut_capillary_gravity-1")

*Measure a depression.* At $"Bo"=0.46$, $"Fr"=-0.6$ we compute $H/d approx 0.63054666$ and check the localised balance in @thm-virial. The plotted tail in @Dutykh2016a is discussed in @sec-erratum-profile. The eight-place height here comes from the numerical solve.

#example("tut_capillary_gravity-2")

#pagebreak(weak: true)
*Look for a change of sign.* The gravity iteration rejects positive tension. At $"Bo"=0.36$, $abs("Fr")=0.7$, a quarter period spans about 15.84 depths. At that distance the envelope factor is already near $10^(-14)$. The first zero depends on phase. Changing both parameters to $"Bo"=0.34$, $abs("Fr")=0.75$ reveals a small positive flank.

#example("tut_capillary_gravity-3")

#drawing("tut_cg_tails_regime", placement: none, width: 98%, caption: [The square and triangle lie in the band of oscillatory decay. At a Bond number of 0.34 the surface rises 1.459 millionths of a depth above still water, about six depths from the trough.]) <fig-tut_cg_tails_regime>

#block(breakable: false)[
*Separate grid refinement from precision.* At $"Fr"=1.2$ and $"Bo"=0.25$, fix the interval of @fig-generalized-wave and double the resolution. The sampled heights in @tab-flux depend on the mesh. The calculation illustrates the method of @Clamond2015a. For gravity waves compare re-solving at the binary-exact speed $1.125$ with reading the decimal speed of @tab-precision directly into `Double64`. The latter crest agrees in 29 decimal places.
]

#[
  #set par(leading: 0.38em)
  #example("tut_capillary_gravity-4")
]

Use the translation convention of `bulk_fields` in @sec-capillary-gravity. The depression moves at $-0.6$ in depth units. For the generalized wave at nominal $"Fr"=1.2$, use the recalibrated $Q approx 1.19474$ on 2048 nodes.

#animation("tut_cg_transition", placement: none, width: 98%, caption: [The depression travels left and returns to still water on both flanks. The generalized wave travels right with persistent ripples. The curves show separate experiments. (Animated on the online tutorial page.)]) <fig-tut_cg_transition>

#pagebreak(weak: true)
*Set a physical surface tension.* In a four-millimetre layer, $tau=0.0728$ N/m gives $"Bo" approx 0.464$. Inspect the signed trough elevation and the types of the promoted problem and state.

#example("tut_capillary_gravity-5")

For the gravity crest compare both precisions on the same grid with $N=2048$ and $L=130$. Float64 stores about 15 significant decimal digits. The computed height matches the first 13 places after the decimal point in this run.

#drawing("tut_cg_gsw_precision", placement: none, width: 98%, caption: [The ripple profiles nearly coincide. Correcting the flux reveals the gain from refinement. The gravity crest agrees in 13 and 29 decimal places. The physical depression reaches 2.523 mm below still water.]) <fig-tut_cg_gsw_precision>
