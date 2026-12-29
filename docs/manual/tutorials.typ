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

*Find the limit of a fixed-speed solve.* The trial at $"Fr"=1.30$ lies beyond the first speed maximum of @tab-turning-points. The failed iteration illustrates the limitation of this solver. A failure alone cannot prove nonexistence.

#example("tut_solitary-3")

*Prescribe the height and sample the reference wave.* The wave at $a/d=0.815$ lies past the first speed fold. Compare its speed and crest parameter with @tab-benchmarks. The separate sampling check uses `sol_wave`, the $"Fr"=1.25$ solution. Its 257 physical points include the crest at index 129, where symmetry gives zero flux by @eq-ev-flux.

#example("tut_solitary-4")

*Return to the four-metre channel.* Check that the speed, height and energy per unit span scale with $sqrt(g d)$, $d$ and $rho g d^3$, respectively.

#example("tut_solitary-5")

Before initialising a wave tank, compare the spectral tail, the virial defect and the pointwise Bernoulli defect on two grids. A target $L=17 ln(10)/kappa$ estimates a dimensionless conformal half-length. Increasing it reduces interaction with periodic images. The physical half-width is $d x_s (L)$.

#pagebreak(weak: true)
== Following the first eight turning points <sec-tut-turning-points>

*Estimate the fastest speed.* Use @eq-fenton near $a/d=0.796$ as a first estimate. Compare the computed extrema with the numerical brackets below Table II of #cite(<Tanaka1986>, supplement: [p. 652]). The series has no error bound at this height.

#example("tut_turning_points-1")

*Compare waves on either side of the speed fold.* The second wave has the taller crest and lower energy. Its target $omega=0.98333$ differs slightly from the $0.983$ used in @fig-mobius-efficiency.

#example("tut_turning_points-2")

*Hold the node count fixed.* At $N=512$ and $omega=0.90$, compare with $N=2048$, $q=0.04$ on the same interval. The uniform error exceeds $0.005$. The change of angle of @Lushnikov2017 with $q=0.08$ brings it below $10^(-7)$, a gain of nearly five orders of magnitude.

#example("tut_turning_points-3")

*Locate extrema of four observables.* The trace starts at $a/d=0.35$ and skips the first stage of @sec-cont-schedule. Compare the ordering in the two groups of extrema with @tab-turning-points.

#example("tut_turning_points-4")

*Hold speed fixed.* Use the last wave’s unrounded speed to find a lower wave. Heights and energies distinguish the solutions even when the speeds agree.

#example("tut_turning_points-5")

#pagebreak(weak: true)
== Velocity, pressure and particle drift <sec-tut-kinematics>

*Compare a depth average with the surface speed.* At $"Fr"=1.25$ the depth-average estimate at the crest is about $0.469 sqrt(g d)$. Compare it with the surface velocity on a uniform grid of 2048 points and $L approx 38.93805$. The gauge pressure on the gravity surface is zero. The excess over still-water pressure there is $rho g a$.

#example("tut_kinematics-1")

*Check the interior.* Compare velocity, acceleration and dynamic pressure at three specified points with the reflected Cauchy integral of @Dutykh2013b and the Gaussian ratio of @sec-barycentric. The tolerance below applies to these three points in depth units.

#example("tut_kinematics-2")

*Move the target towards the crest.* At exactly $10^(-10)d$ below this 2048-node crest the plain velocity difference is about $8.14 times 10^7$. The regularised value stays close to the strip result. The grid in @fig-subsurface-kinematics has twice as many nodes. Check separately that points above the surface are rejected.

#example("tut_kinematics-3")

*Track one particle in two coordinate systems.* At mid-depth compare @eq-drift with the conformal trajectory and with a 400-step integration of both laboratory coordinates. The integration interval and step count affect the endpoint error. The surface check in @fig-stokes-drift evolves only the horizontal position.

#example("tut_kinematics-4")

*Place a sensor on the bed.* In six metres of water the vertical velocity must vanish at the bed. Compare the dynamic pressure below the crest with the rise of the streamline initially halfway up the column.

#example("tut_kinematics-5")

#pagebreak(weak: true)
== Capillary--gravity waves and extended precision <sec-tut-capillary-gravity>

*Classify the tail.* Start with the linear roots. The first two cases have a real exponent and a complex pair respectively. The third permits a persistent wave train. The nominal radiation wavenumber predicts an infinitesimal ripple on still water.

#example("tut_capillary_gravity-1")

*Measure a depression.* At $"Bo"=0.46$, $"Fr"=-0.6$ we compute $H/d approx 0.63054666$ and check the localised balance in @thm-virial. The plotted tail in @Dutykh2016a is discussed in @sec-erratum-profile. The eight-place height here comes from the numerical solve.

#example("tut_capillary_gravity-2")

*Look for a change of sign.* The gravity iteration rejects positive tension. At $"Bo"=0.36$, $abs("Fr")=0.7$, a quarter period spans about 15.84 depths. At that distance the envelope factor is already near $10^(-14)$. The first zero depends on phase. Changing both parameters to $"Bo"=0.34$, $abs("Fr")=0.75$ reveals a small positive flank.

#example("tut_capillary_gravity-3")

#block(breakable: false)[
*Separate grid refinement from precision.* At $"Fr"=1.2$ and $"Bo"=0.25$, fix the interval of @fig-generalized-wave and double the resolution. The sampled heights in @tab-flux depend on the mesh. The calculation illustrates the method of @Clamond2015a. For gravity waves compare re-solving at the binary-exact speed $1.125$ with reading the decimal speed of @tab-precision directly into `Double64`. The latter crest agrees in 29 decimal places.
]

#example("tut_capillary_gravity-4")

*Set a physical surface tension.* In a four-millimetre layer, $tau=0.0728$ N/m gives $"Bo" approx 0.464$. Inspect the signed trough elevation and the types of the promoted problem and state.

#example("tut_capillary_gravity-5")
