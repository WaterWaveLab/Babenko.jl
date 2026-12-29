// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set par(leading: 0.46em)

= Which equation is it? <sec-models>

Start with the restoring forces. Gravity alone gives a localised elevation wave. Surface tension can produce a depression or leave a train of ripples behind the core. The dispersion relation distinguishes possible tails, and the strip map takes the computed surface into the fluid.

// Keep the two-letter parameter names upright in the generated symbol keys too.
#show math.equation.where(block: false): it => {
  if it.body == $F r$.body { $"Fr"$ }
  else if it.body == $B o$.body { $"Bo"$ }
  else { it }
}

#models()

#pagebreak(weak: true)
#model("babenko-gravity")

The surface equation, integral invariants and virial test are derived in @sec-formulation. For crest resolution see @sec-operators. For the first maxima and minima of mass, impulse, energy and speed see @sec-continuation.

#pagebreak(weak: true)
#model("babenko-capillary-gravity")

The derivation and localised integral identities are in @sec-formulation. The linearisation and its symmetry are in @sec-operators. The distinction between a decaying tail and persistent ripples, the flux correction and comparisons with published waves are in @sec-capillary-gravity.

#pagebreak(weak: true)
#model("babenko-dispersion")

The entire dispersion equation in @sec-formulation also covers the removable singularity at the origin. The transition for depression waves and the unique positive radiation wavenumber for $0<"Bo"<1/3$ and $abs("Fr")>1$ are derived in @sec-capillary-gravity. The winding counts there apply to the listed parameters.

#pagebreak(weak: true)
#model("babenko-kinematics")

The strip extension, the reflected Cauchy formula with its finite-end error and the signed particle displacement are derived in @sec-kinematics. For periodic ripples use the flux and reference level of @sec-recalibration.

#pagebreak(weak: true)
== Exact tests and independent checks <sec-models-tests>

For a localised wave, compare the pointwise Bernoulli defect with the integral balance $("Fr"^2-1)M=3 V_g+V_c$ and refine the mesh. Verify a derivative by comparing its action with a directional perturbation. For a train of ripples use the periodic pressure test in @tab-flux. The separate checks against the gravity benchmarks, the three numerical brackets of @Tanaka1986 and the particle trajectories are described in @sec-evidence, @sec-cont-folds and @sec-drift. They test particular waves and grids.

The following calculation checks the 4096-node example of @tab-benchmarks. It compares the crest and two integrals with reference values, tests three residuals separately and measures the displacements at both boundaries.

#example("first")
