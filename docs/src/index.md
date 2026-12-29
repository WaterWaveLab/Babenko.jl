<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Babenko.jl

Compute a steady solitary wave over a flat bed, check its accuracy and use it to predict the pressure and particle displacement under the crest.

The solver treats two-dimensional, inviscid, incompressible and irrotational flow with gravity and optional surface tension. It solves the nonlinear Euler free-boundary problem numerically. The conformal equation follows [Babenko1987a](@cite), with the finite-depth solitary-wave formulation of [Clamond2013](@cite) and [Dutykh2013b](@cite).

## Install

Use Julia 1.10 or later. Run these commands in the Julia REPL. Skip either registry line if that registry is already installed.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("babenko"; shared = true)
Pkg.add(["Babenko", "WaterWaveBase"])
```

For Tutorial 4 and the reference examples, run `Pkg.add(["DoubleFloats", "WaveContinuation"])` in the same environment. Restart with `julia --project=@babenko`. Run each tutorial in a fresh session, keeping its five parts in order.

## Check a first wave

Start with `Fr = 1.25` and unit depth, gravity and density. The calculation uses `N = 4096`, uniform conformal spacing and the automatic half-length `L ≈ 38.93805`. The velocities are measured in the laboratory frame.

[first](@example)

The reference run gives height [fr125Amp](@number), excess mass [fr125Mass](@number) and energy [fr125Energy](@number). Its relative virial defect was [fr125Virial](@number). Expect the last digits to vary. The net surface displacement of [fr125DriftSurface](@number) depths exceeds the bed displacement of [fr125DriftBed](@number) depths.

## Choose the next calculation

For an isolated wave, inspect `babenko_residual`, `virial_residual` and `bernoulli_residual` together. The first tests the discrete equation, the second an integral balance and the third the local surface condition. If the crest is poorly resolved, increase `N` or cluster nodes near it. If a decaying tail reaches the edge, enlarge `L` and increase `N` to preserve spacing. Repeat the calculation and compare the observable you need.

Beyond the speed maximum, prescribe crest height or `omega`. For a probe on either boundary use `method = :conformal`. Persistent periodic ripples call for a [generalized wave calculation](capillary-gravity.md). Its integrals depend on the box and the isolated-wave virial test returns `NaN`.

In the strip the horizontal lines are streamlines. Clustering places extra nodes near a sharp crest. See [sec-operators](@manual) for the grid construction.

[Physical fluid domain beneath a steady solitary wave and the mapped flat conformal strip showing Möbius crest clustering.](@drawing:conformal-strip)

## Prepare a coastal calculation

Set the depth in metres, gravity in m/s² and density in kg/m³. The following example uses the same dimensionless wave in four metres of water.

```text
using Babenko, WaterWaveBase
prob = BabenkoProblem(Float64; depth = 4.0, gravity = 9.80665,
                      density = 1025.0, N = 4096)
wave = solitary_wave(prob; froude = 1.25)
i = invariants(wave)
bed = only(bulk_fields(wave, [(0.0, -4.0)]; method = :conformal))
(i.amplitude, i.speed, bed.pressure, stokes_drift(wave, 0.0))
```

The crest rises about 2.4001 m and travels at 7.8289 m/s. The bed pressure is about 16664 Pa above hydrostatic pressure. A surface particle moves about 9.662 m during passage. To prescribe the crest directly, supply `amplitude` in metres instead of `froude`.

## Work through the tutorials

Start with [a gravity wave and uniform resampling](tutorial-solitary.md), then [trace the speed folds](tutorial-turning-points.md). Learn [where to place pressure probes](tutorial-kinematics.md) and [how to resolve depressions, ripples and small errors](tutorial-capillary-gravity.md).

## Choose a model

Compare assumptions, inputs and checks in the [model catalogue](models.md).

[models](@models)

## Find the details

Read the [conventions and units](conventions.md) before exchanging data. The [formulation](formulation.md), [operators](operators.md) and [continuation](continuation.md) pages explain how the solver works. The [kinematics](kinematics.md) and [capillary–gravity](capillary-gravity.md) pages describe the limits of the calculations. Compare the [numerical evidence](evidence.md) and consult the [API reference and bibliography](reference.md).
