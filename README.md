<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Babenko.jl

Compute exact steady nonlinear gravity and capillary–gravity solitary water
waves of the full two-dimensional Euler equations over a flat horizontal bed,
without perturbation or steepness truncations. `Babenko.jl` implements the
conformal Babenko formulation of Babenko (1987), Clamond and Dutykh (2013),
Dutykh and Clamond (2014), Clamond, Dutykh, and Durán (2015), and Dutykh,
Clamond, and Durán (2016), combining fast conformal Petviashvili iteration,
exact-Jacobian Newton–Raphson with Möbius crest clustering (Lushnikov,
Dyachenko, and Silantyev, 2017) and exact Woodbury operator inversion,
pseudo-arclength branch continuation through `WaveContinuation` past all eight
mass, impulse, energy, and speed turning points (Tanaka, 1986; Maklakov,
2002), overflow-free holomorphic and Gaussian-windowed barycentric
Schwarz–Cauchy subsurface kinematics, exact closed-form Stokes drift, and full
`WaterWaveBase` interoperability across `Float32`, `Float64`, `Double64`, and
`BigFloat`.

The [mathematical manual](https://waterwavelab.org/docs/Babenko/manual.pdf)
proves every conformal operator split, generalized virial identity, bordered
continuation lemma, Gaussian-windowed barycentric Cauchy theorem, closed-form
Stokes-drift formula, and four documented corrections to the published
literature in full. The
[online pages](https://waterwavelab.org/docs/Babenko/) provide four
progressive five-act tutorials and runnable examples for every public name.

## Install

Use Julia 1.10 or later. Run this command once from any folder.

```sh
julia --project=@babenko -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.add(["Babenko", "WaterWaveBase"])'
```

Start Julia with `julia --project=@babenko`. Add `DoubleFloats` and
`WaveContinuation` when running Tutorial 4 and all reference examples outside a
source checkout.

## Compute an exact solitary wave and trace turning points

Solve the benchmark `Fr = 1.25` gravity solitary wave, check Starr's virial
identity, inspect subsurface velocity and exact Stokes drift, resample onto a
uniform physical mesh for time-stepping solvers, or trace the continuous
gravity branch past all eight turning points.

```julia
using Babenko, WaterWaveBase

w = solitary_wave(froude = 1.25)
inv = invariants(w)
@assert abs(inv.amplitude - 0.600027628283) < 1e-10
@assert inv.virial_residual < 1e-13

mid = only(bulk_fields(w, [(0.0, -0.5)]))
drift_surf = stokes_drift(w, 0.0)
unif = sample_uniform(w, collect(range(-12.0, 12.0; length = 257)))

# Trace gravity waves past mass, impulse, energy, and speed turning points
br = trace_gravity_branch(start_amplitude = 0.35, omega_max = 0.9961)
```

For capillary–gravity depression waves (`Bo > 1/3`, `|Fr| < 1`) and radiating
generalized solitary waves (`0 < Bo < 1/3`, `|Fr| > 1`), pass `bond = Bo` (or
SI `surface_tension` on a `BabenkoProblem`):

```julia
w_dep = solitary_wave(froude = -0.6, bond = 0.46)
w_gsw = solitary_wave(froude = 1.2, bond = 0.25, N = 1024, L = 17 * log(10) / tail_decay_rate(1.2))
```

## Work through four guided tutorials

Four progressive five-act tutorials cover first exact Euler solitary waves and
KdV breakdown, tracing all eight gravity turning points with Möbius crest
clustering, subsurface velocities with Gaussian-windowed barycentric Cauchy
accuracy and Stokes drift, and capillary–gravity regimes with thirty-digit
`Double64` precision. Run all four standalone with:

```sh
make tutorials
```

## Checks and licence

From the `Babenko` directory prepare the test environment and run the complete
test suite (see [working guide](AGENTS.md) and
[verification matrix](VALIDATION.md)):

```sh
julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=test test/runtests.jl
```

Dr. Denys Dutykh releases `Babenko.jl` under the
[GNU Affero General Public License, version 3 only](LICENSE). See
[contributors](CONTRIBUTORS.md), [contributing](CONTRIBUTING.md),
[voluntary support](SUPPORT.md), and [commercial licences](COMMERCIAL.md).
