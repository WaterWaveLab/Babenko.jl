<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names

Choose a constructor and solver, check the fields they return and use the examples below to reproduce a calculation in Julia.

Run the [installation commands](index.md) first. For all examples include `Pkg.add(["DoubleFloats", "WaveContinuation"])` in the active environment. Blocks beginning with `julia>` are executable transcripts. Each preceding signature describes arguments and defaults. Replace placeholders with actual values when calling a function.

## Select the inputs

Use `BabenkoProblem()` for unit scales or `BabenkoProblem(Float64; depth = 4.0, gravity = 9.80665, density = 1025.0, N = 4096)` for SI data. Set only one of `bond` and `surface_tension`. The default problem uses 2048 nodes, while `solve_petviashvili(1.25)` uses 4096. For a separate dimensionless grid use `BabenkoGrid(512, 40.0; clustering = 0.08)`. Supply an even count of at least eight and `0 < clustering ⩽ 1`. The default clustering for this grid constructor is one.

Choose `:auto`, `:newton` or `:petviashvili`. The last option requires a uniform gravity grid and either fixed speed or `a/d ⩽ 0.79`. Specify exactly one of signed `froude`, physical `amplitude` or dimensionless `omega`. For gravity solve with `Fr > 1` and use `apply_symmetry(prob, TimeReversal(), wave)` for leftward propagation. For Newton iteration `initial` can be a previous solution to interpolate or a vector of `N ÷ 2 + 1` dimensionless elevations on the target half-grid. Use `regrid_even` to change grids. Supply floating-point coordinates to the KdV profile functions.

Inconsistent options raise `ArgumentError`. A failed iteration can raise `BabenkoConvergenceError` with `message`, `iterations` and `residual`. A probe above the surface raises `DomainError`. Keep strip coordinates and streamline levels in `−1 ⩽ β ⩽ 0`. See [conventions and units](conventions.md) for signs, coordinates and [field evaluation](kinematics.md) for the choice of method.

## Find returned data

The problem stores `depth`, `gravity`, `density`, `surface_tension`, `bond`, `N`, `L`, `clustering` and `box`. The grid exposes `N`, `M`, `L`, `clustering`, `xi_half` and `weights_half`. The wave holds `grid`, `eta_half`, `Ceta_half`, `eta_xi_half`, `xs_half`, `froude`, the physical parameters and `method`, `iterations`, `residual` and `history`. Index one denotes the symmetry centre.

The result of `diagnostics(prob,wave)` includes `babenko_residual`, `bernoulli_residual`, `virial_residual`, `spectral_tail`, `decay_rate`, `iterations`, `N`, `L` and `clustering` alongside the main wave parameters and integrals. Use `invariants(wave).speed` for signed dimensional speed. For an isolated wave `crest_velocity_ratio` is the centre speed relative to the wave divided by the magnitude of the wave speed. On a rippled profile the ratio is the reciprocal tangent length at the centre, using the calibrated flux speed as the velocity scale.

For a generalized wave, `invariants(wave)` returns both the nominal `speed` and the calibrated `flux_speed`. Compare `raw_bernoulli_residual` computed with nominal flux to `bernoulli_residual` after calibration. See [the ripple example](tutorial-capillary-gravity.md).

The branch fields are `waves`, `froude`, `bond`, `amplitude`, `omega`, `mass`, `impulse`, `energy`, `parameter` and `turning_points`. Gravity events are grouped by observable. Capillary folds are in `turning_points.folds`. Uniform samples have fields `x`, `eta`, `psi`, `u`, `w` and `flux`. The field `psi` is surface velocity potential.

The bibliography link for [Petviashvili1976](@cite) opens the [Harvard ADS bibliographic record and abstract](https://ui.adsabs.harvard.edu/abs/1976FizPl...2..469P/abstract).

## Core types and solver configurations

```@docs
Babenko
BabenkoGrid
BabenkoProblem
SolitaryWave
BabenkoDiagnostics
SolitaryBranch
PetviashviliSolver
NewtonSolver
BabenkoConvergenceError
```

## Dispersion relations and asymptotic profiles

```@docs
tail_decay_rate
tail_decay_roots
radiation_wavenumber
default_domain_length
grimshaw_froude
fenton_froude
kdv_profile
kdv_amplitude_profile
```

## Conformal operators and analytical Jacobians

```@docs
apply_C
apply_Cinv
reconstruct_x
babenko_residual
babenko_jvp
babenko_jacobian
regrid_even
```

## Solvers and branch continuation

```@docs
solve_petviashvili
solve_petviashvili_amplitude
solve_newton
solitary_wave
babenko_problem
trace_gravity_branch
trace_capillary_gravity_branch
```

## Integral invariants, kinematics, and interoperability

```@docs
invariants
surface_velocity
conformal_map
bulk_fields
streamline
streamlines
stokes_drift
particle_trajectory
sample_uniform
refine_precision
```
