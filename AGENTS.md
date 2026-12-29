<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working with Babenko.jl

This guide summarizes the exact mathematical conventions, grid layout, solver
controls, ecosystem hooks, and verification commands for human researchers and
software agents working with `Babenko.jl`.

## Coordinate conventions, scaling, and even half-grids

Water occupies `−d ⩽ z ⩽ η(x)` over a flat impermeable bed at `z = −d`, with
`z` positive upward and undisturbed still water at `z = 0`. A steady solitary
wave travels at constant phase speed `c = Fr √(g d)` (`Fr > 0` rightward,
`Fr < 0` leftward) with dimensionless Bond number `Bo = τ / (ρ g d²)`.

Every `SolitaryWave{T}` stores its conformal surface arrays (`eta_half`,
`Ceta_half`, `eta_xi_half`, `xs_half`) in dimensionless units (`d = g = ρ = 1`)
on the even half-grid `BabenkoGrid{T}` of `M = N/2 + 1` nodes spanning
`0 = ξ₁ < ⋯ < ξ_M = L`, with the crest (or trough for depression waves) pinned
at index `1`. Physical dimensions `(depth, gravity, density, surface_tension)`
travel with the wave so `invariants`, `bulk_fields`, `streamline`,
`stokes_drift`, `particle_trajectory`, `sample_uniform`, and all `WaterWaveBase`
verbs return values in consistent SI physical units.

## Solver choices and turning-point continuation

- **Moderate gravity waves (`Bo = 0`, `Fr ⩽ 1.292` or `a/d ⩽ 0.75`)**:
  `solve_petviashvili` and `solve_petviashvili_amplitude` converge rapidly on
  uniform grids (`clustering = 1.0`) in `O(N log N)` operations per step.
- **Steep gravity waves past turning points (`a/d > 0.75` or `ω > 0.84`)**:
  specify `amplitude` or Tanaka's monotonic crest parameter `omega` in
  `solitary_wave`, or call `trace_gravity_branch` which uses
  `WaveContinuation.PALC`, exact Woodbury operator inversion `A = C⁻¹`, and
  adaptive Möbius crest clustering (`0 < clustering < 1`) to cross all eight
  mass, impulse, energy, and speed turning points up to `a/d ≈ 0.8312`.
- **Capillary–gravity waves (`Bo > 0`)**: call `tail_decay_roots` first to
  distinguish monotone depression (`Bo > 1/3`), oscillatory depression
  (`1/3 < Bo < 4/π²`), and radiating generalized solitary waves
  (`0 < Bo < 1/3`, `|Fr| > 1`), then solve with `solitary_wave` or
  `solve_newton` and continue with `trace_capillary_gravity_branch`.
- **Subsurface kinematics and uniform resampling**: use `bulk_fields(...,
  method = :conformal)` (default, overflow-free right up to `10⁻¹⁴ d` below
  the surface and exact for periodic generalized ripples) or
  `method = :cauchy_barycentric` (Gaussian-windowed Schwarz–Cauchy matching
  conformal to 14 digits even at `10⁻¹⁰ d` below the crest). Always use
  `sample_uniform(wave, x_grid)` when transferring a conformal solitary wave
  onto a uniform physical grid for `ClamondGrue.jl`, `HighOrderSpectral.jl`,
  or `DispersiveWaterWaves.jl`.
- **Precision escalation**: three-argument `WaterWaveBase.escalate_precision(prob, wave, S)`
  promotes non-mutatively at fixed `(N, L, q)` and rejects narrowing with
  `ArgumentError`; `refine_precision(wave, S)` widens `L`, scales resolution,
  and re-solves cleanly in `Double64` or `BigFloat`.

## Verification commands

Run tests, standalone tutorials, data measurements, figures, and synchronized
documentation builds single-threaded for reproducibility:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 make test
make tutorials
make measure
make figures
make docs check
```

Inspect `docs/README.md` for details of the shared datasets and figure scripts.
