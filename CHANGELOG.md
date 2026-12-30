<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## Version 0.1.1

The main project now declares the same Julia 1.10 compatibility bound for
the `Test` standard library as the test project, fixing the dependency
check in Aqua without changing the solvers.

All four worked tutorials (`tutorial-solitary`, `tutorial-turning-points`,
`tutorial-kinematics`, and `tutorial-capillary-gravity`) now include two
house-style static vector illustrations and one synchronized looping
animation each (eight new static figures and four new GIF and key-frame
vector montages across both the online pages and the 73-page Typst
manual), alongside an optimized global-palette continuation animation
(`anim-branch-steepening`).

## Version 0.1.0

The initial release computes exact steady nonlinear gravity and
capillary–gravity solitary waves of the full two-dimensional Euler equations
over a flat horizontal bed via the conformal Babenko formulation. It combines
fast conformal Petviashvili iteration, exact-Jacobian Newton–Raphson with
Möbius crest clustering and exact Woodbury operator inversion, and
pseudo-arclength branch continuation through `WaveContinuation` past all eight
mass, impulse, energy, and speed turning points up to 99.8 per cent of the
limiting 120-degree wave height.

Each converged wave exposes exact integral invariants with the generalized
Starr virial check `(Fr² − 1) M = 3 V_g + V_c`, overflow-free conformal-strip
and Gaussian-windowed barycentric Schwarz–Cauchy subsurface velocities,
accelerations, and dynamic pressures, moving-frame streamlines, Lagrangian
particle trajectories with exact closed-form Stokes drift, uniform physical
resampling via `sample_uniform`, and generic arbitrary-precision support from
`Float32` through `Double64` to `BigFloat`.

The [mathematical manual](https://waterwavelab.org/docs/Babenko/manual.pdf)
proves every identity and records four verified corrections to the published
literature, synchronized with four assertion-checked tutorials and the
[figure datasets](docs/README.md).
