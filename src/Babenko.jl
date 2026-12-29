# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    Babenko

Compute steady two-dimensional solitary water waves over a flat bed.

The numerical formulation of the Euler equations uses the conformal equation of [Babenko (1987)](@cite:Babenko1987a),
[Clamond and Dutykh (2013)](@cite:Clamond2013),
[Dutykh and Clamond (2014)](@cite:Dutykh2013b),
[Clamond et al. (2015)](@cite:Clamond2015a), and
[Dutykh et al. (2016)](@cite:Dutykh2016a).

The library combines fast conformal Petviashvili iteration, exact-Jacobian
Newton–Raphson with Möbius crest clustering ([Lushnikov et al. (2017)](@cite:Lushnikov2017)),
and pseudo-arclength branch continuation through `WaveContinuation` to trace
gravity solitary waves past the impulse, energy ([Tanaka (1986)](@cite:Tanaka1986)),
and Froude-number turning points up toward the limiting 120° crest
([Maklakov (2002)](@cite:Maklakov2002)), alongside capillary–gravity depression
and generalized solitary waves for `Bo > 0`.

The package provides integral invariants, fluid velocities, accelerations,
pressures, streamlines, particle trajectories and drift through Julia and
`WaterWaveBase` interfaces. Supported arithmetic includes `Float32`, `Float64`,
`Double64` and `BigFloat`. The nonlinear residual measures convergence on the
chosen grid. Check the physical observables under grid and domain refinement,
especially near a steep crest or in the presence of persistent tail ripples.

```jldoctest
julia> using Babenko, WaterWaveBase

julia> w = solitary_wave(froude = 1.25);

julia> inv = invariants(w);

julia> abs(inv.amplitude - 0.600027628283) < 1e-10 && inv.virial_residual < 1e-13
true
```
"""
module Babenko

using DoubleFloats: Double64
using LinearAlgebra: axpy!, dot, issuccess, lu, mul!, norm, transpose
import FFTW
import GenericFFT
import WaterWaveBase
import WaveContinuation

export BabenkoGrid, BabenkoProblem, SolitaryWave, BabenkoDiagnostics, SolitaryBranch,
       PetviashviliSolver, NewtonSolver, BabenkoConvergenceError,
       tail_decay_rate, tail_decay_roots, radiation_wavenumber,
       default_domain_length, grimshaw_froude, fenton_froude, kdv_profile, kdv_amplitude_profile,
       apply_C, apply_Cinv, reconstruct_x, babenko_residual, babenko_jvp,
       babenko_jacobian, regrid_even,
       solve_petviashvili, solve_petviashvili_amplitude, solve_newton, solitary_wave,
       invariants, surface_velocity, conformal_map, bulk_fields,
       streamline, streamlines, stokes_drift, particle_trajectory, sample_uniform,
       refine_precision, babenko_problem, trace_gravity_branch, trace_capillary_gravity_branch

include("types.jl")
include("dispersion.jl")
include("operators.jl")
include("invariants.jl")
include("solvers.jl")
include("kinematics.jl")
include("interface.jl")
include("continuation.jl")

end
