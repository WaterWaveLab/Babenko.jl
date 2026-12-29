# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Core types for Babenko.jl: conformal grids (uniform and Möbius crest-clustered),
# problem specifications, converged solitary waves, solver configurations,
# diagnostics, and continuation branch containers.

"""
    BabenkoConvergenceError(message, iterations, residual)

Report an iterative solve that failed to converge or encountered a nonfinite state.
The string `message` identifies the failed step, `iterations` counts its iterations,
and `residual` gives the final defect or `NaN` if it could not be measured.

```jldoctest
julia> using Babenko

julia> err = BabenkoConvergenceError("Newton stalled", 8, 0.002);

julia> (err.iterations, err.residual)
(8, 0.002)
```
"""
struct BabenkoConvergenceError{T<:AbstractFloat} <: Exception
    message::String
    iterations::Int
    residual::T
end

function Base.showerror(io::IO, e::BabenkoConvergenceError)
    print(io, "BabenkoConvergenceError: ", e.message,
          " (iterations = ", e.iterations, ", residual = ", e.residual, ").")
end

function _check_finite_float(::Type{T}, x, name::AbstractString) where {T<:AbstractFloat}
    x isa Real && !(x isa Bool) && isfinite(x) ||
        throw(ArgumentError("Give a finite real $name (got $x)."))
    v = T(x)
    isfinite(v) || throw(ArgumentError("$name = $x is out of range for $T."))
    return v
end

function _check_froude(::Type{T}, x, name = "froude") where {T<:AbstractFloat}
    v = _check_finite_float(T, x, name)
    isfinite(v^2) && v^2 > zero(T) ||
        throw(ArgumentError("Give a nonzero $name whose square is finite and positive in $T."))
    return v
end

function _check_positive_float(::Type{T}, x, name::AbstractString) where {T<:AbstractFloat}
    x isa Real && !(x isa Bool) ||
        throw(ArgumentError("Got $name = $x. Give a finite positive real number."))
    isfinite(x) && x > 0 ||
        throw(ArgumentError("Got $name = $x. Give a finite positive real number."))
    v = T(x)
    isfinite(v) && v > 0 ||
        throw(ArgumentError("Got $name = $x, which is out of range for $T."))
    return v
end

function _check_nonnegative_float(::Type{T}, x, name::AbstractString) where {T<:AbstractFloat}
    x isa Real && !(x isa Bool) ||
        throw(ArgumentError("Got $name = $x. Give a finite nonnegative real number."))
    isfinite(x) && x >= 0 ||
        throw(ArgumentError("Got $name = $x. Give a finite nonnegative real number."))
    v = T(x)
    isfinite(v) && v >= 0 ||
        throw(ArgumentError("Got $name = $x, which is out of range for $T."))
    return v
end

function _physical_parameters(::Type{T}, depth, gravity, density) where {T<:AbstractFloat}
    d = _check_positive_float(T, depth, "depth")
    g = _check_positive_float(T, gravity, "gravity")
    ρ = _check_positive_float(T, density, "density")
    _check_positive_float(T, g * d, "gravity * depth")
    _check_positive_float(T, ρ * g * d^2, "density * gravity * depth²")
    return (; depth = d, gravity = g, density = ρ)
end

function _check_even_size(N::Integer)
    N isa Bool && throw(ArgumentError("Got N = $N (Bool). Give an even integer ⩾ 8."))
    N >= 8 && iseven(N) ||
        throw(ArgumentError("Got N = $N. Give an even integer ⩾ 8."))
    return Int(N)
end

function _check_clustering(::Type{T}, q) where {T<:AbstractFloat}
    v = _check_positive_float(T, q, "clustering")
    v <= one(T) ||
        throw(ArgumentError("Got clustering = $q. Give a number in (0, 1] (1 is uniform; smaller values cluster nodes at the crest)."))
    return v
end

"""
    BabenkoGrid{T<:AbstractFloat, F, B, D, H}

Store the periodic conformal nodes, quadrature weights and operators for a symmetric wave.

Construct the grid with `BabenkoGrid(T, N, L; clustering = q)`. The even integer
`N ⩾ 8` counts a full period and `L > 0` is the conformal half-length in depths.
The vector `xi_half` holds `M = N ÷ 2 + 1` nodes from the symmetry centre to `L`.
The vectors `u_half`, `xi_prime` and `weights_half` give their angular coordinates,
mapping derivatives and full-period quadrature weights. The type `T` selects
the arithmetic and the other type parameters describe cached transforms and factors.

When `clustering == 1`, the grid is uniform with spacing `Δξ = 2L / N` and the
Babenko operator `C` acts diagonally in Fourier space with symbol `k coth(k)`
(`Ĉ(0) = 1`) as in [Clamond and Dutykh (2013)](@cite:Clamond2013) and
[Dutykh and Clamond (2014)](@cite:Dutykh2013b).

When `0 < clustering < 1`, nodes are clustered near the crest `ξ = 0` via the
conformal circle automorphism `tan(π ξ(u) / (2L)) = q tan(u / 2)`
([Lushnikov et al. (2017)](@cite:Lushnikov2017)), and the finite-depth operator
splits into a cosine multiplier `|m| / ξ′`, the mean and a smooth bed
correction with symbol `2|k| / (exp(2|k|) − 1)`. The grid stores the
finite cosine quadrature and a factorization for its discrete inverse.

```jldoctest
julia> using Babenko

julia> g = BabenkoGrid(128, 20.0);

julia> (g.N, g.M, first(g.xi_half), last(g.xi_half))
(128, 65, 0.0, 20.0)
```
"""
struct BabenkoGrid{T<:AbstractFloat, F, B, D, H}
    N::Int
    M::Int
    L::T
    clustering::T
    du::T
    u_half::Vector{T}
    xi_half::Vector{T}
    theta_prime::Vector{T}
    xi_prime::Vector{T}
    weights_half::Vector{T}
    k_full::Vector{T}
    C_sym::Vector{T}
    Cinv_sym::Vector{T}
    T_sym::Vector{Complex{T}}
    I_sym::Vector{Complex{T}}
    hilbert_u::Vector{Complex{T}}
    deriv_u::Vector{Complex{T}}
    bed_k::Vector{T}
    bed_sigma::Vector{T}
    bed_cos::Matrix{T}
    bed_sin::Matrix{T}
    forward::F
    backward::B
    fft_plan::F
    ifft_plan::B
    dct_plan::D
    abs_m::Vector{T}
    inv_m::Vector{T}
    sum_w::T
    bed_U::Matrix{T}
    bed_V::Matrix{T}
    bed_H::H
    C_one::Vector{T}
end

Base.eltype(::Type{<:BabenkoGrid{T}}) where {T} = T
Base.eltype(g::BabenkoGrid{T}) where {T} = T

"""
    BabenkoProblem([T = Float64]; depth = 1, gravity = 1, density = 1,
                   surface_tension = nothing, bond = nothing,
                   N = 2048, L = nothing, clustering = 1)

Specify the fluid, flat bed and numerical grid for a steady solitary wave.

Use a concrete floating-point type `T` and positive `depth`, `gravity` and
`density`. The default scales are dimensionless. In SI units supply metres,
m/s² and kg/m³ respectively. Give either `surface_tension` in N/m or the
dimensionless `bond = surface_tension / (density * gravity * depth^2)`.
Omitting both selects pure gravity.

The full grid has an even `N ⩾ 8` nodes. The positive conformal half-length
`L` is measured in depths and chosen at solve time when omitted. The ratio
`0 < clustering ⩽ 1` controls the spacing near the symmetry centre, with one
giving a uniform grid. The nominal `WaterWaveBase.domain(prob)` has length
`2L * depth`, provisionally `40 * depth` if `L` is unknown. Use
`WaterWaveBase.domain(wave)` for the physical period after solving.

```jldoctest
julia> using Babenko

julia> p = BabenkoProblem(depth = 0.1, gravity = 9.81,
                          density = 1000, surface_tension = 0.072);

julia> round(p.bond; digits = 6)
0.000734
```
"""
struct BabenkoProblem{T<:AbstractFloat} <: WaterWaveBase.AbstractWaveProblem{1, T}
    depth::T
    gravity::T
    density::T
    surface_tension::T
    bond::T
    N::Int
    L::Union{Nothing, T}
    clustering::T
    box::WaterWaveBase.PeriodicBoxDomain{1, T}
end

function BabenkoProblem(
    ::Type{T} = Float64;
    depth::Real = one(T),
    gravity::Real = one(T),
    density::Real = one(T),
    surface_tension::Union{Nothing, Real} = nothing,
    bond::Union{Nothing, Real} = nothing,
    N::Integer = 2048,
    L::Union{Nothing, Real} = nothing,
    clustering::Real = one(T),
) where {T<:AbstractFloat}
    isconcretetype(T) || throw(ArgumentError("Got non-concrete floating-point type $T."))
    d, g, ρ = _physical_parameters(T, depth, gravity, density)
    if !isnothing(surface_tension) && !isnothing(bond)
        throw(ArgumentError("Specify either surface_tension or bond, not both."))
    elseif !isnothing(surface_tension)
        τ = _check_nonnegative_float(T, surface_tension, "surface_tension")
        Bo = _check_nonnegative_float(T, τ / (ρ * g * d^2), "derived bond")
    elseif !isnothing(bond)
        Bo = _check_nonnegative_float(T, bond, "bond")
        τ = _check_nonnegative_float(T, Bo * ρ * g * d^2, "derived surface tension")
    else
        τ = zero(T)
        Bo = zero(T)
    end
    n = _check_even_size(N)
    L_val = isnothing(L) ? nothing : _check_positive_float(T, L, "L")
    q = _check_clustering(T, clustering)
    L_box = isnothing(L_val) ? T(40) * d : T(2) * L_val * d
    _check_positive_float(T, L_box, "domain length")
    box = WaterWaveBase.PeriodicBoxDomain{1, T}((L_box,), (n,), d, g, ρ)
    return BabenkoProblem{T}(d, g, ρ, τ, Bo, n, L_val, q, box)
end

"""
    PetviashviliSolver(; tol = nothing, maxiter = 50_000, gamma = 2.0, record_history = false)

Configure the stabilized spectral iteration for gravity solitary waves.

The exponent `gamma` defaults to two for the quadratic nonlinearity of
[Petviashvili (1976)](@cite:Petviashvili1976),
[Clamond and Dutykh (2013)](@cite:Clamond2013) and
[Dutykh and Clamond (2014)](@cite:Dutykh2013b). Set `record_history = true`
to retain residuals and `maxiter` to limit the number of updates.

An explicit positive `tol` bounds the final equation residual in the maximum
norm. With `tol = nothing` the update target `δ` is `1e-5` for `Float32`,
`1e-14` for `Float64` and `32eps(T)` otherwise. The default residual limit is
`max(10δ, min(√eps(T), c * eps(T) * K))`, where `K = maximum(grid.C_sym) / grid.clustering`
accounts for differentiation and `c` is 16 for FFTW or 64 for generic transforms.

```jldoctest
julia> using Babenko

julia> solver = PetviashviliSolver(record_history = true);

julia> (solver.gamma, solver.record_history)
(2.0, true)
```
"""
struct PetviashviliSolver
    tol::Union{Nothing, Float64}
    maxiter::Int
    gamma::Float64
    record_history::Bool
    function PetviashviliSolver(;
        tol::Union{Nothing, Real} = nothing,
        maxiter::Integer = 50_000,
        gamma::Real = 2.0,
        record_history::Bool = false,
    )
        t = isnothing(tol) ? nothing : Float64(_check_positive_float(Float64, tol, "tol"))
        !(maxiter isa Bool) && 1 <= maxiter <= typemax(Int) || throw(ArgumentError("Got maxiter = $maxiter. Give an integer ⩾ 1."))
        g = _check_positive_float(Float64, gamma, "gamma")
        return new(t, Int(maxiter), g, Bool(record_history))
    end
end

"""
    NewtonSolver(; tol = nothing, maxiter = 50, linear_solver = :auto,
                   krylov_tol = nothing, krylov_maxiter = 200,
                   line_search = true, record_history = false)

Configure Newton iteration with the analytical Jacobian of the Babenko equation.

Use `linear_solver = :direct` for dense LU or `:krylov` for preconditioned
matrix-free GMRES. The default `:auto` chooses Krylov when `M > 513` or
`T === BigFloat` and dense LU otherwise. The options `maxiter` and
`krylov_maxiter` bound the outer and inner iteration counts. The switch
`line_search` controls Newton backtracking and `record_history` retains the
maximum residuals, including the scalar constraint when present.

An explicit positive `tol` bounds the equation and constraint defects. The
automatic iteration target `δ` is `1e-5` for `Float32`, `1e-14` for `Float64`
and `32eps(T)` otherwise. The default residual limit uses the formula in
[`PetviashviliSolver`](@ref) with `100δ` in place of `10δ`. The default
relative GMRES target is `max(δ / 100, 10eps(T))`, using `tol` for `δ`
when supplied. An inexact step may proceed if it halves the linear defect.
An explicit `krylov_tol` is binding.

```jldoctest
julia> using Babenko

julia> solver = NewtonSolver(linear_solver = :krylov, krylov_maxiter = 80);

julia> (solver.linear_solver, solver.krylov_maxiter)
(:krylov, 80)
```
"""
struct NewtonSolver
    tol::Union{Nothing, Float64}
    maxiter::Int
    linear_solver::Symbol
    krylov_tol::Union{Nothing, Float64}
    krylov_maxiter::Int
    line_search::Bool
    record_history::Bool
    function NewtonSolver(;
        tol::Union{Nothing, Real} = nothing,
        maxiter::Integer = 50,
        linear_solver::Symbol = :auto,
        krylov_tol::Union{Nothing, Real} = nothing,
        krylov_maxiter::Integer = 200,
        line_search::Bool = true,
        record_history::Bool = false,
    )
        t = isnothing(tol) ? nothing : Float64(_check_positive_float(Float64, tol, "tol"))
        !(maxiter isa Bool) && 1 <= maxiter <= typemax(Int) || throw(ArgumentError("Got maxiter = $maxiter. Give an integer ⩾ 1."))
        linear_solver in (:auto, :direct, :krylov) ||
            throw(ArgumentError("Got linear_solver = :$linear_solver. Choose :auto, :direct, or :krylov."))
        kt = isnothing(krylov_tol) ? nothing : Float64(_check_positive_float(Float64, krylov_tol, "krylov_tol"))
        !(krylov_maxiter isa Bool) && 1 <= krylov_maxiter <= typemax(Int) || throw(ArgumentError("Got krylov_maxiter = $krylov_maxiter. Give an integer ⩾ 1."))
        return new(t, Int(maxiter), linear_solver, kt, Int(krylov_maxiter), Bool(line_search), Bool(record_history))
    end
end

"""
    SolitaryWave{T, G}

Store a computed symmetric solitary wave and its solver diagnostics.

Obtain a wave with [`solitary_wave`](@ref). The grid `grid` of type `G` holds
`M = N ÷ 2 + 1` half-grid nodes. The vectors `eta_half`, `Ceta_half`,
`eta_xi_half` and `xs_half` store dimensionless elevation, its Babenko
transform, its conformal derivative and horizontal position. Index one is
the symmetry centre, a crest for elevation and a trough for depression.
The signed `froude` and `bond` are dimensionless. The fields `depth`,
`gravity`, `density` and `surface_tension` set physical units.

The fields `iterations`, `residual`, `method` and `history` describe the solve.
The maximum discrete equation residual alone cannot establish spatial accuracy.
Check the surface and integral defects with [`invariants`](@ref) under refinement.
Steady reflection and time reversal change the direction of propagation.
The capability `time_reversible = false` refers to time integration, which
this steady solver does not perform.

```jldoctest
julia> using Babenko

julia> w = solitary_wave(froude = 1.1, N = 256, L = 40.0);

julia> w isa SolitaryWave && w.eta_half[1] == maximum(w.eta_half) > 0
true
```
"""
struct SolitaryWave{T<:AbstractFloat, G<:BabenkoGrid{T}} <: WaterWaveBase.AbstractWaveState{1, T}
    grid::G
    eta_half::Vector{T}
    Ceta_half::Vector{T}
    eta_xi_half::Vector{T}
    xs_half::Vector{T}
    froude::T
    bond::T
    depth::T
    gravity::T
    density::T
    surface_tension::T
    iterations::Int
    residual::T
    method::Symbol
    history::Vector{T}
end

"""
    BabenkoDiagnostics{T}

Collect the physical invariants and numerical accuracy checks for a solitary wave.

Call `WaterWaveBase.diagnostics(wave)` to obtain the quantities described in
[`invariants`](@ref), including the Babenko, Bernoulli and virial residuals.
The additional fields are `spectral_tail`, `decay_rate` in inverse physical
lengths (`NaN` for persistent ripples or an unavailable rate), `iterations`,
`clustering`, `N` and the dimensional conformal half-length `L`.

```jldoctest
julia> using Babenko, WaterWaveBase

julia> w = solitary_wave(froude = 1.1, N = 256, L = 40.0);

julia> d = WaterWaveBase.diagnostics(w);

julia> d isa BabenkoDiagnostics && d.babenko_residual < 1e-10
true
```
"""
struct BabenkoDiagnostics{T<:AbstractFloat} <: WaterWaveBase.AbstractWaveDiagnostics{T}
    froude::T
    bond::T
    amplitude::T
    wave_height::T
    omega::T
    crest_velocity_ratio::T
    max_slope::T
    mass::T
    circulation::T
    impulse::T
    kinetic_energy::T
    gravitational_energy::T
    capillary_energy::T
    potential_energy::T
    energy::T
    babenko_residual::T
    bernoulli_residual::T
    virial_residual::T
    spectral_tail::T
    decay_rate::T
    iterations::Int
    clustering::T
    N::Int
    L::T
end

"""
    SolitaryBranch{T}

Store the waves, parameter values and turning points of a continuation run.

The vectors `froude`, `bond`, `amplitude`, `omega`, `mass`, `impulse` and
`energy` correspond in order to `waves`. The continuation coordinate
`parameter` is `:froude_sq` or `:bond`. Gravity `turning_points` groups
`(kind, omega, amplitude, froude, value)` records under `mass`, `impulse`,
`energy` and `froude`. A capillary branch instead has `turning_points.folds`,
a vector of `WaveContinuation.SpecialPoint` records for the chosen parameter.
Either type of list may be empty.

```jldoctest
julia> using Babenko

julia> br = trace_gravity_branch(start_amplitude = 0.35, omega_max = 0.42);

julia> (issorted(br.omega), round(last(br.omega); digits = 3))
(true, 0.42)
```
"""
struct SolitaryBranch{T<:AbstractFloat}
    waves::Vector{SolitaryWave{T}}
    froude::Vector{T}
    bond::Vector{T}
    amplitude::Vector{T}
    omega::Vector{T}
    mass::Vector{T}
    impulse::Vector{T}
    energy::Vector{T}
    turning_points::NamedTuple
    parameter::Symbol
end
