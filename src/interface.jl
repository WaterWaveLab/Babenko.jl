# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# WaterWaveBase interface conformance (traits, verbs, symmetries, precision
# escalation) and uniform physical-grid resampling for initializing time-stepping
# solvers such as ClamondGrue.jl, HighOrderSpectral.jl, and ConformalWaterWaves.jl.

function _ordered_even(g::BabenkoGrid{T}, v_half::AbstractVector{T}) where {T}
    M = g.M
    out = Vector{T}(undef, g.N)
    # Left half: indices M-1 down to 2 (strictly negative ξ, excluding -L to avoid duplicating +L)
    pos = 1
    @inbounds for j in (M - 1):-1:2
        out[pos] = v_half[j]
        pos += 1
    end
    # Right half including crest (1) and right endpoint (M)
    @inbounds for j in 1:M
        out[pos] = v_half[j]
        pos += 1
    end
    return out
end

function _ordered_odd(g::BabenkoGrid{T}, v_half::AbstractVector{T}) where {T}
    M = g.M
    out = Vector{T}(undef, g.N)
    pos = 1
    @inbounds for j in (M - 1):-1:2
        out[pos] = -v_half[j]
        pos += 1
    end
    @inbounds for j in 1:M
        out[pos] = v_half[j]
        pos += 1
    end
    return out
end

# Check whether the conformal free surface x_s(ξ) is strictly single-valued (dx_s/dξ > 0).
function _is_single_valued(wave::SolitaryWave{T}) where {T}
    return all(c -> one(T) + c > zero(T), wave.Ceta_half)
end

# --- WaterWaveBase traits ---

WaterWaveBase.domain(prob::BabenkoProblem) = prob.box

function WaterWaveBase.domain(wave::SolitaryWave{T}) where {T}
    L_phys = T(2) * wave.xs_half[end] * wave.depth
    return WaterWaveBase.PeriodicBoxDomain{1, T}((L_phys,), (wave.grid.N,),
                                                 wave.depth, wave.gravity, wave.density)
end

WaterWaveBase.bathymetry(prob::BabenkoProblem) = prob.depth
WaterWaveBase.bathymetry(prob::BabenkoProblem, x) = prob.depth
WaterWaveBase.bathymetry(wave::SolitaryWave) = wave.depth
WaterWaveBase.bathymetry(wave::SolitaryWave, x) = wave.depth

WaterWaveBase.surface_representation(::BabenkoProblem) = WaterWaveBase.ParametricSurface()
WaterWaveBase.surface_representation(w::SolitaryWave) =
    _is_single_valued(w) ? WaterWaveBase.GraphSurface() : WaterWaveBase.ParametricSurface()

function WaterWaveBase.capabilities(prob::BabenkoProblem)
    return WaterWaveBase.SolverCapabilities(
        horizontal_dimension = 1,
        domain_type = WaterWaveBase.PeriodicBoxDomain{1},
        surface = WaterWaveBase.ParametricSurface(),
        variable_bed = false,
        moving_bed = false,
        overturning = false,
        surface_tension = !iszero(prob.bond),
        arbitrary_precision = true,
        gpu_capable = false,
        time_reversible = false,
        conserves_energy = true,
        conserves_momentum = true,
        well_balanced = true,
        discrete_reciprocity = false,
        differentiable = true,
    )
end

# --- WaterWaveBase surface & bulk verbs ---

function WaterWaveBase.surface_nodes(wave::SolitaryWave{T}) where {T}
    d = wave.depth
    xs = _ordered_odd(wave.grid, wave.xs_half) .* d
    zs = _ordered_even(wave.grid, wave.eta_half) .* d
    return (xs, zs)
end

WaterWaveBase.surface_nodes(::BabenkoProblem, wave::SolitaryWave) =
    WaterWaveBase.surface_nodes(wave)

function WaterWaveBase.surface_elevation(wave::SolitaryWave{T}) where {T}
    _is_single_valued(wave) || throw(WaterWaveBase.OverturningSurfaceError())
    return _ordered_even(wave.grid, wave.eta_half) .* wave.depth
end

WaterWaveBase.surface_elevation(::BabenkoProblem, wave::SolitaryWave) =
    WaterWaveBase.surface_elevation(wave)

function WaterWaveBase.surface_potential(wave::SolitaryWave{T}) where {T}
    d = wave.depth
    c = _wave_flux_froude(wave) * sqrt(wave.gravity * d)
    # Use the same frame as bulk_fields, including for a periodic tail.
    phi_half = c * d .* (wave.xs_half .- wave.grid.xi_half)
    return _ordered_odd(wave.grid, phi_half)
end

WaterWaveBase.surface_potential(::BabenkoProblem, wave::SolitaryWave) =
    WaterWaveBase.surface_potential(wave)

"""
    surface_velocity(wave::SolitaryWave)

Return the two laboratory-frame velocity components at the ordered surface nodes.

The named tuple contains horizontal `u` and upward `w`, in m/s for SI inputs.
The ordering agrees with `WaterWaveBase.surface_nodes(wave)`. As in
[`bulk_fields`](@ref), the speed used for the velocity and potential
is `invariants(wave).flux_speed`. For localized waves this equals `speed`.

```jldoctest
julia> using Babenko

julia> w = solitary_wave(froude = 1.25, N = 1024);

julia> sv = surface_velocity(w);

julia> round(maximum(sv.u); digits = 6)
0.647966
```
"""
function surface_velocity(wave::SolitaryWave{T}) where {T}
    g = wave.grid
    c = _wave_flux_froude(wave) * sqrt(wave.gravity * wave.depth)
    A = one(T) .+ wave.Ceta_half
    ηξ = wave.eta_xi_half
    qs = A .^ 2 .+ ηξ .^ 2
    u_half = c .* (one(T) .- A ./ qs)
    w_half = -c .* (ηξ ./ qs)
    return (u = _ordered_even(g, u_half), w = _ordered_odd(g, w_half))
end

function WaterWaveBase.normal_velocity(prob::BabenkoProblem, wave::SolitaryWave{T}) where {T}
    return WaterWaveBase.normal_velocity(wave)
end

function WaterWaveBase.normal_velocity(wave::SolitaryWave{T}) where {T}
    # Along the free surface, kinematic steady-wave condition: (u - c) n_x + w n_z = 0,
    # so outward normal velocity in lab frame is u_n = c n_x = -c η_ξ / √((1+Cη)² + η_ξ²).
    g = wave.grid
    c = _wave_flux_froude(wave) * sqrt(wave.gravity * wave.depth)
    A = one(T) .+ wave.Ceta_half
    ηξ = wave.eta_xi_half
    R = hypot.(A, ηξ)
    un_half = -c .* (ηξ ./ R)
    return _ordered_odd(g, un_half)
end

function WaterWaveBase.dirichlet_neumann(prob::BabenkoProblem, wave::SolitaryWave{T}) where {T}
    return WaterWaveBase.dirichlet_neumann(wave)
end

function WaterWaveBase.dirichlet_neumann(wave::SolitaryWave{T}) where {T}
    _is_single_valued(wave) || throw(WaterWaveBase.OverturningSurfaceError())
    # G(η) ψ = w - u η_x = ∂η/∂t = -c η_x = -c η_ξ / (1 + Cη).
    g = wave.grid
    c = _wave_flux_froude(wave) * sqrt(wave.gravity * wave.depth)
    A = one(T) .+ wave.Ceta_half
    flux_half = -c .* (wave.eta_xi_half ./ A)
    return _ordered_odd(g, flux_half)
end

function WaterWaveBase.subsurface_velocity(
    prob::BabenkoProblem,
    wave::SolitaryWave,
    points;
    method::Symbol = :conformal,
)
    return WaterWaveBase.subsurface_velocity(wave, points; method = method)
end

function WaterWaveBase.subsurface_velocity(
    wave::SolitaryWave,
    points;
    method::Symbol = :conformal,
)
    res = bulk_fields(wave, points; method = method)
    return [r.velocity for r in res]
end

function WaterWaveBase.subsurface_kinematics(
    prob::BabenkoProblem,
    wave::SolitaryWave,
    points;
    method::Symbol = :conformal,
)
    return WaterWaveBase.subsurface_kinematics(wave, points; method = method)
end

function WaterWaveBase.subsurface_kinematics(
    wave::SolitaryWave,
    points;
    method::Symbol = :conformal,
)
    res = bulk_fields(wave, points; method = method)
    return [(velocity = r.velocity, acceleration = r.acceleration, pressure = r.pressure) for r in res]
end

# --- WaterWaveBase integral invariants & diagnostics ---

WaterWaveBase.excess_volume(::BabenkoProblem, wave::SolitaryWave) = invariants(wave).excess_volume
WaterWaveBase.excess_volume(wave::SolitaryWave) = invariants(wave).excess_volume

function WaterWaveBase.volume(prob::BabenkoProblem, wave::SolitaryWave{T}) where {T}
    L_phys = T(2) * wave.xs_half[end] * wave.depth
    return L_phys * wave.depth + invariants(wave).excess_volume
end

WaterWaveBase.volume(wave::SolitaryWave{T}) where {T} =
    T(2) * wave.xs_half[end] * wave.depth^2 + invariants(wave).excess_volume

WaterWaveBase.momentum(::BabenkoProblem, wave::SolitaryWave) = invariants(wave).impulse
WaterWaveBase.momentum(wave::SolitaryWave) = invariants(wave).impulse

WaterWaveBase.kinetic_energy(::BabenkoProblem, wave::SolitaryWave) = invariants(wave).kinetic_energy
WaterWaveBase.kinetic_energy(wave::SolitaryWave) = invariants(wave).kinetic_energy

WaterWaveBase.potential_energy(::BabenkoProblem, wave::SolitaryWave) = invariants(wave).potential_energy
WaterWaveBase.potential_energy(wave::SolitaryWave) = invariants(wave).potential_energy

WaterWaveBase.energy(::BabenkoProblem, wave::SolitaryWave) = invariants(wave).energy
WaterWaveBase.energy(wave::SolitaryWave) = invariants(wave).energy

function WaterWaveBase.conserved_quantities(::BabenkoProblem, wave::SolitaryWave)
    inv = invariants(wave)
    return (excess_volume = inv.excess_volume, momentum = inv.impulse, energy = inv.energy)
end

WaterWaveBase.conserved_quantities(wave::SolitaryWave) =
    let inv = invariants(wave)
        (excess_volume = inv.excess_volume, momentum = inv.impulse, energy = inv.energy)
    end

function WaterWaveBase.diagnostics(prob::BabenkoProblem, wave::SolitaryWave{T}) where {T}
    return WaterWaveBase.diagnostics(wave)
end

function WaterWaveBase.diagnostics(wave::SolitaryWave{T}) where {T}
    inv = invariants(wave)
    κ = if wave.bond > 0 && abs(wave.froude) > 1
        T(NaN)  # A persistent oscillatory tail has no positive decay rate.
    else
        try
            tail_decay_rate(wave.froude; bond = wave.bond) / wave.depth
        catch err
            err isa Union{ArgumentError, BabenkoConvergenceError} || rethrow()
            T(NaN)
        end
    end
    return BabenkoDiagnostics{T}(
        inv.froude, inv.bond, inv.amplitude, inv.wave_height, inv.omega,
        inv.crest_velocity_ratio, inv.max_slope, inv.mass, inv.circulation,
        inv.impulse, inv.kinetic_energy, inv.gravitational_energy,
        inv.capillary_energy, inv.potential_energy, inv.energy,
        inv.babenko_residual, inv.bernoulli_residual, inv.virial_residual,
        _spectral_tail(wave.grid, wave.eta_half), κ,
        wave.iterations, wave.grid.clustering, wave.grid.N, wave.grid.L * wave.depth,
    )
end

# --- WaterWaveBase steady-wave residual & Jacobian verbs ---

function WaterWaveBase.residual(prob::BabenkoProblem{T}, wave::SolitaryWave{T}) where {T<:AbstractFloat}
    return babenko_residual(wave.grid, wave.eta_half, wave.froude^2; bond = prob.bond)
end

function WaterWaveBase.jacobian_action(
    prob::BabenkoProblem{T},
    wave::SolitaryWave{T},
    v::AbstractVector{T},
) where {T<:AbstractFloat}
    return babenko_jvp(wave.grid, wave.eta_half, wave.froude^2, v; bond = prob.bond)
end

# --- WaterWaveBase symmetries & precision escalation ---

# The even half-grid pins the wave crest at ξ = 0, so the discrete state space
# carries spatial reflection and time reversal (reversing propagation direction
# Fr -> -Fr), not arbitrary horizontal translation.
WaterWaveBase.symmetries(::BabenkoProblem) =
    (WaterWaveBase.SpatialReflection(), WaterWaveBase.TimeReversal())

WaterWaveBase.apply_symmetry(::BabenkoProblem,
    sym::Union{WaterWaveBase.SpatialReflection, WaterWaveBase.TimeReversal}, wave::SolitaryWave) =
    WaterWaveBase.apply_symmetry(sym, wave)

function WaterWaveBase.apply_symmetry(sym::WaterWaveBase.SpatialReflection, wave::SolitaryWave)
    sym.axis == 1 || throw(ArgumentError("A Babenko wave has only one horizontal axis (axis = 1)."))
    return WaterWaveBase.apply_symmetry(WaterWaveBase.TimeReversal(), wave)
end

function WaterWaveBase.apply_symmetry(::WaterWaveBase.TimeReversal, wave::SolitaryWave)
    return _build_wave(
        wave.grid, copy(wave.eta_half), -wave.froude;
        bond = wave.bond, depth = wave.depth, gravity = wave.gravity, density = wave.density,
        iterations = wave.iterations, residual = wave.residual, method = wave.method,
        history = copy(wave.history),
    )
end

# A BigFloat keeps its own significand length across setprecision scopes.
# Check every input from which the promoted problem and state are rebuilt.
function _check_precision(::Type{S}, wave::SolitaryWave{T}, prob = nothing) where {S,T}
    isconcretetype(S) || throw(ArgumentError("Got non-concrete floating-point type $S."))
    if T === BigFloat
        bits = max(maximum(precision, wave.eta_half), precision(wave.grid.L),
                   precision(wave.grid.clustering), precision(wave.froude),
                   precision(wave.bond), precision(wave.depth), precision(wave.gravity),
                   precision(wave.density), precision(wave.surface_tension))
        if !isnothing(prob)
            bits = max(bits, precision(prob.depth), precision(prob.gravity), precision(prob.density),
                       precision(prob.surface_tension), precision(prob.bond), precision(prob.clustering),
                       isnothing(prob.L) ? 0 : precision(prob.L))
        end
        precision(S) >= bits || throw(ArgumentError(
            "Cannot narrow stored $bits-bit BigFloat data to $(precision(S))-bit $S."))
    elseif WaterWaveBase.unit_roundoff(S) > WaterWaveBase.unit_roundoff(T)
        throw(ArgumentError("Cannot narrow precision from $T to $S."))
    end
    return nothing
end

# Canonical non-mutating WaterWaveBase precision escalation: promotes both the
# problem and wave to a finer or equal floating-point type S without altering N, L, or q.
function WaterWaveBase.escalate_precision(
    prob::BabenkoProblem{T},
    wave::SolitaryWave{T},
    ::Type{S},
) where {T<:AbstractFloat, S<:AbstractFloat}
    _check_precision(S, wave, prob)
    prob_S = BabenkoProblem(
        S;
        depth = S(prob.depth),
        gravity = S(prob.gravity),
        density = S(prob.density),
        bond = S(prob.bond),
        N = prob.N,
        L = isnothing(prob.L) ? nothing : S(prob.L),
        clustering = S(prob.clustering),
    )
    g_S = BabenkoGrid(S, wave.grid.N, S(wave.grid.L); clustering = S(wave.grid.clustering))
    eta_S = S.(wave.eta_half)
    Fr_S = S(wave.froude)
    Bo_S = S(wave.bond)
    res_S = maximum(abs, babenko_residual(g_S, eta_S, Fr_S^2; bond = Bo_S))
    wave_S = _build_wave(
        g_S, eta_S, Fr_S;
        bond = Bo_S, depth = S(wave.depth), gravity = S(wave.gravity), density = S(wave.density),
        iterations = 0, residual = res_S, method = wave.method,
    )
    return (prob_S, wave_S)
end

"""
    refine_precision(wave::SolitaryWave{T}, S; N = nothing, L = nothing,
                     clustering = nothing, tol = nothing)

Re-solve a solitary wave at equal or higher floating-point precision.

Choose a concrete type `S` such as `Double64` or `BigFloat`. A smaller
significand than the stored input, including a change in the active
`BigFloat` precision, raises `ArgumentError`. The input remains unchanged.
For conversion alone use `WaterWaveBase.escalate_precision(prob, wave, S)`.

For localized waves the default `L` is at least the old conformal half-length
and the target-precision decay estimate. Persistent ripples retain their original
interval. The default `N` preserves or improves the spacing at the centre,
rounding up to a power of two for generic transforms. The default `clustering`
is inherited. The optional `tol` bounds the residual. Refinement preserves
propagation direction, fixing `omega` for steep gravity waves and the Froude
number otherwise.

```jldoctest
julia> using Babenko

julia> using DoubleFloats

julia> w64 = solitary_wave(froude = 1.125, N = 512);

julia> wdd = refine_precision(w64, Double64; N = 1024, clustering = one(Double64));

julia> eltype(wdd) === Double64 && invariants(wdd).virial_residual < Double64(1e-26)
true
```
"""
function refine_precision(
    wave::SolitaryWave{T},
    ::Type{S};
    N::Union{Nothing, Integer} = nothing,
    L::Union{Nothing, Real} = nothing,
    clustering::Union{Nothing, Real} = nothing,
    tol::Union{Nothing, Real} = nothing,
) where {T<:AbstractFloat, S<:AbstractFloat}
    _check_precision(S, wave)
    L_val = if !isnothing(L)
        _check_positive_float(S, L, "L")
    elseif wave.bond > 0 && abs(wave.froude) > 1
        S(wave.grid.L)  # Preserve the phase and number of persistent tail periods.
    else
        max(S(wave.grid.L), default_domain_length(abs(S(wave.froude)); bond = S(wave.bond), T = S))
    end
    scale_L = Float64(L_val) / Float64(wave.grid.L)
    q_new = _check_clustering(S, something(clustering, wave.grid.clustering))
    N_new = if !isnothing(N)
        _check_even_size(N)
    else
        n_est = ceil(Int, wave.grid.N * max(1.0, scale_L * Float64(q_new) / Float64(wave.grid.clustering)))
        if S !== Float32 && S !== Float64
            nextpow(2, n_est)
        else
            iseven(n_est) ? n_est : n_est + 1
        end
    end
    g_new = BabenkoGrid(S, N_new, L_val; clustering = q_new)
    eta0_S = _initial_on_grid(wave, g_new)

    omega = one(S) - S(wave.froude)^2 + 2 * S(wave.eta_half[1])
    constraint = iszero(wave.bond) && omega > S(0.80) ? :omega : :froude
    # The uniform gravity iteration uses a positive speed magnitude.
    if iszero(wave.bond) && constraint === :froude && q_new == one(S) && abs(wave.froude) <= T(1.28)
        ps = PetviashviliSolver(; tol = tol, maxiter = 20_000)
        refined = solve_petviashvili(abs(S(wave.froude)); N = N_new, L = L_val, T = S,
                                    depth = S(wave.depth), gravity = S(wave.gravity),
                                    density = S(wave.density), solver = ps, initial = eta0_S)
        return wave.froude < 0 ? WaterWaveBase.apply_symmetry(WaterWaveBase.TimeReversal(), refined) : refined
    end
    lin_solver = (S === BigFloat || (S === Double64 && g_new.M > 257)) ? :krylov : :auto
    ns = NewtonSolver(; tol = tol, maxiter = 30, linear_solver = lin_solver)
    tgt = constraint === :omega ? omega : nothing
    return solve_newton(g_new, eta0_S, S(wave.froude);
                        bond = S(wave.bond), constraint = constraint, target = tgt,
                        depth = S(wave.depth), gravity = S(wave.gravity), density = S(wave.density),
                        solver = ns)
end

# Evaluate an even cosine series in u ∈ [0, π] at angle u via Clenshaw recurrence.
@inline function _eval_even_u(coeffs::AbstractVector{T}, u::T) where {T<:AbstractFloat}
    n = length(coeffs)
    n == 0 && return zero(T)
    n == 1 && return coeffs[1]
    z = T(2) * cos(u)
    b1 = zero(T)
    b2 = zero(T)
    @inbounds for j in n:-1:2
        b0 = muladd(z, b1, coeffs[j] - b2)
        b2 = b1
        b1 = b0
    end
    return muladd(cos(u), b1, coeffs[1] - b2)
end

# Evaluate an odd sine series ∑_{m=1}^{M-2} b_m sin(m u) at angle u via Clenshaw recurrence.
@inline function _eval_odd_u(coeffs::AbstractVector{T}, u::T) where {T<:AbstractFloat}
    n = length(coeffs)
    n == 0 && return zero(T)
    z = T(2) * cos(u)
    b1 = zero(T)
    b2 = zero(T)
    @inbounds for j in n:-1:1
        b0 = muladd(z, b1, coeffs[j] - b2)
        b2 = b1
        b1 = b0
    end
    return sin(u) * b1
end

# Extract exact u-angle cosine coefficients for an even half-grid vector.
function _even_u_coeffs(g::BabenkoGrid{T}, v_half::AbstractVector{T}) where {T<:AbstractFloat}
    f̂ = _fft_forward(g, _expand_even(g, v_half))
    M = g.M
    invN = inv(T(g.N))
    c = Vector{T}(undef, M)
    c[1] = real(f̂[1]) * invN
    @inbounds for m in 2:(M - 1)
        c[m] = T(2) * real(f̂[m]) * invN
    end
    c[M] = real(f̂[M]) * invN
    return c
end

# Extract exact u-angle sine coefficients for an odd half-grid vector (zero at u = 0, π).
function _odd_u_coeffs(g::BabenkoGrid{T}, v_half::AbstractVector{T}) where {T<:AbstractFloat}
    f̂ = _fft_forward(g, _expand_odd(g, v_half))
    M = g.M
    invN = inv(T(g.N))
    b = Vector{T}(undef, M - 2)
    @inbounds for m in 1:(M - 2)
        b[m] = -T(2) * imag(f̂[m + 1]) * invN
    end
    return b
end

"""
    sample_uniform(wave::SolitaryWave, x_grid)

Sample a single-valued free surface at prescribed physical horizontal coordinates.

Supply a vector `x_grid` in `[-X, X]` with `X = wave.depth * wave.xs_half[end]`.
Both endpoints are valid. Nonfinite or out-of-interval coordinates raise
`DomainError`. An overhanging surface raises `WaterWaveBase.OverturningSurfaceError`.
The safeguarded inversion uses the native angular series on uniform and
clustered grids. Failure to invert raises [`BabenkoConvergenceError`](@ref).

The returned named tuple `(x, eta, psi, u, w, flux)` preserves input order.
The fields give horizontal position, elevation, laboratory surface potential,
horizontal and upward velocity, and the graph flux `w − u η_x = −c η_x`.
Here `c = invariants(wave).flux_speed`, consistent with [`bulk_fields`](@ref).
For SI inputs the units are metres for `x` and `eta`, m²/s for `psi` and
m/s for the three remaining fields.

For transfer to `ClamondGrue.jl`, `HighOrderSpectral.jl` or
`ConformalWaterWaves.jl`, sample one period without duplicating the endpoint.
The potential generally has a jump. Before a periodic FFT, remove the linear
trend of slope `(ψ(X) − ψ(−X)) / (2X)` and carry that mean current separately.

```jldoctest
julia> using Babenko

julia> w = solitary_wave(froude = 1.25, N = 1024);

julia> su = sample_uniform(w, [-2.0, 0.0, 2.0]);

julia> round(su.eta[2]; digits = 6) == 0.600028 && abs(su.flux[2]) < 1e-13
true
```
"""
function sample_uniform(wave::SolitaryWave{T}, x_grid::AbstractVector{<:Real}) where {T<:AbstractFloat}
    _is_single_valued(wave) || throw(WaterWaveBase.OverturningSurfaceError())
    g = wave.grid
    d = wave.depth
    c = _wave_flux_froude(wave) * sqrt(wave.gravity * d)
    piT = T(pi)
    q = g.clustering
    # Linear mean slope of x_s(ξ) = α_lin ξ + X_per(u) where X_per(0) = X_per(π) = 0.
    slope_mean = wave.xs_half[end] / g.L
    x_per_half = wave.xs_half .- slope_mean .* g.xi_half

    c_eta = _even_u_coeffs(g, wave.eta_half)
    c_Ceta = _even_u_coeffs(g, wave.Ceta_half)
    b_xper = _odd_u_coeffs(g, x_per_half)
    b_etaxi = _odd_u_coeffs(g, wave.eta_xi_half)

    @inline function _xi_and_prime(u::T)
        if q == one(T)
            return (g.L / piT) * u, g.L / piT
        else
            su, cu = sincos(u / T(2))
            θ = T(2) * atan(q * su, cu)
            dθ = q / (cu^2 + (q * su)^2)
            return (g.L / piT) * θ, (g.L / piT) * dθ
        end
    end

    n = length(x_grid)
    X = d * wave.xs_half[end]
    for x in x_grid
        isfinite(x) && -X <= x <= X ||
            throw(DomainError(x, "Give a finite physical coordinate in [$(-X), $X]."))
    end
    x_out = collect(T, x_grid)
    eta_out = Vector{T}(undef, n)
    psi_out = Vector{T}(undef, n)
    u_out = Vector{T}(undef, n)
    w_out = Vector{T}(undef, n)
    flux_out = Vector{T}(undef, n)

    xs = wave.xs_half
    tol = T(32) * eps(T)
    for i in 1:n
        x_dim = x_out[i] / d
        sgn = x_dim < zero(T) ? -one(T) : one(T)
        ax = abs(x_out[i]) == X ? xs[end] : abs(x_dim)
        u_val = if ax >= xs[end]
            piT
        elseif iszero(ax)
            zero(T)
        else
            idx = clamp(searchsortedlast(xs, ax), 1, g.M - 1)
            lo = g.u_half[idx]
            hi = g.u_half[idx + 1]
            frac = iszero(xs[idx + 1] - xs[idx]) ? T(0.5) : (ax - xs[idx]) / (xs[idx + 1] - xs[idx])
            u_cur = lo + frac * (hi - lo)
            for _ in 1:40
                ξ_cur, ξp_cur = _xi_and_prime(u_cur)
                x_cur = slope_mean * ξ_cur + _eval_odd_u(b_xper, u_cur)
                err = x_cur - ax
                abs(err) <= tol * max(one(T), ax) && break
                if err < zero(T)
                    lo = max(lo, u_cur)
                else
                    hi = min(hi, u_cur)
                end
                dxdu = (one(T) + _eval_even_u(c_Ceta, u_cur)) * ξp_cur
                if dxdu > zero(T)
                    u_new = u_cur - err / dxdu
                    u_cur = (lo < u_new < hi) ? u_new : T(0.5) * (lo + hi)
                else
                    u_cur = T(0.5) * (lo + hi)
                end
            end
            u_cur
        end

        ξ_u, ξp_u = _xi_and_prime(u_val)
        at_edge = ax == xs[end]
        at_edge && (ξ_u = g.L)
        x_u = sgn * (at_edge ? xs[end] : slope_mean * ξ_u + _eval_odd_u(b_xper, u_val))
        ξ_signed = sgn * ξ_u
        η_u = _eval_even_u(c_eta, u_val)
        xα = one(T) + _eval_even_u(c_Ceta, u_val)
        xα > zero(T) || throw(WaterWaveBase.OverturningSurfaceError())
        err = abs(x_u - x_dim)
        # One ulp in the angular coordinate can span many physical ulps near a sparse tail.
        err <= tol * max(one(T), ax, abs(ξp_u * xα)) ||
            throw(BabenkoConvergenceError("Surface coordinate inversion failed", 40, err))
        yα = at_edge ? zero(T) : sgn * _eval_odd_u(b_etaxi, u_val)
        qs = xα^2 + yα^2

        eta_out[i] = η_u * d
        psi_out[i] = c * d * (x_u - ξ_signed)
        u_out[i] = c * (one(T) - xα / qs)
        w_out[i] = -c * (yα / qs)
        flux_out[i] = -c * (yα / xα)
    end
    return (; x = x_out, eta = eta_out, psi = psi_out, u = u_out, w = w_out, flux = flux_out)
end

function Base.show(io::IO, w::SolitaryWave{T}) where {T}
    a = maximum(w.eta_half) * w.depth
    print(io, "SolitaryWave{", T, "}(Fr = ", round(Float64(w.froude); digits = 6),
          ", a/d = ", round(Float64(a / w.depth); digits = 6))
    iszero(w.bond) || print(io, ", Bo = ", round(Float64(w.bond); digits = 6))
    print(io, ", N = ", w.grid.N, ", q = ", round(Float64(w.grid.clustering); digits = 4),
          ", residual = ", round(Float64(w.residual); sigdigits = 2), ")")
end

function Base.show(io::IO, p::BabenkoProblem{T}) where {T}
    print(io, "BabenkoProblem{", T, "}(depth = ", p.depth,
          ", gravity = ", p.gravity, ", bond = ", p.bond,
          ", N = ", p.N, ", clustering = ", p.clustering, ")")
end
