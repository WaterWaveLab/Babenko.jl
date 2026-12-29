# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

# Branch continuation of gravity and capillary–gravity solitary waves via
# WaveContinuation.jl (PALC with BEMBordered / KrylovBordered, fold location,
# turning-point detection for mass, impulse, energy, and Froude number, and adaptive
# Möbius crest-clustering regridding up toward the limiting 120° Stokes wave).

"""
    babenko_problem(grid::BabenkoGrid; bond = 0, parameter = :froude_sq,
                    fixed_froude = nothing, omega_max = nothing,
                    amplitude_max = nothing, metric = nothing)

Construct a continuation problem for an even Babenko profile on a fixed grid.

The formulation follows [Dutykh and Clamond (2014)](@cite:Dutykh2013b) and
[Dutykh et al. (2016)](@cite:Dutykh2016a). The `WaveContinuation.ZeroProblem`
uses analytical Jacobian and Jacobian-vector actions. The default arclength
metric uses `grid.weights_half` and unit parameter weight.

The default `parameter = :froude_sq` varies `Fr²` at fixed `bond`. An optional
`fixed_froude` supplies the sign for the monitors in this mode. With
`parameter = :bond`, supply a nonzero signed `fixed_froude` to hold fixed.
The monitors report `amplitude` (maximum elevation in depths), `froude`,
`omega` (from the centre velocity), `mass`, `impulse` and `energy` in unit
scales. A depression has a central trough and can have a nearly zero maximum.
The optional `amplitude_max` and `omega_max` define stopping levels.

```jldoctest
julia> using Babenko, WaveContinuation

julia> g = BabenkoGrid(128, 20.0);

julia> prob = babenko_problem(g; parameter = :bond, fixed_froude = 0.6);

julia> prob isa WaveContinuation.ZeroProblem && prob.parameter_name == :bond
true
```
"""
function babenko_problem(
    g::BabenkoGrid{T};
    bond::Real = zero(T),
    parameter::Symbol = :froude_sq,
    fixed_froude::Union{Nothing, Real} = nothing,
    omega_max::Union{Nothing, Real} = nothing,
    amplitude_max::Union{Nothing, Real} = nothing,
    metric::Union{Nothing, WaveContinuation.AbstractContinuationMetric} = nothing,
) where {T<:AbstractFloat}
    parameter in (:froude_sq, :bond) ||
        throw(ArgumentError("Got parameter = :$parameter. Choose :froude_sq or :bond."))
    Bo_fixed = _check_nonnegative_float(T, bond, "bond")
    parameter === :bond && isnothing(fixed_froude) &&
        throw(ArgumentError("Supply fixed_froude when parameter = :bond."))
    Fr_ref = isnothing(fixed_froude) ? one(T) : _check_froude(T, fixed_froude, "fixed_froude")
    F2_fixed = Fr_ref^2

    # Residual and exact analytical (J_u, J_p) and JVP.
    res = if parameter === :froude_sq
        (u, p) -> babenko_residual(g, T.(u), T(p); bond = Bo_fixed)
    else
        (u, p) -> babenko_residual(g, T.(u), F2_fixed; bond = T(p))
    end
    jac = if parameter === :froude_sq
        (u, p) -> begin
            uv = T.(u)
            pv = T(p)
            J = babenko_jacobian(g, uv, pv; bond = Bo_fixed)
            Jp = apply_C(g, uv)
            return (J, Jp)
        end
    else
        (u, p) -> begin
            uv = T.(u)
            pv = T(p)
            J = babenko_jacobian(g, uv, F2_fixed; bond = pv)
            Ceta = apply_C(g, uv)
            ηξ = apply_D_even(g, uv)
            A = one(T) .+ Ceta
            R = hypot.(A, ηξ)
            Jp = apply_C(g, _capillary_S.(A, ηξ, R)) .+ apply_D_odd(g, ηξ ./ R)
            return (J, Jp)
        end
    end
    jvp = if parameter === :froude_sq
        (u, p, v, μ) -> begin
            uv = T.(u)
            vv = T.(v)
            pv = T(p)
            Ceta = apply_C(g, uv)
            out = babenko_jvp(g, uv, pv, vv; bond = Bo_fixed, Ceta = Ceta)
            iszero(μ) || axpy!(T(μ), Ceta, out)
            return out
        end
    else
        (u, p, v, μ) -> begin
            uv = T.(u)
            vv = T.(v)
            pv = T(p)
            Ceta = apply_C(g, uv)
            ηξ = apply_D_even(g, uv)
            out = babenko_jvp(g, uv, F2_fixed, vv; bond = pv, Ceta = Ceta, eta_xi = ηξ)
            if !iszero(μ)
                A = one(T) .+ Ceta
                R = hypot.(A, ηξ)
                Jp = apply_C(g, _capillary_S.(A, ηξ, R)) .+ apply_D_odd(g, ηξ ./ R)
                axpy!(T(μ), Jp, out)
            end
            return out
        end
    end

    # Scalar invariant monitors evaluated at every branch point.
    function _invs(u, p)
        uv = T.(u)
        f2 = parameter === :froude_sq ? T(p) : F2_fixed
        bo = parameter === :froude_sq ? Bo_fixed : T(p)
        Ceta = apply_C(g, uv)
        A = one(T) .+ Ceta
        M_val = integrate_even(g, uv .* A)
        Fr = parameter === :bond ? Fr_ref : copysign(sqrt(max(f2, zero(T))), Fr_ref)
        I_val = Fr * M_val
        K_val = T(0.5) * f2 * integrate_even(g, uv .* Ceta)
        Vg_val = T(0.5) * integrate_even(g, (uv .^ 2) .* A)
        Vc_val = iszero(bo) ? zero(T) : let ηξ = apply_D_even(g, uv)
            R = hypot.(A, ηξ)
            bo * integrate_even(g, R .* _capillary_S.(A, ηξ, R))
        end
        E_val = K_val + Vg_val + Vc_val
        # Crest velocity parameter ω = 1 - Fr² / (1 + Cη(0))²
        ω_val = one(T) - f2 / (A[1]^2)
        return (amp = maximum(uv), Fr = Fr, omega = ω_val, mass = M_val, impulse = I_val, energy = E_val)
    end

    amp_event = isnothing(amplitude_max) ? :none : :boundary
    amp_levels = isnothing(amplitude_max) ? T[] : T[_check_finite_float(T, amplitude_max, "amplitude_max")]
    om_event = isnothing(omega_max) ? :none : :boundary
    om_levels = isnothing(omega_max) ? T[] : T[_check_finite_float(T, omega_max, "omega_max")]

    mons = WaveContinuation.MonitorFunction[
        WaveContinuation.MonitorFunction(:amplitude, (u, p) -> _invs(u, p).amp;
                                         event = amp_event, levels = amp_levels),
        WaveContinuation.MonitorFunction(:froude, (u, p) -> _invs(u, p).Fr),
        WaveContinuation.MonitorFunction(:omega, (u, p) -> _invs(u, p).omega;
                                         event = om_event, levels = om_levels),
        WaveContinuation.MonitorFunction(:mass, (u, p) -> _invs(u, p).mass),
        WaveContinuation.MonitorFunction(:impulse, (u, p) -> _invs(u, p).impulse),
        WaveContinuation.MonitorFunction(:energy, (u, p) -> _invs(u, p).energy),
    ]

    met = something(metric, WaveContinuation.WeightedMetric(g.weights_half; param_weight = one(T)))
    return WaveContinuation.ZeroProblem(
        res;
        jacobian = jac,
        jvp = jvp,
        parameter_name = parameter,
        monitors = mons,
        metric = met,
    )
end

# Apply F = C⁻¹ B directly. Evaluating B first would amplify roundoff by
# the large local wavenumbers at the crest. The exact parameter column is u.
_gravity_F(g, u, p) = (p .- u ./ 2) .* u .- apply_Cinv(g, u .* (1 .+ apply_C(g, u)))
_gravity_omega(u, p) = one(p) - p + 2u[1]

function _gravity_action(g, u, p, X, v, μ)
    return (p .- u) .* v .+ μ .* u .- apply_Cinv(g, X .* v .+ u .* apply_C(g, v))
end

# The preconditioner is fixed throughout one GMRES solve. PALC keeps it
# for one grid stage. The scalar border is left unchanged.
function _gravity_krylov(g::BabenkoGrid{T}, u, p, rtol) where {T}
    if isone(g.clustering)
        symbol = inv.(p .- view(g.Cinv_sym, 1:g.M))
        preconditioner = (v, y) -> (_dct1_apply(g, v, symbol), y)
    else
        scale = inv.(max.(p .- 2 .* u, T(1e-4)))
        preconditioner = (v, y) -> (scale .* v, y)
    end
    # In single precision the recomputed linear residual can stagnate well
    # above eps(T), especially after division by the small crest coefficient.
    floor = T === Float32 ? min(sqrt(eps(T)), max(128eps(T), 16eps(T) / g.clustering)) : 32eps(T)
    return WaveContinuation.KrylovBordered(;
        preconditioner, restart = 50, maxiter = 120, rtol = max(T(rtol), floor),
    )
end

function _gravity_linear(op, f, b, solver)
    result = WaveContinuation.bordered_solve(op, f, b; solver)
    result.converged || throw(BabenkoConvergenceError(
        "The bordered gravity solve failed (backward error $(result.backward_error))",
        result.iterations, hypot(result.residual_x, result.residual_y)))
    return result.x, result.y
end

# The same last row fixes a crest (β = 0) or a value of ω (β = 1/2).
# The state and p remain unknown at a speed fold.
function _gravity_border(g, u, p, X, β)
    return (v, μ) -> (_gravity_action(g, u, p, X, v, μ), v[1] - β * μ)
end

_gravity_tol(::Type{T}) where {T} = max(T(5e-15), 20eps(T))

function _gravity_correct(g::BabenkoGrid{T}, u, p, target;
                          β = zero(T), rtol = 1e-9, miniter = 1, maxiter = 15) where {T}
    for it in 0:maxiter
        X = one(T) .+ apply_C(g, u)
        f = (p .- u ./ 2) .* u .- apply_Cinv(g, u .* X)
        e = u[1] - β * p - target
        defect = max(abs(e), norm(f, Inf))
        if isfinite(p) && p > 0 && isfinite(defect) && it >= miniter &&
           defect <= _gravity_tol(T) && minimum(X) > 0
            return (; u, p, it)
        end
        if it == maxiter || !isfinite(defect) || !isfinite(p) || p <= 0
            throw(BabenkoConvergenceError("The constrained gravity correction failed.", it, defect))
        end
        solver = _gravity_krylov(g, u, p, rtol)
        δu, δp = _gravity_linear(_gravity_border(g, u, p, X, β), -f, -e, solver)
        u = u .+ δu
        p += δp
    end
end

function _gravity_segment(g::BabenkoGrid{T}, seed, tangent, stop, step, max_steps) where {T}
    # Cache a copy of the last linearization point, local to this trace.
    last_u = fill(T(NaN), g.M)
    X = similar(last_u)
    function jvp(u, p, v, μ)
        if last_u != u
            copyto!(last_u, u)
            X .= one(T) .+ apply_C(g, u)
        end
        return _gravity_action(g, u, p, X, v, μ)
    end
    weights = copy(g.weights_half)
    weights[1] += one(T)
    monitor = WaveContinuation.MonitorFunction(:omega, _gravity_omega;
                                               event = :terminal, levels = T[stop])
    problem = WaveContinuation.ZeroProblem((u, p) -> _gravity_F(g, u, p);
        jvp, parameter_name = :froude_sq, monitors = [monitor],
        metric = WaveContinuation.WeightedMetric(weights))
    method = WaveContinuation.PALC(;
        step, min_step = step / 1000, max_step = step, max_steps,
        linear_solver = _gravity_krylov(g, seed.u, seed.p, 2e-9),
        controller = WaveContinuation.ContentController(; fast_iters = 5),
        polish_seed = false, detect_folds = false, newton_tol = _gravity_tol(T),
        max_angle = T(0.4))
    br = WaveContinuation.continue_branch(problem, seed.u, seed.p, method; tangent)
    if br.status !== :terminal || length(br) < 2 || !all(x -> x.valid, view(br.points, 1:(length(br)-1)))
        throw(BabenkoConvergenceError("Gravity PALC stopped before ω = $stop ($(br.status)).",
                                      length(br) - 1, br[end].residual_norm))
    end

    # A terminal point lies beyond the requested level and is invalid.
    # Use it for interpolation only, then solve the actual endpoint equation.
    l, r = br[end - 1], br[end]
    θ = (stop - l.monitors.omega) / (r.monitors.omega - l.monitors.omega)
    u = l.state .+ θ .* (r.state .- l.state)
    p = l.parameter + θ * (r.parameter - l.parameter)
    endpoint = _gravity_correct(g, u, p, (stop - one(T)) / 2; β = T(0.5))
    return br, endpoint
end

# Express the local tangent in units of crest height. Differentiate
# the same bordered equation a second time only during fold refinement.
function _gravity_tangent(g::BabenkoGrid{T}, u, p; second = false) where {T}
    X = one(T) .+ apply_C(g, u)
    op = _gravity_border(g, u, p, X, zero(T))
    solver = _gravity_krylov(g, u, p, second ? 2e-10 : 2e-9)
    t, s = _gravity_linear(op, zero(u), one(T), solver)
    second || return t, s
    rhs = t .^ 2 .+ 2 .* apply_Cinv(g, t .* apply_C(g, t)) .- (2s) .* t
    r, l = _gravity_linear(op, rhs, zero(T), solver)
    return t, s, r, l
end

# For the integral formulas see Dutykh and Clamond (2014), p. 89.
# Products with C can be transposed in the quadrature inner product.
function _gravity_observables(g, u, p, t, s)
    Cu = apply_C(g, u)
    X = 1 .+ Cu
    Ct = apply_C(g, t)
    Fr = sqrt(p)
    Q = inner_even(g, u, Cu)
    m = inner_even(g, u, X)
    E = (p * Q + inner_even(g, u .^ 2, X)) / 2
    dm = integrate_even(g, t .* X .+ u .* Ct)
    dFr = s / (2Fr)
    dE = s * Q / 2 + p * inner_even(g, t, Cu) +
         integrate_even(g, u .* t .* X .+ u .^ 2 .* Ct ./ 2)
    values = (mass = m, impulse = Fr * m, energy = E, froude = Fr)
    slopes = (mass = dm, impulse = Fr * dm + dFr * m, energy = dE, froude = dFr)
    return (; values, slopes)
end

function _gravity_curvatures(g, u, p, t, s, r, l, z)
    Cu, Ct, Cr = apply_C(g, u), apply_C(g, t), apply_C(g, r)
    X = 1 .+ Cu
    Fr = z.values.froude
    d2Fr = l / (2Fr) - s^2 / (4Fr^3)
    d2m = integrate_even(g, r .* X .+ 2 .* t .* Ct .+ u .* Cr)
    d2I = Fr * d2m + (s / Fr) * z.slopes.mass + d2Fr * z.values.mass
    d2E = l * inner_even(g, u, Cu) / 2 + 2s * inner_even(g, t, Cu) +
          p * (inner_even(g, r, Cu) + inner_even(g, t, Ct)) +
          integrate_even(g, (t .^ 2 .+ u .* r) .* X .+ 2 .* u .* t .* Ct .+ u .^ 2 .* Cr ./ 2)
    return (mass = d2m, impulse = d2I, energy = d2E, froude = d2Fr)
end

function _gravity_sample(g, u, p, v, μ, it)
    if !(v[1] > 0 && 2v[1] > μ)
        throw(BabenkoConvergenceError("The crest coordinate lost its orientation.", it, v[1]))
    end
    t, s = v ./ v[1], μ / v[1]
    z = _gravity_observables(g, u, p, t, s)
    return (; u, p, t, s, it, z...)
end

# A cubic between two accepted solutions supplies the Newton seed. Only
# the corrected wave and its implicit derivatives enter the scalar fold.
function _gravity_trial(g, left, right, a)
    width = right.u[1] - left.u[1]
    x = (a - left.u[1]) / width
    function interpolate(y, z, v, w)
        return (1 + 2x) * (1 - x)^2 * y + (3 - 2x) * x^2 * z +
               width * x * (1 - x)^2 * v - width * x^2 * (1 - x) * w
    end
    u0 = interpolate(left.u, right.u, left.t, right.t)
    p0 = interpolate(left.p, right.p, left.s, right.s)
    (; u, p) = _gravity_correct(g, u0, p0, a; rtol = 2e-10, miniter = 2)
    t, s, r, l = _gravity_tangent(g, u, p; second = true)
    z = _gravity_observables(g, u, p, t, s)
    curvature = _gravity_curvatures(g, u, p, t, s, r, l, z)
    return (; u, p, z..., curvature)
end

# Locating the fold of y = h(a) avoids assembling a dense wave Jacobian.
# A nonzero crest tangent is the transversality condition for this reduction.
function _gravity_extremum(g::BabenkoGrid{T}, left, right, key, index, refine) where {T}
    dl, dr = left.slopes[key], right.slopes[key]
    if !refine
        return abs(dl) < abs(dr) ? left : right
    end
    aL, aR = left.u[1], right.u[1]
    a0 = aL + (aR - aL) * (dl / (dl - dr))
    # Residual, Jacobian and second derivative are evaluated at the same
    # height several times. Cache only this scalar observable's trial waves.
    seed = _gravity_trial(g, left, right, a0)
    cache = Dict(a0 => seed)
    evaluate(a) = get!(() -> _gravity_trial(g, left, right, a), cache, a)
    function jet(U, Y)
        z = evaluate(U[1][1])
        h1, h2 = z.slopes[key], z.curvature[key]
        return ([z.values[key] - Y[1]], [h1 * U[2][1] - Y[2]],
                [h1 * U[3][1] + h2 * U[2][1]^2 / 2 - Y[3]])
    end
    reduced = WaveContinuation.ZeroProblem(
        (a, y) -> [evaluate(a[1]).values[key] - y];
        jacobian = (a, y) -> (reshape([evaluate(a[1]).slopes[key]], 1, 1), [-one(T)]),
        taylor = jet, parameter_name = key)
    # The fold residual uses a differentiated solution from a Krylov solve.
    # In single precision do not demand more than its relative accuracy.
    tol = max(a0 > T(0.82) ? T(3e-11) : T(1e-12), 64eps(T))
    T === Float32 && (tol = max(tol, 512eps(T), 16eps(T) / g.clustering))
    lp = WaveContinuation.locate_fold(reduced, [a0], seed.values[key];
        tol, maxiter = 8, bracket = (index, index + 1), label = key)
    a = lp.point.state[1]
    z = evaluate(a)
    if !(lp.converged && lp.diagnostics.is_quadratic_fold && aL <= a <= aR &&
         abs(z.slopes[key]) <= tol && (dr - dl) * z.curvature[key] > 0)
        throw(BabenkoConvergenceError("Could not refine the $key turning point.",
                                      lp.diagnostics.iterations, abs(z.slopes[key])))
    end
    return z
end

# Near the limiting wave the signs of the small invariant slopes can be
# lost in single precision. Re-solve just the fold data on the same grid
# with guard digits. Returned waves and scalar records keep the caller's T.
function _gravity_event_sample(g::BabenkoGrid{T}, z) where {T}
    eltype(z.u) === T && return z
    corrected = _gravity_correct(g, T.(z.u), T(z.p), T(z.u[1]))
    t, s = _gravity_tangent(g, corrected.u, corrected.p)
    return _gravity_sample(g, corrected.u, corrected.p, t, s, corrected.it)
end

function _gravity_events!(events, g, left, right, index, scales, refine)
    T = typeof(scales.depth)
    for key in keys(events)
        dl, dr = left.slopes[key], right.slopes[key]
        (dl > 0 >= dr || dl < 0 <= dr) || continue
        kind = dl > 0 ? :maximum : :minimum
        z = _gravity_extremum(g, left, right, key, index, refine)
        push!(events[key], (; kind, omega = T(_gravity_omega(z.u, z.p)),
            amplitude = T(z.u[1]) * scales.depth, froude = T(z.values.froude),
            value = T(z.values[key]) * scales[key]))
    end
end

# The height cutoffs choose a pilot grid for a prescribed amplitude. The
# actual stage is selected by the corrected ω, including for tall seeds.
# Columns are ω_end, conservative height estimate, N, q and maximum step.
const _STEEP_GRIDS = ((0.925, 0.795, 2048, 0.04, 0.009),
                      (0.975, 0.820, 3584, 0.02, 0.005),
                      (0.990, 0.827, 6144, 0.009, 0.002),
                      (0.997, 0.8316, 12288, 0.004, 0.0005),
                      (1.000, 1.000, 24576, 0.002, 0.0002))

# For Float32, smaller crest spacings amplify roundoff in Cη more than
# they reduce the discretization error. Keep the last stage coarser.
_steep_grids(::Type) = _STEEP_GRIDS
_steep_grids(::Type{Float32}) = (_STEEP_GRIDS[1], _STEEP_GRIDS[2],
                                (1.0, 1.0, 4096, 0.01, 0.0005))

function _steep_grid(a::T, omega::T) where {T}
    for (limit, height, n, q, _) in _steep_grids(T)
        if a <= T(height) && omega <= T(limit)
            return n, T(q)
        end
    end
    throw(ArgumentError("Give a relative crest height and omega below one."))
end

# Each tuple specifies the upper ω, full node count, clustering, half-length
# and maximum metric step. A longer interval resolves the small initial wave.
function _gravity_stages(::Type{T}, a, stop, N, L, step, stages) where {T}
    base_N = _check_even_size(N)
    base_L = _check_positive_float(T, L, "L")
    ds = _check_positive_float(T, step, "step")
    schedule = Tuple{T,Int,T,T,T}[]
    if isnothing(stages)
        length1 = max(base_L, ceil(T(36) / sqrt(3a / (1 + a))))
        size1 = 128 * ceil(Int, 9 * length1 / 110)
        defaults = ((0.16, size1, 1.0, length1, 0.05),
                    (0.45, 1152, 0.46, 68, 0.05),
                    (0.70, 1280, 0.20, 46, 0.04),
                    (0.84, 1536, 0.075, 40, 0.015),
                    ((ω, n, q, 40, h) for (ω, _, n, q, h) in _steep_grids(T))...)
        for (limit, n, q, len, h) in defaults
            push!(schedule, (T(limit), max(base_N, n), T(q),
                             isone(q) ? length1 : min(base_L, T(len)), min(ds, T(h))))
        end
    else
        for (limit, n, q, len, h) in stages
            ω = _check_positive_float(T, limit, "stage omega")
            isempty(schedule) || ω > last(schedule)[1] ||
                throw(ArgumentError("Stage endpoints must increase strictly."))
            push!(schedule, (ω, _check_even_size(n), _check_clustering(T, q),
                             _check_positive_float(T, len, "stage L"),
                             _check_positive_float(T, h, "stage step")))
        end
        isempty(schedule) && throw(ArgumentError("Supply at least one gravity stage."))
        last(schedule)[1] >= stop || throw(ArgumentError("The last stage must reach omega_max."))
    end
    return schedule
end

# Start with the small-amplitude seed of Dutykh and Clamond (2014), Eq. (3.3).
# For taller initial waves, approach the requested crest in bounded increments.
function _gravity_seed(g::BabenkoGrid{T}, a; maxiter = 15) where {T}
    a0 = min(a, T(0.35))
    κ = sqrt(3a0 / (1 + a0))
    u = a0 ./ cosh.(κ .* g.xi_half ./ 2) .^ 2
    seed = _gravity_correct(g, u, tan(κ) / κ, a0; maxiter)
    while a0 < a
        a0 = min(a, a0 + T(0.08))
        seed = _gravity_correct(g, seed.u, seed.p, a0; maxiter)
    end
    return seed
end

function _gravity_start(schedule, a::T, custom) where {T}
    # A uniform pilot can miss the crest entirely near the limiting wave.
    i = 1
    if !custom && a > T(0.55)
        q = a > T(0.78) ? last(_steep_grid(a, zero(T))) : T(0.075)
        i = findfirst(stage -> stage[3] == q, schedule)
    end
    for _ in eachindex(schedule)
        _, n, q, len, _ = schedule[i]
        g = BabenkoGrid(T, n, len; clustering = q)
        seed = _gravity_seed(g, a)
        ω = _gravity_omega(seed.u, seed.p)
        j = something(findfirst(stage -> ω <= stage[1] + 8eps(T), schedule), lastindex(schedule))
        i == j && return g, seed, i
        i = j
    end
    throw(BabenkoConvergenceError("Could not resolve the starting gravity stage", length(schedule), T(Inf)))
end

function _gravity_wave(g, z, scales; fixed_crest = false, method = :continuation,
                       polish_tol = sqrt(eps(eltype(g))) / 256)
    u, p, it = z.u, z.p, z.it
    # The raw equation resolves short-wave defects that are attenuated
    # in F. Keep the prescribed initial crest or the current ω fixed,
    # including at a clipped endpoint, and retain the actual raw residual.
    β = fixed_crest ? zero(p) : one(p) / 2
    raw = babenko_residual(g, u, sqrt(p)^2)
    for _ in 1:2
        norm(raw, Inf) <= polish_tol && break
        X = 1 .+ apply_C(g, u)
        solver = _gravity_krylov(g, u, p, 1e-9)
        op = _gravity_border(g, u, p, X, β)
        du, dp = _gravity_linear(op, -apply_Cinv(g, raw), zero(p), solver)
        trial = u .+ du
        isfinite(p + dp) && p + dp > 0 && all(isfinite, trial) || break
        candidate = babenko_residual(g, trial, sqrt(p + dp)^2)
        norm(candidate, Inf) < norm(raw, Inf) || break
        u, p, raw = trial, p + dp, candidate
        it += 1
    end
    isfinite(norm(raw, Inf)) ||
        throw(BabenkoConvergenceError("Nonfinite gravity residual", it, norm(raw, Inf)))
    return _build_wave(g, u, sqrt(p); depth = scales.depth, gravity = scales.gravity,
                       density = scales.density, iterations = it, residual = norm(raw, Inf),
                       method)
end

"""
    trace_gravity_branch(; start_amplitude = 0.05, omega_max = 0.9961,
                         T = Float64, depth = 1, gravity = 1, density = 1,
                         refine_turning_points = true, N = 384, L = 110,
                         stages = nothing, step = 0.05, max_steps = 180)

Trace the gravity solitary-wave branch through its speed folds.

The starting height `start_amplitude = a/d` is relative to depth. The stopping
coordinate of [Tanaka (1986)](@cite:Tanaka1986) is `ω = 1 − Fr² + 2a/d`.
The initial stage is chosen from the corrected seed’s `ω`. A seed already at or above the requested
level gives a one-wave branch. The default interval includes the first maxima
and minima of mass, impulse, energy and Froude number. It ends before the
limiting crest discussed by [Maklakov (2002)](@cite:Maklakov2002).

The pseudo-arclength method of [Keller (1986)](@cite:Keller1986) uses a
matrix-free bordered solve with GMRES [Saad and Schultz (1986)](@cite:Saad1986).
The crest map of
[Lushnikov et al. (2017)](@cite:Lushnikov2017) is tightened between stages.
The default schedule uses `N` as a minimum, `L` as the initial half-length
(extended for very small waves), and `step` as an upper bound. Supply
`stages` as increasing tuples `(omega_stop, N, clustering, L, step)` for a
custom schedule. The limit `max_steps` applies to each stage. The relative
Krylov tolerance has a grid-dependent floor between `128eps(T)` and `sqrt(eps(T))`
for `Float32`, or `32eps(T)` otherwise.
The nonlinear correction uses `max(5e-15, 20eps(T))` on the preconditioned
equation. On strongly clustered `Float32` grids the refined fold calculation
uses `Float64` guard digits on the same grid. Increasing precision
alone therefore does not guarantee more accurate fold locations.

The result is a [`SolitaryBranch`](@ref). Each list in `turning_points`
contains records `(kind, omega, amplitude, froude, value)` in increasing ω.
The amplitude and invariant values have the same units as [`invariants`](@ref).
The default uses analytical derivatives and `WaveContinuation.locate_fold`
on the graph of each observable against height, using the bordered formulation
of [Govaerts (2000)](@cite:Govaerts2000). Without refinement the
reported point is the sampled bracket endpoint with smaller absolute slope.

```jldoctest
julia> using Babenko

julia> br = trace_gravity_branch(start_amplitude = 0.5, omega_max = 0.92);

julia> round(only(br.turning_points.froude).value; digits = 6)
1.294211
```
"""
function trace_gravity_branch(;
    T::Type{<:AbstractFloat} = Float64,
    start_amplitude::Real = 0.05,
    omega_max::Real = 0.9961,
    depth::Real = one(T),
    gravity::Real = one(T),
    density::Real = one(T),
    N::Integer = 384,
    L::Real = 110,
    stages::Union{Nothing, AbstractVector} = nothing,
    step::Real = 0.05,
    max_steps::Integer = 180,
    refine_turning_points::Bool = true,
)
    a = _check_positive_float(T, start_amplitude, "start_amplitude")
    a < one(T) || throw(ArgumentError("Give a relative crest height below one."))
    stop = _check_positive_float(T, omega_max, "omega_max")
    stop < one(T) || throw(ArgumentError("Give omega_max strictly between zero and one."))
    max_steps > 0 || throw(ArgumentError("Give a positive step budget per stage."))
    d = _check_positive_float(T, depth, "depth")
    grav = _check_positive_float(T, gravity, "gravity")
    ρ = _check_positive_float(T, density, "density")
    scales = (depth = d, gravity = grav, density = ρ, mass = ρ * d^2,
              impulse = ρ * d^2 * sqrt(grav * d), energy = ρ * grav * d^3, froude = one(T))
    schedule = _gravity_stages(T, a, stop, N, L, step, stages)
    g, seed, start = _gravity_start(schedule, a, !isnothing(stages))
    waves = SolitaryWave{T}[_gravity_wave(g, seed, scales; fixed_crest = true)]
    events = (mass = NamedTuple[], impulse = NamedTuple[], energy = NamedTuple[], froude = NamedTuple[])
    tangent = nothing

    for i in start:lastindex(schedule)
        _gravity_omega(seed.u, seed.p) >= stop - 8eps(T) && break
        ω_end, n, q, len, ds = schedule[i]
        limit = min(ω_end, stop)
        _gravity_omega(seed.u, seed.p) >= limit - 8eps(T) && continue
        if i > start
            next_grid = BabenkoGrid(T, n, len; clustering = q)
            u = regrid_even(g, seed.u, next_grid)
            seed = _gravity_correct(next_grid, u, seed.p, seed.u[1]; rtol = 1e-10, miniter = 2)
            if !isnothing(tangent)
                tangent = (regrid_even(g, tangent[1], next_grid), tangent[2])
            end
            g = next_grid
        end
        br, endpoint = _gravity_segment(g, seed, tangent, limit, ds, max_steps)
        tangent = _gravity_tangent(g, endpoint.u, endpoint.p)
        # Re-evaluate the left seam on this grid for derivative bracketing,
        # without returning two copies of that physical wave.
        left = _gravity_sample(g, seed.u, seed.p, br[1].tangent_state, br[1].tangent_param, seed.it)
        event_grid = T === Float32 && refine_turning_points && q <= T(0.04) ?
                     BabenkoGrid(Float64, n, len; clustering = q) : g
        left_event = _gravity_event_sample(event_grid, left)
        for j in 2:length(br)
            if j == length(br)
                right = _gravity_sample(g, endpoint.u, endpoint.p, tangent..., endpoint.it)
            else
                pt = br[j]
                right = _gravity_sample(g, pt.state, pt.parameter, pt.tangent_state, pt.tangent_param,
                                        pt.newton_iters)
            end
            if !(right.u[1] > left.u[1] &&
                 _gravity_omega(right.u, right.p) > _gravity_omega(left.u, left.p))
                throw(BabenkoConvergenceError("The stage did not advance in crest height and ω.",
                                              j, br[j].residual_norm))
            end
            right_event = _gravity_event_sample(event_grid, right)
            _gravity_events!(events, event_grid, left_event, right_event, length(waves), scales,
                             refine_turning_points)
            left_event = right_event
            push!(waves, _gravity_wave(g, right, scales))
            left = right
        end
        seed = endpoint
    end

    invs = map(invariants, waves)
    if isnothing(stages)
        for j in unique((firstindex(waves), lastindex(waves)))
            waves[j].eta_half[1] > T(0.78) && _check_steep_resolution(waves[j], invs[j])
        end
    end
    return SolitaryBranch{T}(waves, T[z.froude for z in invs], T[z.bond for z in invs],
        T[z.amplitude for z in invs], T[_gravity_omega(w.eta_half, w.froude^2) for w in waves],
        T[z.mass for z in invs], T[z.impulse for z in invs], T[z.energy for z in invs],
        events, :froude_sq)
end

"""
    trace_capillary_gravity_branch(seed::SolitaryWave; parameter = :froude_sq,
                                   direction = 1, step = 0.08, max_steps = 40,
                                   parameter_bounds = nothing)

Continue a capillary–gravity wave in squared Froude number or Bond number.

Start from a converged `seed`. The default `parameter = :froude_sq` varies
`Fr²` at fixed `Bo` with the sign of the seed. Choose `:bond` to vary `Bo`
at fixed signed `Fr`. The initial `direction` is +1 for increasing or −1 for
decreasing parameter. The initial arclength step is `step`. The trace stops
at a parameter boundary or after `max_steps` accepted steps. A failed
correction or invalid point raises [`BabenkoConvergenceError`](@ref).

Supply `parameter_bounds = (lower, upper)` in the selected coordinate.
Default bounds for `Fr²` are `(0.01, 0.99)` for depression waves and
`(1.005, 1.70)` for elevation waves. The corresponding `Bo` bounds are
`(0.34, 2.0)` and `(0, 0.33)`.

The returned [`SolitaryBranch`](@ref) stores `turning_points = (folds = records,)`.
Each `WaveContinuation.SpecialPoint` in `records` has `kind = :LP`, a `point`
with `state` and `parameter`, a `bracket` of branch indices, `residual`,
`converged`, `label` and `diagnostics`. The list is empty when no parameter
fold was detected. These records concern the continuation parameter alone.

```jldoctest
julia> using Babenko

julia> w = solitary_wave(froude = -0.6, bond = 0.46, N = 256);

julia> br = trace_capillary_gravity_branch(w; parameter = :bond,
                                          step = 0.01, max_steps = 1);

julia> last(br.bond) > w.bond && last(br.froude) == w.froude
true
```
"""
function trace_capillary_gravity_branch(
    seed::SolitaryWave{T};
    parameter::Symbol = :froude_sq,
    direction::Integer = 1,
    step::Real = 0.08,
    max_steps::Integer = 40,
    parameter_bounds::Union{Nothing, Tuple{Real, Real}} = nothing,
) where {T<:AbstractFloat}
    parameter in (:froude_sq, :bond) ||
        throw(ArgumentError("Got parameter = :$parameter. Choose :froude_sq or :bond."))
    g = seed.grid
    d, grav, ρ = seed.depth, seed.gravity, seed.density
    Fr_sign = seed.froude < zero(T) ? -one(T) : one(T)

    zp = babenko_problem(g; bond = seed.bond, parameter = parameter,
                         fixed_froude = seed.froude)
    p0 = parameter === :froude_sq ? seed.froude^2 : seed.bond
    pbounds = if !isnothing(parameter_bounds)
        (T(parameter_bounds[1]), T(parameter_bounds[2]))
    elseif parameter === :froude_sq
        seed.bond > one(T) / T(3) ? (T(0.01), T(0.99)) : (T(1.005), T(1.70))
    else
        seed.froude^2 < one(T) ? (T(0.34), T(2.0)) : (zero(T), T(0.33))
    end

    palc = WaveContinuation.PALC(
        step = T(step),
        min_step = T(1e-5),
        max_step = max(T(step) * T(2), T(0.25)),
        max_steps = Int(max_steps),
        direction = Int(direction),
        corrector = WaveContinuation.MoorePenroseCorrector(),
        linear_solver = WaveContinuation.BEMBordered(),
        newton_tol = max(T(1e-11), T(100) * eps(T)),
        detect_folds = true,
        detect_branch_points = false,
        parameter_bounds = pbounds,
    )
    br = WaveContinuation.continue_branch(zp, seed.eta_half, p0, palc)

    if br.status in (:corrector_failed, :tangent_failed) || !all(bp -> bp.valid, br.points)
        throw(BabenkoConvergenceError("Capillary continuation stopped with status $(br.status)",
                                      length(br) - 1, br[end].residual_norm))
    end
    waves = SolitaryWave{T}[]
    for bp in br.points
        Fr_bp = parameter === :froude_sq ? Fr_sign * sqrt(bp.parameter) : seed.froude
        Bo_bp = parameter === :froude_sq ? seed.bond : bp.parameter
        push!(waves, _build_wave(
            g, copy(bp.state), Fr_bp;
            bond = Bo_bp, depth = d, gravity = grav, density = ρ,
            iterations = bp.newton_iters, method = :continuation,
        ))
    end

    invs = [invariants(w) for w in waves]
    return SolitaryBranch{T}(
        waves,
        T[x.froude for x in invs],
        T[x.bond for x in invs],
        T[x.amplitude for x in invs],
        T[x.omega for x in invs],
        T[x.mass for x in invs],
        T[x.impulse for x in invs],
        T[x.energy for x in invs],
        (folds = WaveContinuation.folds(br),),
        parameter,
    )
end
