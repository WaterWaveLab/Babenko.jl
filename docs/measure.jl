# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Deterministic generator of all CSV datasets in docs/data/ for Babenko.jl's
# figures, synchronized animation, and shared docs/numbers.json values.

using Babenko
using DoubleFloats: Double64
using FFTW: fft
using Printf: @sprintf
using WaterWaveBase: subsurface_velocity

const DATA_DIR = joinpath(@__DIR__, "data")
mkpath(DATA_DIR)

function write_csv(filename::String, header::Vector{String}, rows)
    path = joinpath(DATA_DIR, filename)
    open(path, "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, join(header, ","))
        for row in rows
            println(io, join(row, ","))
        end
    end
    println("Wrote ", path, " (", length(rows), " rows)")
end

# 1. Exact gravity profiles vs KdV and Petviashvili / Newton residual histories
function measure_profiles_and_convergence(w_near_limit::SolitaryWave)
    # Three prescribed crests and the final branch state at 99.8% of limiting height
    waves = [
        ("a020", solitary_wave(amplitude = 0.20, N = 1024)),
        ("a050", solitary_wave(amplitude = 0.50, N = 1024)),
        ("a075", solitary_wave(amplitude = 0.75, N = 1024, clustering = 0.2)),
        ("a831", w_near_limit),
    ]
    x_grid = collect(range(-8.0, 8.0; length = 321))
    rows = Vector{Any}[]
    for (tag, w) in waves
        su = sample_uniform(w, x_grid)
        inv = invariants(w)
        a = inv.amplitude
        κ_kdv = sqrt(3 * a / (1 + a))
        for i in eachindex(x_grid)
            x = x_grid[i]
            eta_kdv = a * sech(0.5 * κ_kdv * x)^2
            push!(rows, [tag, @sprintf("%.6f", x), @sprintf("%.12e", su.eta[i]),
                         @sprintf("%.12e", eta_kdv), @sprintf("%.10f", inv.froude),
                         @sprintf("%.10f", inv.omega)])
        end
    end
    write_csv("gravity_profiles.csv", ["case", "x", "eta_euler", "eta_kdv", "froude", "omega"], rows)

    # Newton starts on the clustered mesh after a separate uniform solve to tol = 1e-2.
    # Iteration zero in each history is the input to that solver.
    w_pet = solve_petviashvili(1.25; N = 4096, solver = PetviashviliSolver(record_history = true))
    g_n = BabenkoGrid(512, 36.0; clustering = 0.5)
    w_warm = solve_petviashvili(1.25; N = 512, L = 36.0,
                                solver = PetviashviliSolver(tol = 1e-2, maxiter = 100))
    eta_warm = regrid_even(w_warm.grid, w_warm.eta_half, g_n)
    w_newt = solve_newton(g_n, eta_warm, 1.25;
                          solver = NewtonSolver(record_history = true, tol = 1e-14))
    hist_rows = Vector{Any}[]
    # The Petviashvili history stores pre-update residuals. Append the returned state.
    for (k, r) in enumerate([w_pet.history; w_pet.residual])
        push!(hist_rows, ["petviashvili", k - 1, @sprintf("%.12e", max(r, 1e-16))])
    end
    for (k, r) in enumerate(w_newt.history)
        push!(hist_rows, ["newton", k - 1, @sprintf("%.12e", max(r, 1e-16))])
    end
    write_csv("solver_history.csv", ["method", "iter", "residual"], hist_rows)

    # Benchmark table (Fr = 1.066365888477383, Fr = 1.25, Fr = 1.290941713543984, a/d = 0.815)
    bench_cases = [
        ("Small (Fr = 1.06637)", solitary_wave(froude = 1.066365888477383, N = 2048)),
        ("Benchmark (Fr = 1.25)", w_pet),
        ("Steep (Fr = 1.29094)", solitary_wave(froude = 1.290941713543984, N = 2048, L = 40.0, clustering = 0.10, method = :newton)),
        ("Past speed fold (a = 0.815)", solitary_wave(amplitude = 0.815, N = 3072, L = 40.0, clustering = 0.015)),
    ]
    # A small integral defect alone can hide an unresolved crest.
    steep = invariants(last(bench_cases)[2])
    @assert round(steep.omega; digits = 6) == 0.958433
    @assert steep.bernoulli_residual < 1e-12
    brows = Vector{Any}[]
    for (label, w) in bench_cases
        inv = invariants(w)
        push!(brows, [
            label,
            @sprintf("%.12f", inv.froude),
            @sprintf("%.12f", inv.amplitude),
            @sprintf("%.12f", inv.omega),
            @sprintf("%.12f", inv.mass),
            @sprintf("%.12f", inv.impulse),
            @sprintf("%.12f", inv.energy),
            @sprintf("%.6e", inv.virial_residual),
            @sprintf("%.6e", inv.babenko_residual),
        ])
    end
    write_csv("gravity_benchmarks.csv",
              ["label", "froude", "amplitude", "omega", "mass", "impulse", "energy", "virial", "residual"], brows)
    return w_pet
end

# 2. Möbius crest-clustering efficiency sweep on steep waves (ω = 0.90 and ω = 0.983)
function measure_mobius_efficiency()
    rows = Vector{Any}[]
    # High-resolution references
    w_ref_90 = solitary_wave(omega = 0.90, N = 2048, L = 40.0, clustering = 0.04)
    a_ref_90 = invariants(w_ref_90).amplitude
    w_ref_983 = solitary_wave(omega = 0.983, N = 4096, L = 40.0, clustering = 0.01)
    a_ref_983 = invariants(w_ref_983).amplitude

    for (ω_tgt, a_ref, q_list, N_list) in (
        (0.90, a_ref_90, (1.0, 0.25, 0.08), (128, 256, 384, 512, 768, 1024, 1536, 2048)),
        (0.983, a_ref_983, (1.0, 0.10, 0.02), (256, 384, 512, 768, 1024, 1536, 2048)),
    )
        for q in q_list
            for N in N_list
                # Propagate failures so the sweep cannot silently omit a coarse grid.
                w = solitary_wave(omega = ω_tgt, N = N, L = 40.0, clustering = q)
                inv = invariants(w)
                a_err = max(abs(inv.amplitude - a_ref), 1e-16)
                vir = max(inv.virial_residual, 1e-16)
                push!(rows, [@sprintf("%.3f", ω_tgt), @sprintf("%.3f", q), N,
                             @sprintf("%.10e", a_err), @sprintf("%.10e", vir)])
            end
        end
    end
    write_csv("mobius_efficiency.csv", ["omega", "q", "N", "amp_err", "virial"], rows)
end

# 3. Full gravity branch past all eight extrema + animation frames
function measure_branch_and_animation()
    br = trace_gravity_branch(start_amplitude = 0.05, omega_max = 0.9961)
    rows = Vector{Any}[]
    for (i, w) in enumerate(br.waves)
        inv = invariants(w)
        push!(rows, [i, @sprintf("%.12f", inv.omega), @sprintf("%.12f", inv.amplitude),
                     @sprintf("%.12f", inv.froude), @sprintf("%.12f", inv.mass),
                     @sprintf("%.12f", inv.impulse), @sprintf("%.12f", inv.energy),
                     @sprintf("%.6e", inv.virial_residual)])
    end
    write_csv("gravity_branch.csv",
              ["idx", "omega", "amplitude", "froude", "mass", "impulse", "energy", "virial"], rows)

    # Turning points table (mass, impulse, energy, froude maxima and minima)
    tp_rows = Vector{Any}[]
    for (qname, list) in (
        ("mass", br.turning_points.mass),
        ("impulse", br.turning_points.impulse),
        ("energy", br.turning_points.energy),
        ("froude", br.turning_points.froude),
    )
        for tp in list
            push!(tp_rows, [qname, String(tp.kind), @sprintf("%.12f", tp.omega),
                            @sprintf("%.12f", tp.amplitude), @sprintf("%.12f", tp.froude),
                            @sprintf("%.12f", tp.value)])
        end
    end
    write_csv("turning_points.csv", ["quantity", "kind", "omega", "amplitude", "froude", "value"], tp_rows)

    # Select 24 smooth frames along the branch for the synchronized steepening animation
    x_anim = collect(range(-4.0, 4.0; length = 241))
    n_waves = length(br.waves)
    frame_indices = unique(round.(Int, range(1, n_waves; length = 24)))
    arows = Vector{Any}[]
    for (fidx, widx) in enumerate(frame_indices)
        w = br.waves[widx]
        inv = invariants(w)
        su = sample_uniform(w, x_anim)
        for j in eachindex(x_anim)
            push!(arows, [fidx, @sprintf("%.8f", inv.omega), @sprintf("%.8f", inv.amplitude),
                          @sprintf("%.8f", inv.froude), @sprintf("%.8f", inv.energy),
                          @sprintf("%.6f", x_anim[j]), @sprintf("%.10e", su.eta[j])])
        end
    end
    write_csv("branch_animation.csv",
              ["frame", "omega", "amplitude", "froude", "energy", "x", "eta"], arows)
    return br
end

# 4. Subsurface kinematics, near-crest barycentric error, streamlines, and Stokes drift
function measure_kinematics(w125::SolitaryWave)
    inv = invariants(w125)
    a = inv.amplitude
    # 2D interior field grid under Fr = 1.25 wave
    x_vals = collect(range(-4.5, 4.5; length = 91))
    s_vals = collect(range(0.0, 1.0; length = 41)) # fraction from bed (-1) to surface (eta)
    su = sample_uniform(w125, x_vals)
    frows = Vector{Any}[]
    for (ix, x) in enumerate(x_vals)
        ηx = su.eta[ix]
        pts = [(x, -1.0 + s * (ηx + 1.0 - 1e-6)) for s in s_vals]
        bfs = bulk_fields(w125, pts; method = :conformal)
        for (is_i, bf) in enumerate(bfs)
            z = pts[is_i][2]
            spd = hypot(bf.velocity[1], bf.velocity[2]) / inv.froude
            push!(frows, [ix, is_i, @sprintf("%.6f", x), @sprintf("%.6f", z),
                          @sprintf("%.10e", spd), @sprintf("%.10e", bf.pressure),
                          @sprintf("%.10e", bf.velocity[1]), @sprintf("%.10e", bf.velocity[2])])
        end
    end
    write_csv("subsurface_field.csv", ["ix", "iz", "x", "z", "speed_ratio", "pressure", "u", "w"], frows)

    # Moving-frame streamlines
    srows = Vector{Any}[]
    for lvl in (-1.0, -0.8, -0.6, -0.4, -0.2, 0.0)
        sl = streamline(w125, lvl)
        for j in eachindex(sl.x)
            if abs(sl.x[j]) <= 4.6
                push!(srows, [@sprintf("%.2f", lvl), @sprintf("%.6f", sl.x[j]), @sprintf("%.8f", sl.z[j])])
            end
        end
    end
    write_csv("streamlines.csv", ["level", "x", "z"], srows)

    # Near-crest accuracy comparison: plain Cauchy vs Gaussian-windowed barycentric Cauchy vs conformal
    # Include the precise offset quoted in the manual as well as the logarithmic sweep.
    d_list = sort!(unique!([10.0 .^ range(-12.0, -0.2; length = 35); 1e-10]))
    crows = Vector{Any}[]
    for δ in d_list
        pt = [(0.0, a - δ)]
        bc = bulk_fields(w125, pt; method = :conformal)[1]
        bk = bulk_fields(w125, pt; method = :cauchy)[1]
        bb = bulk_fields(w125, pt; method = :cauchy_barycentric)[1]
        ec = max(hypot(bc.velocity[1] - bk.velocity[1], bc.velocity[2] - bk.velocity[2]), 1e-16)
        eb = max(hypot(bc.velocity[1] - bb.velocity[1], bc.velocity[2] - bb.velocity[2]), 1e-16)
        push!(crows, [@sprintf("%.6e", δ), @sprintf("%.10e", ec), @sprintf("%.10e", eb),
                      @sprintf("%.12f", bc.velocity[1]), @sprintf("%.12f", bc.pressure)])
    end
    write_csv("near_crest_cauchy.csv", ["dist", "err_cauchy", "err_barycentric", "u_conf", "p_conf"], crows)

    # Lagrangian particle trajectories at 5 depths and Stokes drift profile vs lab-frame RK4
    trows = Vector{Any}[]
    for z0 in (0.0, -0.25, -0.50, -0.75, -1.0)
        traj = particle_trajectory(w125, 0.0, z0, (-18.0, 18.0); steps = 600)
        for k in 1:4:length(traj.t)
            push!(trows, [@sprintf("%.2f", z0), @sprintf("%.6f", traj.t[k]),
                          @sprintf("%.10f", traj.x[k]), @sprintf("%.10f", traj.z[k])])
        end
    end
    write_csv("particle_orbits.csv", ["z0", "t", "x", "z"], trows)

    drows = Vector{Any}[]
    c = w125.froude
    for z0 in collect(range(-1.0, 0.0; length = 21))
        sd_exact = stokes_drift(w125, z0)
        traj = particle_trajectory(w125, 0.0, z0, (-28.0, 28.0); steps = 1600)
        sd_ode = traj.x[end] - traj.x[1]
        # Lab-frame RK4 in (x,z) below the surface and in x along the surface.
        sd_rk4 = NaN
        if z0 in (-1.0, -0.75, -0.5, -0.25, 0.0)
            xl, zl = 0.0, z0
            n2d = 500
            t0_r, t1_r = -20.0, 20.0
            dt = (t1_r - t0_r) / n2d
            if z0 == 0.0
                # On the free surface, track exact surface horizontal velocity u_s(x - c t).
                usurf(x, t) = sample_uniform(w125, [x - c * t]).u[1]
                for k in 0:(n2d - 1)
                    tt = t0_r + k * dt
                    u1 = usurf(xl, tt)
                    u2 = usurf(xl + 0.5 * dt * u1, tt + 0.5 * dt)
                    u3 = usurf(xl + 0.5 * dt * u2, tt + 0.5 * dt)
                    u4 = usurf(xl + dt * u3, tt + dt)
                    xl += (dt / 6) * (u1 + 2u2 + 2u3 + u4)
                end
            else
                vlab(x, z, t) = only(subsurface_velocity(w125, [(x - c * t, z)]))
                for k in 0:(n2d - 1)
                    tt = t0_r + k * dt
                    u1, v1 = vlab(xl, zl, tt)
                    u2, v2 = vlab(xl + 0.5 * dt * u1, zl + 0.5 * dt * v1, tt + 0.5 * dt)
                    u3, v3 = vlab(xl + 0.5 * dt * u2, zl + 0.5 * dt * v2, tt + 0.5 * dt)
                    u4, v4 = vlab(xl + dt * u3, zl + dt * v3, tt + dt)
                    xl += (dt / 6) * (u1 + 2u2 + 2u3 + u4)
                    zl += (dt / 6) * (v1 + 2v2 + 2v3 + v4)
                end
            end
            sd_rk4 = xl
        end
        push!(drows, [@sprintf("%.4f", z0), @sprintf("%.12f", sd_exact),
                      @sprintf("%.12f", sd_ode), isnan(sd_rk4) ? "NaN" : @sprintf("%.12f", sd_rk4)])
    end
    write_csv("stokes_drift.csv", ["z0", "drift_exact", "drift_ode", "drift_rk4"], drows)
end

# 5. Capillary-gravity depression waves (resolving Dutykh2016a Figs. 3 & 5) and generalized solitary wave
function measure_capillary_gravity()
    cases = [
        ("bo046_fr06", -0.6, 0.46),
        ("bo040_fr06", -0.6, 0.40),
        ("bo036_fr07", -0.7, 0.36),
        ("bo034_fr075", -0.75, 0.34),
    ]
    rows = Vector{Any}[]
    srows = Vector{Any}[]
    for (tag, Fr, Bo) in cases
        w = solitary_wave(froude = Fr, bond = Bo, N = 1024)
        inv = invariants(w)
        r = tail_decay_roots(Fr; bond = Bo)
        push!(srows, [tag, @sprintf("%.4f", Fr), @sprintf("%.4f", Bo),
                      @sprintf("%.10f", inv.wave_height), @sprintf("%.10f", inv.mass),
                      @sprintf("%.10f", inv.capillary_energy), @sprintf("%.6e", inv.virial_residual),
                      @sprintf("%.10f", real(r.kappa)), @sprintf("%.10f", imag(r.kappa))])
        for j in eachindex(w.xs_half)
            x = w.xs_half[j]
            if x <= 18.0
                push!(rows, [tag, @sprintf("%.8f", x), @sprintf("%.12e", w.eta_half[j])])
            end
        end
    end
    write_csv("depression_profiles.csv", ["case", "x", "eta"], rows)
    write_csv("depression_summary.csv",
              ["case", "froude", "bond", "height", "mass", "vc", "virial", "kappa_re", "kappa_im"], srows)

    # Generalized solitary wave (Fr = 1.2, Bo = 0.25)
    L_cg = 17 * log(10) / tail_decay_rate(1.2)
    wg = solitary_wave(froude = 1.2, bond = 0.25, N = 1024, L = L_cg)
    inv_g = invariants(wg)
    k_rad = radiation_wavenumber(1.2, 0.25)
    grows = Vector{Any}[]
    for j in eachindex(wg.xs_half)
        push!(grows, [@sprintf("%.8f", wg.xs_half[j]), @sprintf("%.12e", wg.eta_half[j])])
    end
    write_csv("gsw_profile.csv", ["x", "eta"], grows)

    # Fourier spectrum of generalized solitary wave
    eta_full = vcat(wg.eta_half, reverse(wg.eta_half[2:(end - 1)]))
    spec = abs.(fft(eta_full)) ./ length(eta_full)
    sp_rows = Vector{Any}[]
    for m in 1:(wg.grid.M - 1)
        km = m * pi / wg.grid.L
        if km <= 15.0
            push!(sp_rows, [@sprintf("%.8f", km), @sprintf("%.12e", max(spec[m + 1], 1e-16)),
                            @sprintf("%.10f", k_rad), @sprintf("%.10f", inv_g.wave_height)])
        end
    end
    write_csv("gsw_spectrum.csv", ["k", "amp", "k_rad", "height"], sp_rows)
end

# 6. Multi-precision ladder (Float32 -> Float64 -> Double64 -> BigFloat-192)
function measure_precision_ladder()
    # Independent 34-digit reference at the decimal Froude number below.
    Fr_str = "1.066365888477383"
    a_reference = BigFloat("0.1382189387245734239592556073767537")
    rows = Vector{Any}[]

    # Float32
    w32 = solitary_wave(T = Float32, froude = Float32(1.066365888477383), N = 1024)
    i32 = invariants(w32)
    push!(rows, ["Float32", 24, @sprintf("%.6e", Float64(eps(Float32))),
                 @sprintf("%.6e", Float64(i32.babenko_residual)),
                 @sprintf("%.6e", Float64(i32.virial_residual)),
                 @sprintf("%.6e", Float64(abs(BigFloat(i32.amplitude) - a_reference)))])

    # Float64
    w64 = solitary_wave(T = Float64, froude = 1.066365888477383, N = 2048)
    i64 = invariants(w64)
    push!(rows, ["Float64", 53, @sprintf("%.6e", eps(Float64)),
                 @sprintf("%.6e", i64.babenko_residual),
                 @sprintf("%.6e", i64.virial_residual),
                 @sprintf("%.6e", Float64(abs(BigFloat(i64.amplitude) - a_reference)))])

    # Double64 (power-of-two N = 2048 for fast radix-2 GenericFFT)
    wdd = solitary_wave(T = Double64, froude = Double64(Fr_str), N = 2048, L = Double64("130"))
    idd = invariants(wdd)
    push!(rows, ["Double64", 106, @sprintf("%.6e", Float64(eps(Double64))),
                 @sprintf("%.6e", Float64(idd.babenko_residual)),
                 @sprintf("%.6e", Float64(idd.virial_residual)),
                 @sprintf("%.6e", Float64(abs(BigFloat(idd.amplitude) - a_reference)))])

    # BigFloat (192-bit, ~58 decimal digits, radix-2 N = 4096)
    setprecision(BigFloat, 192) do
        a_reference_bf = BigFloat("0.1382189387245734239592556073767537")
        wbf = solitary_wave(T = BigFloat, froude = BigFloat(Fr_str), N = 4096, L = BigFloat("160"))
        ibf = invariants(wbf)
        # Floor the displayed amplitude difference at 1e-34. Keep both residuals uncensored.
        push!(rows, ["BigFloat (192-bit)", 192, @sprintf("%.6e", Float64(eps(BigFloat))),
                     @sprintf("%.6e", Float64(ibf.babenko_residual)),
                     @sprintf("%.6e", Float64(ibf.virial_residual)),
                     @sprintf("%.6e", max(Float64(abs(ibf.amplitude - a_reference_bf)), 1e-34))])
    end
    write_csv("precision_ladder.csv", ["type", "bits", "eps", "babenko_res", "virial_res", "amp_err"], rows)
end

println("Measuring Babenko.jl documentation datasets...")
br_full = measure_branch_and_animation()
w125 = measure_profiles_and_convergence(br_full.waves[end])
measure_mobius_efficiency()
measure_kinematics(w125)
measure_capillary_gravity()
measure_precision_ladder()
println("All CSV datasets generated cleanly.")
