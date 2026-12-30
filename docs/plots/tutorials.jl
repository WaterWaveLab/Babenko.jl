# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Reuse the four checked lessons, including their grids, continuation and precision.
include("../examples/tut_solitary.jl")
include("../examples/tut_turning_points.jl")
include("../examples/tut_kinematics.jl")
include("../examples/tut_capillary_gravity.jl")

function record(f, dir, name, columns)
    open(joinpath(dir, name * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, columns)
        f((values...) -> println(io, join(values, ",")))
    end
end

# The conformal grid is nonuniform in physical space. Keep each abscissa with its
# ordinate, in physical units, and reflect only the positive half at the crest.
function profile(dir, name, w)
    record(dir, name, "x,eta") do row
        for (x, y) in zip(w.xs_half, w.eta_half)
            row(w.depth * x, w.depth * y)
        end
    end
end

function solitary_data(dir)
    profile(dir, "euler", sol_wave)
    profile(dir, "steep", sol_steep)
    profile(dir, "coast", sol_si)
    record(dir, "nodes", "x,eta") do row
        foreach(row, sol_xgrid, sol_unif.eta)
    end

    # The static comparison isolates the two height laws at leading KdV width
    # (Korteweg and de Vries, 1895, p. 424, Grimshaw, 1971, p. 614).
    x = sol_wave.xs_half
    kdv(h) = h .* sech.(sqrt(3h) .* x ./ 2).^2
    record(dir, "estimates", "x,squared,linear") do row
        foreach(row, x, kdv(sol_a_kdv), kdv(2(sol_Fr - 1)))
    end
    # Fixed Fr would preclude any phase difference. Use the library's prescribed
    # height profile and corresponding cubic squared-speed estimate for travel.
    d = sol_si.depth
    c = grimshaw_froude(sol_a_kdv) * sqrt(sol_si.gravity * d)
    @assert c < sol_si_inv.speed
    record(dir, "trial", "x,eta") do row
        foreach(row, d .* x, d .* kdv_amplitude_profile(x, sol_a_kdv))
    end
    record(dir, "gravity", "kappa,c_euler,c_trial") do row
        row(sol_kappa, sol_si_inv.speed, c)
    end
    a, b = searchsortedfirst.(Ref(x), (8.0, 20.0))
    slope = log(sol_wave.eta_half[a] / sol_wave.eta_half[b]) / (x[b] - x[a])
    @assert abs(slope - sol_kappa) < 0.001
end

function turning_data(dir)
    record(dir, "crest", "x,reference,uniform,clustered") do row
        x = range(-0.6, 0.6; length = 401)
        foreach(row, x, (sample_uniform(w, x).eta for w in (tp_w90, tp_unif, tp_clust))...)
    end
    profile(dir, "uniform", tp_unif)
    profile(dir, "clustered", tp_clust)
    record(dir, "errors", "height,bernoulli") do row
        for (w, e) in ((tp_unif, tp_err_u), (tp_clust, tp_err_c))
            row(e, invariants(w).bernoulli_residual)
        end
    end
    profile(dir, "lower", tp_w_low)
    profile(dir, "upper", tp_w_hi)
    record(dir, "twins", "mass,impulse,energy") do row
        for i in (tp_ilow, tp_ihi)
            row(i.mass, i.impulse, i.energy)
        end
    end

    # Each frame belongs to one computed steady wave. The eight refined events
    # lie between continuation steps and have their own coordinates.
    record(dir, "branch", "omega,height,froude,energy,mass,impulse") do row
        foreach(row, tp_br.omega, tp_br.amplitude, tp_br.froude, tp_br.energy,
                tp_br.mass, tp_br.impulse)
    end
    record(dir, "folds", "omega,value") do row
        for p in (tp_maxima..., tp_minima...)
            row(p.omega, p.value)
        end
    end
    record(dir, "profiles", "frame,x,eta") do row
        for (j, w) in enumerate(tp_br.waves)
            for (x, y) in zip(w.xs_half, w.eta_half)
                row(j, x, y)
                x > 2 && break
            end
        end
    end
end

function kinematics_data(dir)
    profile(dir, "surface", kin_wave)
    z = range(-1, kin_inv.amplitude; length = 161)
    fields = bulk_fields(kin_wave, [(0.0, h) for h in z])
    @assert maximum(abs(f.velocity[2]) for f in fields) < 1e-12
    record(dir, "column", "z,u,w,pressure,average") do row
        for (h, f) in zip(z, fields)
            row(h, f.velocity..., f.pressure, kin_u_shallow)
        end
    end
    delta = 10.0 .^ range(-1, -10; length = 46)
    points = [(0.0, kin_inv.amplitude - h) for h in delta]
    ref = bulk_fields(kin_wave, points)
    errors(method) = [hypot((f.velocity .- r.velocity)...) for
                      (f, r) in zip(bulk_fields(kin_wave, points; method), ref)]
    plain, bary = errors(:cauchy), errors(:cauchy_barycentric)
    @assert isapprox(plain[end], kin_err_plain) && maximum(bary) < 1e-13
    record(dir, "probe", "depth,plain,barycentric") do row
        foreach(row, delta, plain, bary)
    end
    record(dir, "lines", "level,x,z") do row
        for line in streamlines(kin_si, -1.0:0.125:0.0; α = -6.0:0.025:6.0)
            for (x, z) in zip(line.x, line.z)
                row(line.level, x, z)
            end
        end
    end
    bed = [(x, -kin_si.depth) for x in -36.0:0.2:36.0]
    record(dir, "bed", "x,pressure,u,w") do row
        for (p, f) in zip(bed, subsurface_kinematics(kin_prob_si, kin_si, bed))
            @assert abs(f.velocity[2]) < 1e-12
            row(p[1], f.pressure / 1000, f.velocity...)
        end
    end
    record(dir, "paths", "level,t,x,z,drift,c") do row
        for level in 0.0:-0.25:-1.0
            path = particle_trajectory(kin_wave, 0.0, level, (-28.0, 28.0); steps = 2800)
            dx = stokes_drift(kin_wave, level)
            @assert abs(path.x[end] - path.x[1] - dx) < 1e-8
            @assert abs(path.z[end] - level) < 1e-9
            for (t, x, z) in zip(path.t, path.x, path.z)
                row(level, t, x, z, dx, kin_inv.speed)
            end
        end
    end
end

function capillary_data(dir)
    cases = (cg_dep, cg_osc_36, cg_osc_34, cg_fine)
    record(dir, "regimes", "s,bond,translation") do row
        for (name, w) in zip(("monotone", "osc36", "osc34", "ripples"), cases)
            profile(dir, name, w)
            row(w.froude^2, w.bond, invariants(w).flux_speed)
        end
    end
    # Parametrise the minimum B_s(q²) by q, using the stationary equation
    # from the manual. Retain only the depression domain Bo > 1/3.
    record(dir, "threshold", "s,bond") do row
        for q in range(0.01, pi - 0.01; length = 601)
            s = 2sin(q)^2 / (q * (q + sin(q) * cos(q)))
            b = (1 - s * q * cot(q)) / q^2
            b > 1/3 && row(s, b)
        end
    end
    profile(dir, "coarse", cg_gsw)
    record(dir, "defects", "N,raw,corrected") do row
        for (n, i) in ((1024, cg_gsw_inv), (2048, cg_fine_inv))
            row(n, i.raw_bernoulli_residual, i.bernoulli_residual)
        end
    end
    profile(dir, "film", cg_cap_wave)
    # Match the decimal-input test on the SAME interval, including its rule
    # for counting decimal places. Binary precision is not an accuracy claim.
    binary = solitary_wave(froude = 1.066365888477383, N = 2048, L = 130.0)
    record(dir, "precision", "places,error") do row
        for h in (BigFloat(invariants(binary).amplitude), cg_height)
            places = count(n -> floor(BigInt, h * big(10)^n) ==
                                floor(BigInt, cg_target * big(10)^n), 1:34)
            row(places, Float64(abs(h - cg_target)))
        end
    end
end

mktempdir() do dir
    solitary_data(dir)
    turning_data(dir)
    kinematics_data(dir)
    capillary_data(dir)
    python = get(ENV, "PYTHON", "python3")
    script = joinpath(@__DIR__, "tutorials.py")
    run(`$python -B $script $dir`)
end
