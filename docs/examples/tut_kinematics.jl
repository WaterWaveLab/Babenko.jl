# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Tutorial 3: Subsurface kinematics, near-crest Cauchy guard, and Stokes drift.
using Babenko, WaterWaveBase

kin_wave = solitary_wave(froude = 1.25, N = 2048)
kin_inv = invariants(kin_wave)
kin_u_shallow = kin_inv.froude * kin_inv.amplitude / (1.0 + kin_inv.amplitude)
kin_sv = surface_velocity(kin_wave)
kin_u_crest = maximum(kin_sv.u)

println("Shallow-water horizontal speed estimate = ", round(kin_u_shallow; digits = 6))
println("Euler crest fluid speed                 = ", round(kin_u_crest; digits = 6))
println("Dynamic pressure on the crest          = ", round(kin_inv.amplitude; digits = 6))

@assert kin_u_crest > kin_u_shallow
##
kin_pts = [(0.0, -0.5), (0.8, -0.3), (-1.5, -0.6)]
kin_conf = bulk_fields(kin_wave, kin_pts; method = :conformal)
kin_cau = bulk_fields(kin_wave, kin_pts; method = :cauchy)
kin_bary = bulk_fields(kin_wave, kin_pts; method = :cauchy_barycentric)

function kin_errors(reference, samples)
    pairs = zip(reference, samples)
    vel = maximum(hypot((a.velocity .- b.velocity)...) for (a, b) in pairs)
    acc = maximum(hypot((a.acceleration .- b.acceleration)...) for (a, b) in pairs)
    pre = maximum(abs(a.pressure - b.pressure) for (a, b) in pairs)
    return (velocity = vel, acceleration = acc, pressure = pre)
end

for (name, samples) in (("Plain", kin_cau), ("Barycentric", kin_bary))
    errors = kin_errors(kin_conf, samples)
    println(name, " Cauchy errors below 1e-13 in velocity, acceleration and pressure = ",
            all(x -> x < 1e-13, errors))
    @assert errors.velocity < 1e-13
    @assert errors.acceleration < 1e-13
    @assert errors.pressure < 1e-13
end
println("Mid-depth dynamic pressure under the crest = ",
        round(kin_conf[1].pressure; digits = 8))
##
kin_near_pt = [(0.0, kin_inv.amplitude - 1e-10 * kin_wave.depth)]
kin_nc_conf = only(bulk_fields(kin_wave, kin_near_pt; method = :conformal))
kin_nc_plain = only(bulk_fields(kin_wave, kin_near_pt; method = :cauchy))
kin_nc_bary = only(bulk_fields(kin_wave, kin_near_pt; method = :cauchy_barycentric))

kin_err_plain = hypot(kin_nc_conf.velocity[1] - kin_nc_plain.velocity[1],
                      kin_nc_conf.velocity[2] - kin_nc_plain.velocity[2])
kin_err_bary = hypot(kin_nc_conf.velocity[1] - kin_nc_bary.velocity[1],
                     kin_nc_conf.velocity[2] - kin_nc_bary.velocity[2])
println("Velocity at 1e-10 d below the crest on N = 2048")
println("  Plain Cauchy error = ", round(kin_err_plain; sigdigits = 3))
println("  Barycentric error < 1e-13 = ", kin_err_bary < 1e-13)
@assert kin_err_plain > 1e6
@assert kin_err_bary < 1e-13

kin_above = [(0.0, kin_inv.amplitude + 0.05 * kin_wave.depth)]
for method in (:conformal, :cauchy_barycentric)
    rejected = try
        bulk_fields(kin_wave, kin_above; method = method)
        false
    catch err
        err isa DomainError || rethrow()
        true
    end
    println("Above the surface, ", method, " raises DomainError = ", rejected)
    @assert rejected
end
##
kin_sd_surf = stokes_drift(kin_wave, 0.0)
kin_sd_mid = stokes_drift(kin_wave, -0.5)
kin_sd_bed = stokes_drift(kin_wave, -1.0)
kin_traj = particle_trajectory(kin_wave, 0.0, -0.5, (-28.0, 28.0); steps = 1600)
kin_ode_dx = kin_traj.x[end] - kin_traj.x[1]

function kin_rk4_drift(w, z0, tspan, nsteps)
    c = invariants(w).speed
    dt = (tspan[2] - tspan[1]) / nsteps
    xl, zl = 0.0, z0
    for k in 0:(nsteps - 1)
        t = tspan[1] + k * dt
        u1, v1 = only(subsurface_velocity(w, [(xl - c * t, zl)]))
        u2, v2 = only(subsurface_velocity(w, [(xl + 0.5 * dt * u1 - c * (t + 0.5 * dt), zl + 0.5 * dt * v1)]))
        u3, v3 = only(subsurface_velocity(w, [(xl + 0.5 * dt * u2 - c * (t + 0.5 * dt), zl + 0.5 * dt * v2)]))
        u4, v4 = only(subsurface_velocity(w, [(xl + dt * u3 - c * (t + dt), zl + dt * v3)]))
        xl += (dt / 6) * (u1 + 2u2 + 2u3 + u4)
        zl += (dt / 6) * (v1 + 2v2 + 2v3 + v4)
    end
    return xl
end

kin_rk4_mid = kin_rk4_drift(kin_wave, -0.5, (-20.0, 20.0), 400)

println("Integrated Stokes drift (surface, mid, bed) = ",
        round(kin_sd_surf; digits = 6), ", ",
        round(kin_sd_mid; digits = 6), ", ",
        round(kin_sd_bed; digits = 6))
println("Conformal ODE mid-depth drift          = ", round(kin_ode_dx; digits = 8))
println("Independent 2D RK4 mid-depth drift     = ", round(kin_rk4_mid; digits = 8))

@assert abs(kin_ode_dx - kin_sd_mid) < 1e-8
@assert abs(kin_rk4_mid - kin_sd_mid) < 1e-6
@assert kin_sd_surf > kin_sd_mid > kin_sd_bed > 0
##
kin_prob_si = BabenkoProblem(Float64; depth = 6.0, gravity = 9.80665,
                             density = 1025.0, N = 2048)
kin_si = solitary_wave(kin_prob_si; froude = 1.20)
kin_bed = only(subsurface_kinematics(kin_prob_si, kin_si, [(0.0, -6.0)]))
kin_sl = streamline(kin_si, -0.5)

println("Coastal wave in 6 m water (Fr = 1.20):")
println("  under-crest seafloor dynamic pressure = ", round(kin_bed.pressure / 1e3; digits = 3), " kPa")
println("  seafloor horizontal speed      = ", round(kin_bed.velocity[1]; digits = 4), " m/s")
println("  seafloor |w| < 1e-13           = ", abs(kin_bed.velocity[2]) < 1e-13)
println("  mid-depth streamline max rise  = ", round(maximum(kin_sl.z) - (-3.0); digits = 4), " m")

@assert abs(kin_bed.velocity[2]) < 1e-13
@assert kin_bed.pressure > 0 && maximum(kin_sl.z) > -3.0
