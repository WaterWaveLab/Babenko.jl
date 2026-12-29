# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Tutorial 1: Computing Euler solitary waves, KdV breakdown, and SI handoff.
using Babenko, WaterWaveBase

sol_Fr = 1.25
sol_a_kdv = sol_Fr^2 - 1.0
sol_kappa = tail_decay_rate(sol_Fr)
sol_Fr_gr = grimshaw_froude(0.60)
sol_Fr_fn = fenton_froude(0.60)

println("KdV height prediction  a_KdV/d = ", round(sol_a_kdv; digits = 6))
println("Linear tail decay rate  kappa   = ", round(sol_kappa; digits = 8))
println("Grimshaw speed at 0.60 Fr_Gr   = ", round(sol_Fr_gr; digits = 8))
println("Fenton 9th-order speed Fr_Fen  = ", round(sol_Fr_fn; digits = 8))

@assert abs(tan(sol_kappa) - sol_Fr^2 * sol_kappa) < 1e-14
@assert sol_Fr_fn < sol_Fr_gr
##
sol_wave = solve_petviashvili(sol_Fr; N = 4096)
sol_inv = invariants(sol_wave)
sol_kdv_rel_err = abs(sol_a_kdv - sol_inv.amplitude) / sol_inv.amplitude

println("Euler crest height     a/d     = ", round(sol_inv.amplitude; digits = 12))
println("Excess mass            M       = ", round(sol_inv.mass; digits = 12))
println("Total energy           E       = ", round(sol_inv.energy; digits = 12))
println("Virial check < 1e-13           = ", sol_inv.virial_residual < 1e-13)
println("KdV relative height error      = ", round(100 * sol_kdv_rel_err; digits = 2), " %")

@assert abs(sol_inv.amplitude - 0.600027628283) < 1e-10
@assert sol_inv.babenko_residual < 1e-10
@assert sol_inv.bernoulli_residual < 1e-10
@assert sol_inv.virial_residual < 1e-13
@assert sol_kdv_rel_err > 0.06
##
sol_fail_msg = try
    solve_petviashvili(1.30; N = 512, solver = PetviashviliSolver(maxiter = 500))
    "unexpected convergence"
catch err
    typeof(err)
end
println("Petviashvili above speed fold (Fr = 1.30): ", sol_fail_msg)
@assert sol_fail_msg <: BabenkoConvergenceError
##
sol_steep = solitary_wave(amplitude = 0.815, N = 3072, L = 40.0, clustering = 0.015)
sol_steep_inv = invariants(sol_steep)
# Resample the original Fr = 1.25 solution on a physical window.
sol_xgrid = collect(range(-12.0, 12.0; length = 257))
sol_unif = sample_uniform(sol_wave, sol_xgrid)

println("Past-fold wave a/d = ", round(sol_steep_inv.amplitude; digits = 6),
        ", Fr = ", round(sol_steep_inv.froude; digits = 6),
        ", omega = ", round(sol_steep_inv.omega; digits = 6))
println("Steep wave virial and Bernoulli defects < 1e-10 = ",
        max(sol_steep_inv.virial_residual, sol_steep_inv.bernoulli_residual) < 1e-10)
println("Uniform grid crest at Fr = 1.25 = ", round(sol_unif.eta[129]; digits = 12),
        ", |flux| < 1e-13 = ", abs(sol_unif.flux[129]) < 1e-13)

@assert sol_steep_inv.babenko_residual < 1e-10
@assert sol_steep_inv.virial_residual < 1e-10
@assert sol_steep_inv.bernoulli_residual < 1e-10
@assert sol_steep_inv.froude < 1.294211 && sol_steep_inv.omega > 0.95
@assert abs(sol_unif.eta[129] - sol_inv.amplitude) < 1e-12
@assert abs(sol_unif.flux[129]) < 1e-13
##
sol_prob = BabenkoProblem(Float64; depth = 4.0, gravity = 9.80665,
                          density = 1025.0, N = 4096)
sol_si = solitary_wave(sol_prob; froude = 1.25)
sol_si_inv = invariants(sol_si)
sol_si_diag = diagnostics(sol_prob, sol_si)

println("SI depth d = 4.0 m, wave height a = ", round(sol_si_inv.amplitude; digits = 4), " m")
println("Phase speed c = ", round(sol_si_inv.speed; digits = 4), " m/s")
println("Total energy E = ", round(sol_si_inv.energy / 1e3; digits = 3), " kJ/m")
println("Spectral tail < 1e-14 = ", sol_si_diag.spectral_tail < 1e-14)

@assert abs(sol_si_inv.amplitude - 4.0 * sol_inv.amplitude) < 1e-12
@assert sol_si_diag.spectral_tail < 1e-14
@assert sol_si_inv.virial_residual < 1e-13
