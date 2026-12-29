# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Tutorial 4: Capillary-gravity depression waves, generalized waves, and precision.
using Babenko, DoubleFloats, WaterWaveBase

cg_r_mon = tail_decay_roots(-0.6; bond = 0.46)
cg_r_osc = tail_decay_roots(-0.7; bond = 0.36)
cg_r_gsw = tail_decay_roots(1.2; bond = 0.25)

println("Depression Bo=0.46, Fr=-0.6: kappa = ", round(real(cg_r_mon.kappa); digits = 6),
        " (oscillatory = ", cg_r_mon.oscillatory, ")")
println("Depression Bo=0.36, Fr=-0.7: kappa = ", round(real(cg_r_osc.kappa); digits = 6),
        " + ", round(imag(cg_r_osc.kappa); digits = 6), "i (oscillatory = ", cg_r_osc.oscillatory, ")")
println("Generalized Bo=0.25, Fr=1.2: k_rad = ", round(cg_r_gsw.radiation_wavenumber; digits = 6),
        ", lambda = ", round(2pi / cg_r_gsw.radiation_wavenumber; digits = 4))

@assert !cg_r_mon.oscillatory && cg_r_osc.oscillatory
@assert !isnothing(cg_r_gsw.radiation_wavenumber)
##
cg_dep = solitary_wave(froude = -0.6, bond = 0.46, N = 512)
cg_dep_inv = invariants(cg_dep)

println("Depression benchmark (Bo = 0.46, Fr = -0.6):")
println("  wave height H      = ", round(cg_dep_inv.wave_height; digits = 8))
println("  excess mass M      = ", round(cg_dep_inv.mass; digits = 8))
println("  capillary energy   = ", round(cg_dep_inv.capillary_energy; digits = 8))
println("  virial check < 1e-13 = ", cg_dep_inv.virial_residual < 1e-13)

@assert abs(cg_dep_inv.wave_height - 0.63054666) < 1e-6
@assert abs(cg_dep_inv.capillary_energy - 0.09774188) < 1e-6
@assert cg_dep_inv.virial_residual < 1e-13
##
cg_bad_method = try
    solitary_wave(froude = -0.6, bond = 0.46, method = :petviashvili)
    "unexpected"
catch err
    typeof(err)
end
cg_osc_36 = solitary_wave(froude = -0.7, bond = 0.36, N = 512)
cg_osc_34 = solitary_wave(froude = -0.75, bond = 0.34, N = 512)

println("Gravity Petviashvili rejected for Bo > 0: ", cg_bad_method)
cg_half = pi / abs(imag(cg_r_osc.kappa))
println("At Bo = 0.36, Fr = -0.7 the quarter-period is ", round(cg_half / 2; digits = 2),
        " d and the half-period is ", round(cg_half; digits = 2), " d")
println("At Bo = 0.34, Fr = -0.75 the positive flank peak is ",
        round(maximum(cg_osc_34.eta_half); sigdigits = 4), " d")

@assert cg_bad_method === ArgumentError
@assert abs(cg_half - 31.67) < 0.005
@assert maximum(cg_osc_36.eta_half) < 1e-12
@assert maximum(cg_osc_34.eta_half) > 1e-6
##
cg_L = 17 * log(10) / tail_decay_rate(1.2)
cg_gsw = solitary_wave(froude = 1.2, bond = 0.25, N = 1024, L = cg_L)
cg_gsw_inv = invariants(cg_gsw)

# Keep the box and ripple count fixed when refining the same solution.
cg_grid = BabenkoGrid(2048, cg_L)
cg_seed = regrid_even(cg_gsw.grid, cg_gsw.eta_half, cg_grid)
cg_fine = solve_newton(cg_grid, cg_seed, 1.2; bond = 0.25)
cg_fine_inv = invariants(cg_fine)
println("Generalized wave at Fr = 1.2, Bo = 0.25 on the same interval")
for (n, i) in ((1024, cg_gsw_inv), (2048, cg_fine_inv))
    println("Sampled H at N = ", n, " is ", round(i.wave_height; digits = 8),
            ", capillary energy = ", round(i.capillary_energy; digits = 8))
    println("Raw and corrected Bernoulli defects at N = ", n, ": ",
            round(i.raw_bernoulli_residual; sigdigits = 3), " and ",
            i.bernoulli_residual < 1e-10 ? "below 1e-10" :
                string(round(i.bernoulli_residual; sigdigits = 3)))
    @assert isnan(i.virial_residual)
end
@assert abs(cg_gsw_inv.wave_height - 0.38782224) < 5e-6
@assert abs(cg_fine_inv.wave_height - 0.38794795) < 5e-6
@assert cg_fine_inv.babenko_residual < 1e-10
@assert cg_fine_inv.raw_bernoulli_residual > 0.01
@assert cg_fine_inv.bernoulli_residual < 1e-10
@assert abs(cg_fine_inv.flux_speed^2 - 1.42739622) < 1e-8
cg_dense_grid = BabenkoGrid(8192, cg_L)
cg_heights = map((cg_gsw, cg_fine)) do wave
    eta = regrid_even(wave.grid, wave.eta_half, cg_dense_grid)
    maximum(eta) - minimum(eta)
end
println("Heights on the same 8192-node grid = ", round.(cg_heights; digits = 8))
@assert abs(cg_heights[1] - cg_heights[2]) < 1e-7

# Start with a speed that is exact in binary and solve again in higher precision.
cg_base = solitary_wave(froude = 1.125, N = 512)
cg_refined = refine_precision(cg_base, Double64; N = 1024, clustering = one(Double64))
cg_ref_inv = invariants(cg_refined)
println("Refined Fr = 1.125 virial < 1e-26 = ", cg_ref_inv.virial_residual < Double64("1e-26"))
@assert abs(cg_ref_inv.amplitude - invariants(cg_base).amplitude) < 1e-10
@assert cg_ref_inv.virial_residual < Double64("1e-26")

# Parse decimal data directly at the target precision.
cg_wdd = solitary_wave(T = Double64, froude = Double64("1.066365888477383"),
                       N = 2048, L = Double64("130"))
cg_idd = invariants(cg_wdd)
cg_target = parse(BigFloat, "0.1382189387245734239592556073767537")
cg_height = BigFloat(cg_idd.amplitude)
cg_digits = count(n -> floor(BigInt, cg_height * big(10)^n) ==
                       floor(BigInt, cg_target * big(10)^n), 1:34)
println("For decimal Fr = 1.066365888477383 the crest agrees in ", cg_digits,
        " consecutive digits after the decimal point")
println("Absolute height error < 1e-28 = ", abs(cg_height - cg_target) < big"1e-28")
@assert cg_digits >= 28 && abs(cg_height - cg_target) < big"1e-28"
@assert cg_idd.virial_residual < Double64("1e-28")
##
cg_prob64 = BabenkoProblem(Float64; depth = 0.004, gravity = 9.80665,
                           density = 1000.0, surface_tension = 0.0728, N = 512)
cg_cap_wave = solitary_wave(cg_prob64; froude = -0.6)
cg_prob_dd, cg_wave_dd = escalate_precision(cg_prob64, cg_cap_wave, Double64)

println("Air-water layer d = 4 mm: Bo = ", round(cg_prob64.bond; digits = 4))
println("Escalated problem precision  = ", eltype(cg_prob_dd),
        ", state precision = ", eltype(cg_wave_dd))
println("Signed trough elevation      = ", round(1e3 * minimum(cg_cap_wave.eta_half) * cg_prob64.depth; digits = 3), " mm")

@assert cg_prob64.bond > 0.45
@assert eltype(cg_prob_dd) === Double64 && eltype(cg_wave_dd) === Double64
