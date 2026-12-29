# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using Babenko, WaterWaveBase

first_wave = solitary_wave(froude = 1.25, N = 4096)
first_inv = invariants(first_wave)
first_drift_surf = stokes_drift(first_wave, 0.0)
first_drift_bed = stokes_drift(first_wave, -1.0)
first_mid = only(bulk_fields(first_wave, [(0.0, -0.5)]))

println("Froude Fr             = ", round(first_inv.froude; digits = 6))
println("Crest height a/d      = ", round(first_inv.amplitude; digits = 12))
println("Excess mass M         = ", round(first_inv.mass; digits = 12))
println("Total energy E        = ", round(first_inv.energy; digits = 12))
println("Virial check < 1e-13  = ", first_inv.virial_residual < 1e-13)
println("Mid-depth velocity    = ", round(first_mid.velocity[1]; digits = 8))
println("Surface drift / d     = ", round(first_drift_surf; digits = 8))
println("Bed drift / d         = ", round(first_drift_bed; digits = 8))

@assert abs(first_inv.amplitude - 0.600027628283) < 1e-10
@assert abs(first_inv.mass - 1.938859078365) < 1e-10
@assert abs(first_inv.energy - 0.792782049527) < 1e-10
@assert first_inv.babenko_residual < 1e-10
@assert first_inv.bernoulli_residual < 1e-10
@assert first_inv.virial_residual < 1e-13
@assert abs(first_drift_surf - 2.41549393) < 1e-7
@assert abs(first_drift_bed - 1.79043827) < 1e-7
