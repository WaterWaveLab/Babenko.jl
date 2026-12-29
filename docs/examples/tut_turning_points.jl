# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Tutorial 2: Tracing gravity solitary waves through eight extrema.
using Babenko, WaterWaveBase

tp_Fr_est = fenton_froude(0.796)
println("Fenton 9th-order speed estimate at a/d = 0.796: Fr = ",
        round(tp_Fr_est; digits = 6))
println("Tanaka (1986) first-maxima brackets:")
println("  impulse 0.8447 < omega_I < 0.8451")
println("  energy  0.8878 < omega_E < 0.8881")
println("  speed   0.9166 < omega_F < 0.9170")
@assert 1.28 < tp_Fr_est < 1.31
##
tp_w90 = solitary_wave(omega = 0.90, N = 2048, L = 40.0, clustering = 0.04)
tp_w983 = solitary_wave(omega = 0.98333, N = 1536, L = 40.0, clustering = 0.015)
tp_i90 = invariants(tp_w90)
tp_i983 = invariants(tp_w983)

println("At omega = 0.90000: a/d = ", round(tp_i90.amplitude; digits = 6),
        ", Fr = ", round(tp_i90.froude; digits = 6),
        ", E = ", round(tp_i90.energy; digits = 6))
println("At omega = 0.98333: a/d = ", round(tp_i983.amplitude; digits = 6),
        ", Fr^2 = ", round(tp_i983.froude^2; digits = 5),
        ", E = ", round(tp_i983.energy; digits = 5))

@assert abs(tp_i983.froude^2 - 1.66739) < 3e-5
@assert abs(tp_i983.energy - 0.97439) < 3e-4
@assert tp_i983.energy < tp_i90.energy
##
tp_unif = solitary_wave(omega = 0.90, N = 512, L = 40.0, clustering = 1.0)
tp_clust = solitary_wave(omega = 0.90, N = 512, L = 40.0, clustering = 0.08)
tp_err_u = abs(invariants(tp_unif).amplitude - tp_i90.amplitude)
tp_err_c = abs(invariants(tp_clust).amplitude - tp_i90.amplitude)

println("At N = 512, L = 40, omega = 0.90:")
println("  uniform   (q = 1.00) amplitude error = ", round(tp_err_u; sigdigits = 3))
println("  clustered (q = 0.08) amplitude error = ", round(tp_err_c; sigdigits = 3))
println("  accuracy gain factor                 = ", round(tp_err_u / tp_err_c; sigdigits = 3))

@assert tp_err_u > 0.005
@assert 0 < tp_err_c < 1e-7 && tp_err_u / tp_err_c > 5e4
##
tp_br = trace_gravity_branch(start_amplitude = 0.35, omega_max = 0.9961)
tp_turn = tp_br.turning_points
tp_pairs = (tp_turn.mass, tp_turn.impulse, tp_turn.energy, tp_turn.froude)
@assert all(pair -> length(pair) == 2 && pair[1].kind === :maximum &&
                    pair[2].kind === :minimum, tp_pairs)
tp_maxima = first.(tp_pairs)
tp_minima = last.(tp_pairs)
tp_order = [p.omega for p in (tp_maxima..., tp_minima...)]
@assert all(diff(tp_order) .> 0)
@assert 0.8447 < tp_maxima[2].omega < 0.8451
@assert 0.8878 < tp_maxima[3].omega < 0.8881
@assert 0.9166 < tp_maxima[4].omega < 0.9170

println("Last sampled height a/d = ", round(tp_br.amplitude[end]; digits = 6))
for (name, pair) in zip(("Mass", "Impulse", "Energy", "Froude"), tp_pairs)
    for p in pair
        println(name, " ", p.kind, " at omega = ", round(p.omega; digits = 6),
                ", value = ", round(p.value; digits = 6))
    end
end
##
tp_w_hi = tp_br.waves[end]
tp_ihi = invariants(tp_w_hi)
# Use the full computed speed, keeping the rounded value only for display.
tp_w_low = solitary_wave(froude = tp_ihi.froude, N = 2048, L = 40.0, clustering = 0.10)
tp_ilow = invariants(tp_w_low)
for (name, i) in (("Before the first fold", tp_ilow), ("After the second fold", tp_ihi))
    println(name, " at Fr = ", round(i.froude; digits = 9),
            ", a/d = ", round(i.amplitude; digits = 6),
            ", omega = ", round(i.omega; digits = 6),
            ", E = ", round(i.energy; digits = 6))
end

@assert abs(tp_ihi.froude - 1.290850758) < 5e-10
@assert abs(tp_ilow.froude - tp_ihi.froude) < 1e-12
@assert abs(tp_ilow.amplitude - 0.757797) < 5e-7
@assert abs(tp_ihi.omega - 0.9961) < 1e-8
@assert tp_ilow.omega < tp_maxima[4].omega < tp_minima[4].omega < tp_ihi.omega
@assert tp_ihi.amplitude > tp_ilow.amplitude && tp_ihi.energy < tp_ilow.energy
@assert max(tp_ilow.virial_residual, tp_ihi.virial_residual) < 1e-10
