# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Check the public entry points independently of the catalogue before listing them.
import Babenko

for name in (
    :solve_petviashvili, :solve_petviashvili_amplitude, :trace_gravity_branch,
    :solve_newton, :solitary_wave, :trace_capillary_gravity_branch,
    :tail_decay_rate, :tail_decay_roots, :radiation_wavenumber,
    :conformal_map, :bulk_fields, :streamline, :stokes_drift, :particle_trajectory,
)
    name in names(Babenko) && isdefined(Babenko, name) && getfield(Babenko, name) isa Function ||
        error("The catalogue requires the exported Babenko function $name.")
    println(name)
end
