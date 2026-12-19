# Field and guided-wave ranges

The [range catalog](../ranges.md) describes how Totum checks these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `biot_savart` | `currents` | The piece is shorter than a tenth of the distance from it to the place. |
| `cyclotron_law` | `charges_in_fields` | The speed is above zero and below a tenth of light's, and mass and field are above zero. |
| `drift_law` | `charges_in_fields` | The electric field is across the magnetic one, and E / B is below a tenth of light's. |
| `velocity_filter` | `charges_in_fields` | The speed is below a tenth of the speed of light, and the magnetic field is not zero. |
| `magnetic_mirror` | `charges_in_fields` | The circle is under a twentieth of the bottle, and the pitch sine is 3/5 up to below 1. |
| `induction` | `magnetism` | The number of turns and the elapsed time are positive. |
| `long_coil` | `coils` | The coil is at least ten times as long as it is wide. |
| `telegrapher_voltage` | `guided_waves` | Inductance per length is positive and resistance per length is nonnegative. |
| `telegrapher_current` | `guided_waves` | Capacitance per length is positive and conductance per length is nonnegative. |
| `propagation_speed` | `guided_waves` | The proposed result and both distributed storage coefficients are positive. |
| `characteristic_impedance` | `guided_waves` | The proposed result and both distributed storage coefficients are positive. |
| `reflection_coefficient` | `guided_waves` | The line impedance is positive and the load is a finite nonnegative resistance. |
| `standing_wave_ratio` | `guided_waves` | The proposed ratio is at least one and the real reflection has magnitude below one. |
| `quarter_wave_transformer` | `guided_waves` | Impedances, length, frequency, and speed are positive and 4 length frequency equals speed. |
| `conducting_wall` | `guided_waves` | The fields are at a plane wall with normal along x (0), y (1), or z (2). |
| `rectangular_cutoff` | `guided_waves` | Positive frequency and sides; TE needs a nonzero index and TM needs both nonzero. |
| `cavity_mode` | `guided_waves` | All sides and frequency are positive, with at least two positive integer mode indices. |
| `gaussian_beam` | `guided_waves` | Lengths have length units; waist, wavelength, width, and Rayleigh range are positive. The Gouy phase is dimensionless and the envelope is a dimensionless amplitude. |
| `short_line_lc` | `guided_waves` | Positive length, frequency, L, and C with electrical length at most 1/10 radian. |
| `curie_law` | `magnetic_materials` | The magnetic energy g mu_B S B is below a tenth of k T. |
| `curie_weiss` | `magnetic_materials` | The Weiss temperature is above zero, and the sample is at 3/2 of it or warmer. |
| `langevin_diamagnetism` | `magnetic_materials` | The atom has no net angular momentum, so only the diamagnetic part is left. |
| `stoner_wohlfarth_switching` | `remembering_magnets` | The anisotropy and the saturation are above zero, and the angle is from 0 to a quarter turn. |
| `bloch_wall_width` | `remembering_magnets` | The exchange stiffness and the anisotropy are above zero. |
| `bloch_wall_energy` | `remembering_magnets` | The exchange stiffness and the anisotropy are above zero. |
| `mean_field_neel_point` | `opposite_spins` | The coupling is above zero, there is a neighbour, and the spin is 1/2, 1, 3/2, ... |
| `curie_weiss_antiferromagnet` | `opposite_spins` | The Weiss temperature is above zero, and the sample is at five times it or warmer. |
| `pauli_paramagnetism` | `opposite_spins` | The electrons are degenerate: kT is at most a hundredth of the Fermi energy. |
| `landau_diamagnetism_of_free_electrons` | `opposite_spins` | The electrons are degenerate: kT is at most a hundredth of the Fermi energy. |
| `drude` | `conduction` | The field changes less than once in a tenth of a turn per collision: 2 pi f time < 1/10. |
| `relaxation_momentum` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `carrier_current` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `steady_drude_response` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `hall` | `conduction` | An electron turns by less than a tenth of a radian between collisions: e B time / mass. |
