# Quantum and atomic ranges

The [range catalog](../ranges.md) describes how Totum checks these ranges.

For two ideal pulses separated by 2 seconds, the central Ramsey fringe is 0.25 Hz wide
at half its height.

```python totum
atoms = use("driven_atoms")
print(atoms.ramsey_width(quantity("2 s")).show("Hz"))  # 0.25 Hz
```

| Law | Program | Holds when |
| --- | --- | --- |
| `flips_travel` | `spin_chains` | The ring has at least three spins, so each has two neighbours. |
| `box_levels` | `wells` | The particle's energy is below a thousandth of its rest energy. |
| `fine_structure_rule` | `fine_structure` | The nucleus has at most 10 protons. |
| `spin_projection` | `atomic_terms` | The angular momenta are nonnegative, with a positive allowed total. |
| `magnetic_projection` | `atomic_terms` | The angular momenta are nonnegative, with a positive allowed total. |
| `lande_relation` | `atomic_terms` | The angular momenta are nonnegative, with a positive allowed total. |
| `harder_to_ionize_to_the_right` | `periodic_trends` | The two atoms are in the same row of the table. |
| `smaller_to_the_right` | `periodic_trends` | The two atoms are in the same row of the table. |
| `larger_and_looser_below` | `periodic_trends` | The two atoms have the same number of outer electrons, in different rows. |
| `wkb_transmission` | `semiclassical` | The barrier action is in units of angular momentum and exceeds hbar. |
| `bohr_sommerfeld` | `semiclassical` | The level is a nonnegative integer and the one-way action is positive, in J s. |
| `quantum_virial` | `semiclassical` | Rational power and energy averages in J or exact atomic units, with T >= 0. |
| `hellmann_feynman` | `energy_slopes` | H and dH are real symmetric matrices of one size at x, `index` counts a level of H from 0 at the bottom, and no other level touches it at x or a thousandth to either side. |
| `low_energy_area` | `scattering` | The wave is slow: k times the scattering length is below 1/20 and k times the reach is below 1/10, and the length is not far below the reach: at least 50 k^2 reach^3. |
| `born_shift` | `scattering` | The well is shallow: k0 a is below 1/2. |
| `rutherford` | `scattering` | The two particles differ, the screen is wide (q L above 20), and Born holds: C / (hbar v) is below 1/10. |
| `mott` | `scattering` | The spin is 0, 1/2, 1, ...; the speed is under a fifth of light; both screens are wide (q L above 20, for the angle and for pi - angle); and Born holds: C / (hbar v) is below 1/10. |
| `trap_condensate_fraction` | `cold_atoms` | The temperature is at or below the transition temperature that counting gives, which is `transition_temperature` and not the large-N `critical_temperature`, and there are at least 10,000 atoms. |
| `doppler_floor` | `cold_atoms` | The atom has two levels: one ground state, so that `ground_sublevels` is 1. |
| `quantized_whirls` | `cold_atoms` | The phase of the condensate turns a whole number of times around the loop. |
| `fermi_golden_rule` | `perturbation` | The state density per energy is positive and the proposed rate is nonnegative. |
| `dyson_remainder` | `time_evolution` | Give a nonempty list or tuple of pairs of a Hermitian energy matrix and duration, in chronological order. The matrices have the same size, the durations are nonnegative, and hbar is positive. The centre of each segment turns by at most 400 radians. |
| `follows_the_lower_level` | `time_evolution` | The link is positive, the sweep speed nonnegative, and the transition chance from zero to one. Use hbar = 1. |
| `landau_zener` | `time_evolution` | The link and sweep speed are positive and the transition chance is from zero to one. Use hbar = 1. |
| `optical_bloch` | `driven_atoms` | The Bloch vector has length at most one and the spontaneous decay rate is nonnegative. |
| `steady_scattering` | `driven_atoms` | The spontaneous decay rate is positive. |
| `power_broadening` | `driven_atoms` | The spontaneous decay rate is positive and the drive is nonzero. |
| `light_shift` | `driven_atoms` | The detuning is nonzero and the drive magnitude is at most the detuning magnitude. |
| `ramsey_fringe` | `driven_atoms` | The dark time is nonnegative. |
| `ramsey_linewidth` | `driven_atoms` | The dark time is positive. |
