# Quantum and atomic ranges

The [range catalog](../ranges.md) explains how Totum checks these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `flips_travel` | `spin_chains` | The ring has at least three spins, so each has two neighbours. |
| `copies_only_what_can_be_told_apart` | `quantum_information` | The circuit copies both states. |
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
| `schrodinger_limit` | `dirac` | Positive-energy free waves with momentum magnitude at most mc/10 and (E-mc²)/(mc²) ≥ 0. |
| `schrodinger_limit` | `klein_gordon` | Positive-energy free waves with momentum magnitude at most mc/10 and (E-mc²)/(mc²) ≥ 0. |
| `klein_paradox` | `dirac` | The outgoing-to-incident spinor ratio is positive for the two positive-current modes. |
| `breit_wigner` | `scattering` | Within one full width of the center, with other poles and thresholds at least two full widths from the center. Both detuning and separation are in half-widths. |
| `levinson_square_well` | `scattering` | The well depth k0 a / pi is a positive rational number, including half-integer thresholds. |
| `low_energy_area` | `scattering` | The wave is slow: k times the scattering length is below 1/20 and k times the reach is below 1/10, and the length is not far below the reach: at least 50 k^2 reach^3. |
| `born_shift` | `scattering` | The well is shallow: k0 a is below 1/2. |
| `rutherford` | `scattering` | The two particles differ, the screen is wide (q L above 20), and Born holds: C / (hbar v) is below 1/10. |
| `mott` | `scattering` | The spin is 0, 1/2, 1, ...; the speed is under a fifth of light; both screens are wide (q L above 20, for the angle and for pi - angle); and Born holds: C / (hbar v) is below 1/10. |
| `trap_condensate_fraction` | `cold_atoms` | The temperature is at or below the transition temperature that counting gives, which is `transition_temperature` and not the large-N `critical_temperature`, and there are at least 10,000 atoms. |
| `doppler_floor` | `cold_atoms` | The atom has two levels: one ground state, so that `ground_sublevels` is 1. |
| `quantized_whirls` | `cold_atoms` | The phase of the condensate turns a whole number of times around the loop. |
