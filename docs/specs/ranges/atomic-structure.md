# Atomic structure ranges

These laws cover central-field levels, angular momentum coupling, and atomic spectra in electric and magnetic fields. The [range catalog](../ranges.md) describes how Totum checks their ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `central_field_radial` | `hydrogen` | The radius is positive and the orbital angular momentum is nonnegative. |
| `coulomb_level` | `hydrogen` | The principal number is at least one, with positive charge and Rydberg energy. |
| `spin_orbit_zeeman_block` | `fine_structure` | The orbital number is at least one, both spin projections fit, and spin-orbit is positive. |
| `paschen_back_relation` | `fine_structure` | The orbital number is at least one, both spin projections fit, and spin-orbit is positive. |
| `projected_electric_dipole` | `fine_structure` | The principal quantum number is two in the degenerate Coulomb model. |
| `linear_stark_relation` | `fine_structure` | The principal quantum number is two in the degenerate Coulomb model. |
| `moseley_k_alpha` | `atomic_spectra` | The atomic number is at least two and the Rydberg energy is positive. |
| `sodium_quantum_defect` | `atomic_spectra` | Neutral sodium ns₁/₂ levels with integer n from 8 to 12 inclusive. |
| `wigner_eckart` | `angular_momentum` | Both states and the tensor component have allowed angular projections. |
| `fine_structure_rule` | `fine_structure` | The nucleus has at most 10 protons. |
| `spin_projection` | `atomic_terms` | The angular momenta are nonnegative, with a positive allowed total. |
| `magnetic_projection` | `atomic_terms` | The angular momenta are nonnegative, with a positive allowed total. |
| `lande_relation` | `atomic_terms` | The angular momenta are nonnegative, with a positive allowed total. |
