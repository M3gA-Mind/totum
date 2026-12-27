---
description: Where the checked chemistry laws of acids, rates, equilibrium, molecules, spectra, and orbitals hold.
---
# Chemistry ranges

These laws cover how reactions settle and how fast they go, and the shapes, bonds, and spectra of molecules. The [range catalog](../ranges.md) describes how Totum checks their ranges. Laws that hold throughout their model have no narrower range: see [Laws with no narrower range: chemistry](../language/reasons/chemistry.md).

| Law | Program | Holds when |
| --- | --- | --- |
| `water_ionizes` | `acids` | The temperature is one of those that the table of the constant of water lists, and both concentrations are above zero. |
| `heavier_swings_slower` | `barriers` | The wavenumbers and the masses are above zero. |
| `kinetic_isotope_ceiling` | `barriers` | The wavenumbers are not below zero, the light bond swings at least as fast as the heavy one, and the temperature is above zero. |
| `catalyst_leaves_equilibrium` | `catalysts` | All four rate constants are above zero. |
| `langmuir_isotherm` | `catalysts` | The sticking and the pressure are not below zero, and the leaving rate is above zero. |
| `kinetically_perfect` | `catalysts` | The specificity is above zero at its measured value, whatever its error bound. |
| `are_levels` | `conjugation` | The rows are equally long, and the table is equal to its own dagger. |
| `surely_bound` | `covalent_bonds` | The number of atoms is a whole number, not below zero. |
| `electrolysis` | `electrochemistry` | Each particle takes a whole number of electrons, from 1, and the mass and the charge are not below zero. |
| `mixing_never_hurts` | `electron_correlation` | The molecule has as many electrons with spin up as with spin down. |
| `gives_the_bond` | `electron_correlation` | The molecule has the richer orbitals, which exist only for hydrogen, carbon, nitrogen, and oxygen. |
| `mass_action` | `equilibrium` | Each reactant is above zero, each product not below zero, and the constant and the standard are above zero. |
| `moves_forward` | `equilibrium` | Each reactant is above zero, each product not below zero, and the constant and the standard are above zero. |
| `radius_ratio_rule` | `ionic_crystals` | The salt is one of those listed in `structures`. |
| `rate_law` | `kinetics` | The constant is above zero, each concentration is not below zero, and each has an order. |
| `arrhenius` | `kinetics` | The temperatures and the rate constants are above zero, and the rate at the temperature is within 120,000 times of the known one, above or below. |
| `definite_proportions` | `matter` | The compound has the element, and the two masses are above zero. |
| `is_bound` | `molecular_orbitals` | There is at least one part. |
| `jahn_teller` | `molecular_orbitals` | The coupling is not zero, the stiffness is above zero, the bend is not below zero, and the cosine and sine of its direction are exact and lie on the unit circle. |
| `koopmans_ionization` | `molecular_orbitals` | Every electron is in a pair, and orbital `number`, counted from 1, holds two of them. |
| `band_has_no_middle_line` | `molecular_spectra` | Both turn constants are above zero. |
| `raman_stokes_shift` | `molecular_spectra` | The turn constant is above zero, and J is a whole number from 0 up. |
| `isotopes_scale_with_mass` | `molecular_spectra` | The swings, the turns, and the reduced masses are all above zero. |
| `shift_follows_shielding` | `molecular_spectra` | The shielding of the reference nucleus is under 1. |
| `fermi_resonance` | `molecular_spectra` | Both unperturbed levels are above zero, and the link is weaker than their geometric mean, first * second > link^2, so that the lower of the two mixed levels stays above the ground state. |
| `bonds_give_the_heat` | `molecules` | All species are gases, and the drawn reaction matches one of the five benchmark equations. |
| `octet_rule` | `molecules` | The central atom is carbon, nitrogen, oxygen, or fluorine. |
| `heat_of_a_step` | `radical_chains` | The energies of the bond that breaks and of the one that forms are above zero. |
| `lennard_jones` | `weak_attractions` | The depth, the size, and the distance are above zero. |
| `no_two_atoms_crowd` | `weak_attractions` | The size and the closest distance are above zero. |

`radius_ratio_rule` is often wrong: it is right for 8 of the 14 salts that it lists. Its range is those salts, because its docstring gives no narrower one.

The five gas-phase benchmarks use these equations at their listed coefficients:

- 2 H₂ + O₂ → 2 H₂O
- C₂H₄ + H₂ → C₂H₆
- N₂ + 3 H₂ → 2 NH₃
- H₂ + Cl₂ → 2 HCl
- H₂ + I₂ → 2 HI

The comparisons use heats of formation from CODATA and OpenStax Appendix G. The 10 kJ/mol comparison applies to each equation as written. Multiplying its coefficients also multiplies the error. Even small molecules can have unusual bond energies, as the methane combustion comparison shows. To calculate an estimate for other drawn reactions, use `energy_from_bonds(*bonds_changed(r))`. [OpenStax on average bond energies](https://openstax.org/books/chemistry-2e/pages/7-5-strengths-of-ionic-and-covalent-bonds)
