# Chemistry and life ranges

The [range catalog](../ranges.md) explains how the checker uses these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `mass_action_loss` | `kinetics` | The concentration product is nonnegative and the rate constant positive. |
| `zero_order_integral` | `kinetics` | Concentration and elapsed time are nonnegative and the rate constant positive. |
| `first_order_integral` | `kinetics` | Concentration, rate constant and exponential factor are positive and time is nonnegative. |
| `second_order_integral` | `kinetics` | Concentration and rate constant are positive, time nonnegative, and the reciprocal is 1/C. |
| `third_order_integral` | `kinetics` | Concentration and rate constant are positive, time nonnegative, and the reciprocal is 1/C. |
| `pseudo_first_order_integral` | `kinetics` | Concentration, rate constant, exponential factor and fixed partner are positive, with nonnegative time. |
| `binding_balance` | `catalysts` | Relative activities are nonnegative and both active fractions lie between zero and one. |
| `binding_total` | `catalysts` | Relative activities are nonnegative and both active fractions lie between zero and one. |
| `inhibited_rate` | `catalysts` | Relative activities are nonnegative and both active fractions lie between zero and one. |
| `competitive_inhibition` | `catalysts` | Substrate and inhibitor activities are nonnegative and both active fractions lie in [0, 1]. |
| `pure_noncompetitive_inhibition` | `catalysts` | Substrate and inhibitor activities are nonnegative and both active fractions lie in [0, 1]. |
| `hill_occupancy` | `catalysts` | Activity is nonnegative and the free and bound fractions lie in [0, 1]. |
| `lineweaver_burk` | `catalysts` | Activity and relative rate are positive with their reciprocals, and the fractions lie in [0, 1]. |
| `eyring` | `barriers` | The barrier is over ten times the thermal energy, so few molecules are at the top. |
| `diffusion_limit` | `barriers` | At least one of the two is uncharged, so nothing pulls them together or pushes them apart. |
| `sustained_swing` | `catalysts` | A is from 1/2 to 2, and B is from 10% to 20% above 1 plus A squared, as was compared. |
| `no_faster_than_meeting` | `catalysts` | At least one of the two is uncharged, so nothing pulls them together or pushes them apart. |
| `encodes` | `genetic_code` | The gene is whole codons, begins with a start codon, and ends with its only stop. |
| `melts_within` | `dna_melting` | The salt is 1 M NaCl, for which the parameters were measured. |
| `carries` | `variants` | The file is on a reference genome on the list, and reads two of the listed bases there. |
| `born_lande` | `ionic_crystals` | Both elements are listed and differ in electronegativity by more than 1.7, and the Born exponent is from 5 to 12. |
| `logistic_growth_rate` | `populations` | Population is nonnegative, and capacity and the growth coefficient are positive. |
| `sir_susceptible_rate` | `epidemics` | Nonnegative S and I counts and positive inverse-time transmission and removal rates. |
| `sir_infectious_rate` | `epidemics` | Nonnegative S and I counts and positive inverse-time transmission and removal rates. |
| `sir_removed_rate` | `epidemics` | Nonnegative S and I counts and positive inverse-time transmission and removal rates. |
| `lotka_volterra_prey_rate` | `populations` | Nonnegative populations and four positive inverse-time coefficients. |
| `lotka_volterra_predator_rate` | `populations` | Nonnegative populations and four positive inverse-time coefficients. |
| `hardy_weinberg_homozygote_frequency` | `populations` | The frequency of the allele in the shared gamete pool is between zero and one inclusive. |
| `hardy_weinberg_heterozygote_frequency` | `populations` | The frequency of the allele in the shared gamete pool is between zero and one inclusive. |

## Molecular dispersion

`cloud_attraction.hold` compares two finite neutral, closed-shell fragments of H, C, N, and O
using PBE or PBE0. Its MBD@TS option uses the density from rich orbitals, one isotropic oscillator
per atom, and Fermi damping with the published range parameter. The calculation requires all
squared mode frequencies to be strictly positive. Its numerical bounds cover the oscillator
matrix calculation. The S22 comparisons in the program report errors against CCSD(T).

D3(BJ) uses finite geometries and distinct positions, with coordination-dependent two-body
C6 and C8 terms. The comparison with simple-dftd3 uses the same pair terms and reference data.
Periodic lattices and overlap or exchange corrections are outside the oscillator model.
