# Chemistry and life ranges

The [range catalog](../ranges.md) explains how the checker uses these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `sustained_swing` | `catalysts` | A is from 1/2 to 2, and B is from 10% to 20% above 1 plus A squared, as was compared. |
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
