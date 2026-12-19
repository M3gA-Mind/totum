# Life model ranges

The [range catalog](../ranges.md) describes how Totum checks these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `logistic_growth_rate` | `populations` | Population is nonnegative, and capacity and the growth coefficient are positive. |
| `sir_susceptible_rate` | `epidemics` | Nonnegative S and I counts and positive inverse-time transmission and removal rates. |
| `sir_infectious_rate` | `epidemics` | Nonnegative S and I counts and positive inverse-time transmission and removal rates. |
| `sir_removed_rate` | `epidemics` | Nonnegative S and I counts and positive inverse-time transmission and removal rates. |
| `lotka_volterra_prey_rate` | `populations` | Nonnegative populations and four positive inverse-time coefficients. |
| `lotka_volterra_predator_rate` | `populations` | Nonnegative populations and four positive inverse-time coefficients. |
| `hardy_weinberg_homozygote_frequency` | `populations` | The frequency of the allele in the shared gamete pool is between zero and one inclusive. |
| `hardy_weinberg_heterozygote_frequency` | `populations` | The frequency of the allele in the shared gamete pool is between zero and one inclusive. |
