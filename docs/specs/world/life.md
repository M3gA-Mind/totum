---
description: The life layer of the world map: what each program claims, where it holds, and what lies deeper.
---
# The world: life

This page is part of [the world](../world.md), which says [how to read it](../world.md#how-to-read-it). The programs are in [`src/lib/life/`](../../../src/lib/life).

## Life

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `epidemics` | susceptible, infectious, and removed counts in a closed, uniformly mixed population | SIR rates, the instantaneous infection threshold, and the conserved logarithmic quantity | positive constant transmission and removal coefficients, no return to susceptibility, positive infectious count for the threshold and positive susceptible count for the logarithm | `counting` | defined |
| `populations` | a population with carrying capacity, a prey and predator pair, and genotype frequencies at one locus | logistic growth stays between zero and capacity and approaches capacity, Lotka–Volterra keeps a logarithmic quantity, and Hardy–Weinberg frequencies arise in one generation | logistic starts strictly between zero and positive capacity with positive growth, Lotka–Volterra with positive counts and coefficients, and independent gamete draws from one shared two-allele pool | `counting` | defined |
| `membrane_transport` | gate fractions and permeability-weighted monovalent ion concentrations | Hodgkin–Huxley gate bounds and Goldman–Hodgkin–Katz voltage monotonicity | nonnegative opening and closing rates; constant-field voltage with positive weighted sums and positive absolute temperature | `constants` | defined |
