# Chemistry and life ranges

The [range catalog](../ranges.md) explains how the checker uses these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `encodes` | `genetic_code` | The gene is whole codons, begins with a start codon, and ends with its only stop. |
| `melts_within` | `dna_melting` | The salt is 1 M NaCl, for which the parameters were measured. |
| `carries` | `variants` | The file is on a reference genome on the list, and reads two of the listed bases there. |
| `born_lande` | `ionic_crystals` | Both elements are listed and differ in electronegativity by more than 1.7, and the Born exponent is from 5 to 12. |
| `logistic_growth_rate` | `populations` | Population is nonnegative, and capacity and the growth coefficient are positive numbers. |
| `sir_susceptible_rate` | `epidemics` | Nonnegative counts S and I and positive inverse-time transmission and removal rates. |
| `sir_infectious_rate` | `epidemics` | Nonnegative counts S and I and positive inverse-time transmission and removal rates. |
| `sir_removed_rate` | `epidemics` | Nonnegative counts S and I and positive inverse-time transmission and removal rates. |
| `lotka_volterra_prey_rate` | `populations` | Nonnegative populations and four positive inverse-time coefficients. |
| `lotka_volterra_predator_rate` | `populations` | Nonnegative populations and four positive inverse-time coefficients. |
| `hardy_weinberg_homozygote_frequency` | `populations` | The frequency of the allele in the shared gamete pool is between zero and one inclusive. |
| `hardy_weinberg_heterozygote_frequency` | `populations` | The frequency of the allele in the shared gamete pool is between zero and one inclusive. |
| `hauy` | `crystal_shapes` | A nonzero integer triple and an exact nonzero rational plane level. |
| `mitscherlich` | `crystal_shapes` | Two different listed salts with the same anion and cation radii within 15% of the smaller. |
| `vegard` | `crystal_shapes` | An interior mole fraction and positive cubic edges of one form, with end-member mismatch below 10% of the smaller edge. |

## Crystal shapes

Haüy’s rational intercepts are exact. An axis with zero Miller index is parallel to the
plane at a nonzero level. Face angles use the reciprocal metric for any positive definite
cell. The calcite comparison uses Wright’s optical reading and a separate X-ray cell.

Mitscherlich’s tally describes the listed salts. Twelve of 13 pairs share a crystal
form. Rubidium chloride and caesium chloride are the exception.

Vegard’s acceptance band is within 0.5% of the mole-fraction-weighted mean. The
KBr–KI and RbCl–RbBr measurements are about 0.12% and 0.25% above the line. Measured
NaCl–KCl end members differ by about 11.55%, outside the range, and the near-equimolar
cell is about 0.43% above the line.

## Molecular dispersion

`cloud_attraction.hold` compares two finite neutral, closed-shell fragments of H, C, N, and O
using PBE or PBE0. Its MBD@TS option uses the density from rich orbitals, one isotropic oscillator
per atom, and Fermi damping with the published range parameter. The calculation requires all
squared mode frequencies to be strictly positive. Its numerical bounds cover the oscillator
matrix calculation. The S22 comparisons in the program report errors against CCSD(T).

D3(BJ) uses finite geometries and distinct positions, with coordination-dependent two-body
C6 and C8 terms. The comparison with simple-dftd3 uses the same pair terms and reference data.
Periodic lattices and overlap or exchange corrections are outside the oscillator model.

## Glycolysis

The [glycolysis network](../../../src/lib/cells/cells_metabolism.totum.py) uses signed fluxes. The base medium allows glucose uptake and pyruvate secretion, each up to 1 mmol/s. ATP, ADP and AMP together, NAD+ and NADH together, and total phosphorus each stay constant for every flux. Carbon stays constant when both exchanges carry zero flux. Otherwise its change is minus six times glucose flux and minus three times pyruvate flux. In the ATP-open medium, ATP secretion of up to 1 mmol/s can lower the adenylate pool by that rate. These identities are exact.

At steady state, ATP export in the ATP-open medium is zero because the adenylate pool
has no source. The lactate fermentation model caps glucose uptake at 1 mmol/s and
lactate and proton secretion at 2 mmol/s each. All other exchanges are closed.
Hydrolysis can use at most two ATP per glucose taken up and reaches 2 mmol/s at full uptake.
The ceiling is exact and applies to the stated glycolysis and fermentation reactions.
An aerobic whole-cell yield requires respiratory reactions and a separate medium.

The combined ATP, ADP, AMP, NAD⁺ and NADH pool is conserved for every signed flux in
the glucose and pyruvate medium. Its certificate uses the five species rate equations.

## Acetaldehyde on ethanol feed without NAD⁺

The [gene-to-growth example](../../../examples/gene_to_growth.totum.py) uses ethanol
oxidation as the sole reaction. Ethanol uptake and secretion of acetaldehyde, NADH
and protons are each capped at 1 mmol/s, and NAD⁺ exchange is closed. Requiring the
reaction to produce at least 1 mmol/s of acetaldehyde makes steady state infeasible.

## E. coli core network

The [E. coli core network](../../../src/lib/cells/ecoli_core.totum.py) conserves ATP + ADP + AMP, NAD+ + NADH, and NADP+ + NADPH for every flux. Carbon and phosphorus can change only through exchange. The anaerobic glucose medium allows glucose, ammonium, and phosphate uptake up to 1 mmol/s each and water and proton uptake up to 20 mmol/s each. Both directions of oxygen exchange are closed. Every other exchange allows secretion up to 20 mmol/s. At steady state, secretion is at most two D-lactate per glucose taken up, including zero lactate at zero glucose uptake. Closing ammonium uptake rules out positive net L-glutamate production at steady state, so the model cannot support growth requiring that precursor. The results are exact for these reactions, directions, and bounds.

## Cell populations

In `cells_populations`, the rate function takes nonnegative biomass and substrate, positive
feed, uptake and dilution, and nonnegative death. Biomass and substrate use the same normalized
resource units. The proofs start with biomass plus substrate equal to feed. They apply to a
well-mixed vessel with cell-free feed, linear uptake, unit yield, and immediate recycling of
dead biomass. Positive biomass settles to feed minus break-even when feed is above break-even.
At or below break-even it tends to zero. Zero initial biomass stays zero.

The Gompertz and logistic fits cover day 18 through day 38 after implantation for LM2-4
breast carcinoma xenografts in female SCID mice. They use the fixed day-zero volume of 1 mm³
and published median coefficients. The data supply no bound on prediction error. See
[the cell library](../../../src/lib/cells/README.md#populations-on-a-shared-medium) for the
calibration source and model assumptions.

In [`tumour_populations`](../../../src/lib/cells/tumour_populations.totum.py), the fixed-capacity
model assumes common density-limited proliferation and positive populations. Under
nonnegative losses, populations starting below capacity stay positive and below capacity.
Without losses, a continuing motion approaches capacity from below.

The mixed-medium rates take nonnegative populations and substrate, positive feed, uptake
and dilution, and nonnegative basal death and extra losses. Each input must be a number.
The share proof starts with both populations positive. The sensitive population has at
least as large an extra loss as the resistant population, with both losses constant during
treatment. Both types have equal uptake and basal death, with no conversion between them.
Division consumes substrate at unit yield and deaths immediately recycle biomass.

For recovery, the initial total resource equals the feed and both populations are
positive. Feed must exceed the untreated break-even substrate, (basal death + dilution) /
uptake. At a finite switch the state is continuous and both extra losses become zero.
The total then tends to feed minus break-even. A positive total starting below the
untreated equilibrium stays below it during treatment and grows toward it after the switch.

The exposure theorem uses a positive constant signal and times satisfying
`0 ≤ earlier < later ≤ observed`. The earlier onset adds exposure equal to the signal
level times the delay.
[Mixed populations under treatment](../../../src/lib/cells/README.md#mixed-populations-under-treatment).
