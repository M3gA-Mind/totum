# Limits of cell models

A mathematical model describes selected processes under stated assumptions. A proof establishes
what follows from those assumptions. Measurements establish how well the model describes a
biological system under the conditions studied.
[Totum's map of the world](world.md) and [review of biology](../research/biology/README.md)
describe where the available evidence supports each kind of claim.

## Read a result with its assumptions

- **Feasibility and bounds.** An impossibility result rules out the stated outcome under the
  model's constraints. A yield ceiling bounds the yield under those constraints. Whether those
  constraints describe a real cell is a separate experimental question.
- **Unavailable reactions or genes.** A blocked reaction or a result under the removal of a
  modelled function concerns the specified network and assumptions. The biological effect of
  a change requires evidence about the actual organism.
- **Conservation.** A conserved quantity stays fixed under the changes covered by the proof.
  Exchanges or processes outside that scope can change the quantity in a real cell. For
  example, ATP, ADP, and AMP have a fixed total under the internal glycolysis network
  reactions, and exporting ATP lowers that total. The flux identity applies even while
  amounts are changing. [Glycolysis network](../../src/lib/cells/cells_metabolism.totum.py).
- **Population changes.** A claim about a population's share, bounds, or long-term behaviour
  follows from the specified rates and starting conditions. See the
  [hypothetical tumour population model](../../src/lib/cells/README.md).
- **Fits and optima.** A fit describes data through a chosen equation. Report a cell-model
  result that depends on a chosen objective as `computed`, and name the objective in the
  claim. A mathematical certificate for the optimum checks the calculation for that objective.
  Independent evidence is needed to say how well the model describes a cell.
  [Objective-free rule](../adr/0089-state-what-a-cell-model-may-claim.md#objective-free-rule).

See the [review of metabolic and whole-cell models](../research/biology/README.md).

## Compare a prediction with a baseline

Sanghvi and colleagues compared a whole-cell model with measured growth rates for 86 viable
*Mycoplasma genitalium* strains. The model and experiment gave statistically indistinguishable
rates for 84% of the strains. A baseline that assigned the wild-type rate to every strain
would have scored 94% by the same criterion. Both percentages refer to that set of strains
and that measure of agreement. The discrepancies gave the authors hypotheses to investigate.
[Sanghvi et al. 2013](https://doi.org/10.1038/nmeth.2724).

## Personal genomes and health

Totum's genome features cover sequence and molecular claims within the scope of
[ADR 51](../adr/0051-describe-the-chemistry-of-life.md). That decision excludes diagnosis,
disease risk scores, prognosis, and predictions about a patient's response to treatment
from the library's scope. Clinical use of a model needs evidence for the specific population,
outcome, and setting in which its result would be used. Published research on human metabolic
models includes work on biomarkers and potential targets.
[Mardinoglu and Palsson 2025](https://doi.org/10.1038/s41576-024-00768-0),
[Tatka et al. 2023](https://doi.org/10.1186/s12967-023-04290-5).

[Totum's genotype reader](../../src/totum/genotypes.py) reads local files. The project excludes genotypes from its proof
files, records of guesses, and parser error messages. An error message may name a variant
identifier. A program can explicitly read and disclose the alleles it receives, so these
rules describe Totum's own handling. See [ADR 51](../adr/0051-describe-the-chemistry-of-life.md)
and [Sequences and genomes](sequences.md).
