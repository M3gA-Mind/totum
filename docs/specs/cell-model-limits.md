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
- **Conservation.** A conserved quantity stays fixed under the changes covered by the proof.
  Exchanges or processes outside that scope can change the quantity in a real cell.
- **Fits and optima.** A fit describes data through a chosen equation. An optimum depends on a
  chosen objective. Their interpretation depends on those choices and on independent evidence.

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
from the library's scope.

Totum's genotype reader reads local files. The project excludes genotypes from its proof
files, records of guesses, and parser error messages. An error message may name a variant
identifier. A program can explicitly read and disclose the alleles it receives, so these
rules describe Totum's own handling. See [ADR 51](../adr/0051-describe-the-chemistry-of-life.md)
and [Sequences and genomes](sequences.md).
