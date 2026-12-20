---
description: Follow yeast ADH1 from DNA to a certified network claim and see where cell models need biological evidence.
---

# Limits of cell models

A mathematical model describes selected processes under stated assumptions. A proof establishes
what follows from those assumptions. Measurements establish how well the model describes a
biological system under the conditions studied.
[Totum's map of the world](world.md) and [review of biology](../research/biology/README.md)
describe where the available evidence supports each kind of claim.

## Read a result with its assumptions

- **Feasibility and bounds.** An impossibility result rules out the stated outcome under the
  model's constraints. For example, the lactate fermentation network supplies at most two ATP
  per glucose taken up at steady state. Its reactions and exchanges define the scope of the
  yield. [Glycolysis network](../../src/lib/cells/cells_metabolism.totum.py).
  In the E. coli core, closing ammonium uptake blocks net L-glutamate production at steady state.
  Any growth that requires that precursor is ruled out in the model. The zero-flux steady state
  still satisfies the medium. [E. coli core](../../src/lib/cells/ecoli_core.totum.py).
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
  [hypothetical tumour population model](../../src/lib/cells/README.md#mixed-populations-under-treatment)
  for selection among pre-existing types and return to an untreated equilibrium. The
  exposure theorem integrates a constant abstract signal through a fixed observation time.
  See also the [shared-medium equations](../../src/lib/cells/README.md#populations-on-a-shared-medium).
  The Gompertz and logistic curves describe the cited mouse tumour data. The medium model's
  proofs give no evidence for either fitted curve.
- **Fits and optima.** A fit describes data through a chosen equation. Report a cell-model
  result that depends on a chosen objective as `computed`, and name the objective in the
  claim. A mathematical certificate for the optimum checks the calculation for that objective.
  Independent evidence is needed to say how well the model describes a cell.
  [Objective-free rule](../adr/0089-state-what-a-cell-model-may-claim.md#objective-free-rule).

See the [review of metabolic and whole-cell models](../research/biology/README.md).

## Gene rules and their evidence

Follow the public baker’s yeast ADH1 coding sequence to a steady-state claim. The cited
enzyme activity enables ethanol oxidation. A one-reaction network then asks whether it can
sustain acetaldehyde output with ethanol available and no supply of NAD⁺.

```python totum
cells, code, amino = use("cells_gene_reactions"), use("genetic_code"), use("amino_acids")
assert code.encodes(cells.adh1_gene, cells.adh1 + protein("*"), code.standard)
assert str(formula(amino.formula_of(cells.adh1))) == "C1644H2585N441O490S15"

metabolites = use("metabolites")
oxidation = cells.ethanol_oxidation
annotations = {"ADH1": cells.adh1_annotation}
present = {"ADH1": cells.adh1_gene}
gene_evidence = cells.gene_reaction_data(
    oxidation, cells.adh1_rule, present, annotations, code.standard
)

species = {
    "ethanol": ethanol,
    "NAD+": metabolites.nad,
    "acetaldehyde": read_smiles("CC=O"),
    "NADH": metabolites.nadh,
    "proton": metabolites.proton,
}
names = {molecule: name for name, molecule in species.items()}
sides = tuple(
    {names[molecule]: count for molecule, count in side.amounts.items()}
    for side in (oxidation.reactants, oxidation.products)
)
limit = quantity("1 mmol/s")
bath = medium(
    "ethanol feed without NAD+",
    [
        exchange("ethanol", taken_up=limit),
        exchange("NAD+", taken_up=quantity("0 mmol/s")),
        exchange("acetaldehyde", given_off=limit),
        exchange("NADH", given_off=limit),
        exchange("proton", given_off=limit),
    ],
)
model = network([sides], composition=species, medium=bath)


@theorem
def adh1_enables_ethanol_oxidation():
    return show_gene_reaction(gene_evidence, enabled=True)


@theorem
def oxidation_cannot_sustain_acetaldehyde_output():
    return cannot_make(model, bath, "acetaldehyde")
```

1. **Exact translation and formula.** Under the standard genetic code, the RefSeq coding
   sequence spells the UniProtKB chain. Counting atoms in that unmodified chain gives the
   formula in the second assertion.
   [RefSeq NM_001183340.1](https://www.ncbi.nlm.nih.gov/nuccore/NM_001183340.1),
   [UniProtKB P00330](https://www.uniprot.org/uniprotkb/P00330/entry).
2. **Cited activity and exact enablement.** The ethanol activity assay supplies the enzyme
   assignment recorded by `catalyses`. Utekal and colleagues also assayed a recombinant,
   tagged copy of S288C Adh1. Given the assignment and the supplied sequence, the single-gene
   rule `(("ADH1",),)` enables the reaction. The gene certificate records the citation and
   rechecks the translation and Boolean rule.
   [Primary assay](https://pubmed.ncbi.nlm.nih.gov/8463307/),
   [S288C assay](https://doi.org/10.2478/s11756-014-0376-6).
3. **Declared network and medium.** The program copies the coefficients of the same reaction
   into one network column and checks atom and charge balance. The hypothetical medium allows
   ethanol uptake and secretion of each product, each up to 1 mmol/s. The NAD⁺ exchange is
   closed in both directions. The model contains only ethanol oxidation, so it has no reaction
   to regenerate NAD⁺.
4. **Certified consequence.** Each turnover consumes one NAD⁺ and makes one acetaldehyde.
   Their sum is constant under the internal reaction. The medium supplies neither species,
   so steady state forces acetaldehyde output to zero. Zero flux satisfies the constraints.
   The proof checker replays the conservation witness using the written matrix and the list of
   species the medium can supply. Flux and growth in living yeast require evidence about the
   rest of its metabolism. [Production at steady state](networks.md#production-at-steady-state).

Pass a rule such as `(("a", "b"), ("c",))` to `reaction_enabled`. The first alternative requires
both genes and the second requires only `c`. A gene is absent when its key is omitted from the
present-sequence mapping. Provide a cited assignment for every gene named by the rule, even
when absent. A present sequence that disagrees with its annotated protein is refused. Count
the atoms in the unmodified translated chain separately with `amino_acids.formula_of`.

BiGG stores infix AND/OR rules. SBML FBC stores nested AND and OR nodes. In BiGG's
`e_coli_core` SBML, PFL and ATPS4r reach three operator levels as written, counting AND/OR
nodes on the longest path. Distributing AND over OR expresses any positive rule in Totum's
alternatives form, though the number of alternatives can grow. The API accepts explicit
alternatives without parsing SBML or BiGG text.
[BiGG core model](https://biggdata.ucsd.edu/models/e_coli_core),
[SBML FBC specification](https://sbml.org/specifications/sbml-level-3/version-1/fbc/sbml-fbc-version-2-release-1.pdf).

In EcoCyc 28.5 for *E. coli* K-12 MG1655, 397 of the 3,376 genes with an assigned molecular
function (about 12%) had computationally predicted functions, while 2,979 had experimental
evidence. A further 1,165 had unknown molecular function. The predicted count includes
computational inference and does not give the fraction specifically propagated by homology.
A separate 2001 analysis put the fraction of all *E. coli* K-12 genes with a tentative
assignment by sequence similarity to a known gene in another organism, and without an
experimental check in *E. coli*, at 29.5%. The two surveys use different definitions and
annotation snapshots.
[EcoCyc database, table 2](https://doi.org/10.1128/ecosalplus.esp-0019-2024),
[Serres et al. 2001](https://doi.org/10.1152/physiolgenomics.00086.2001).

## Replay five cell-model claims

Run the [gene-to-growth example](../../examples/gene_to_growth.totum.py) from the repository root.
Copy the standalone checker folder next to the exported proof file, then run it with site packages disabled.

```sh
uv run totum --no-sorry --certified --proofs proofs.json examples/gene_to_growth.totum.py
cp -r src/totum/certificates certificates
uv run python -I -S -m certificates proofs.json
```

The last command reports six theorems. The five claims below include the deletion with a
positive demand. The sixth theorem separately certifies a zero knockout maximum when the
demand is removed.

| Claim | What the proof checks | What the proof takes as input |
| --- | --- | --- |
| ADH1 enables ethanol oxidation | Exact translation yields the 348-residue Adh1 sequence, and the Boolean rule enables the reaction. | RefSeq letters, the standard genetic code, and the **cited** enzyme activity from Green et al. |
| The combined cofactor pool is conserved | The five species rate equations sum to zero for every signed flux. No reaction contains all five species. | Stoichiometric rows for ATP, ADP, AMP, NAD⁺ and NADH from the [glucose and pyruvate network](../../src/lib/cells/cells_metabolism.totum.py). |
| Ethanol feed without NAD⁺ cannot sustain 1 mmol/s of acetaldehyde output | The Farkas ray combines NAD⁺ balance with the positive lower bound on the only reaction. Each turnover produces one acetaldehyde. | The cited oxidation reaction, the named medium with closed NAD⁺ exchange, and the stated demand. |
| Deleting ADH1 makes the demanded steady state infeasible | An exact primal and dual witness show the intact biomass drain can carry 1 mmol/s. A Farkas ray rules out the same demand after deletion. | The declared two-column model, single-gene rule, ethanol and NAD⁺ feed, and formal biomass drain. The separate optimum theorem is relative to that chosen drain. |
| A population stays between zero and the feed total | The rate equations preserve nonnegative biomass and substrate and bound biomass for all times of the motion. | The [well-mixed vessel model](../../src/lib/cells/README.md#populations-on-a-shared-medium), initially balanced, with positive feed, uptake and dilution and nonnegative death. |

The proof checker checks the written arithmetic, rate equations and LP witnesses. The
named media, biomass drain, and population equations are model assumptions. The assay is
the empirical link between protein and reaction. Its citation is visible in standalone replay.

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

[Totum's genotype reader](../../src/totum/biology/genotypes.py) reads local files. The project excludes genotypes from its proof
files, records of guesses, and parser error messages. An error message may name a variant
identifier. A program can explicitly read and disclose the alleles it receives, so these
rules describe Totum's own handling. See [ADR 51](../adr/0051-describe-the-chemistry-of-life.md)
and [Sequences and genomes](sequences.md).


## Core knockout comparison

The E. coli MG1655 core growth network adds the published biomass drain to the chemical
reactions. An exact LP certificate shows what the model can attain at steady state under its
oxygenated glucose exchange limits. A gene can be essential in the model when all feasible
knockout fluxes give zero biomass, or when no knockout flux satisfies the constraints.
[Bespoke biomass coefficients and published charge conventions](https://doi.org/10.1128/ecosalplus.10.2.1).

The [Keio experiment](../../examples/experiments/keio_glucose.totum.py) compares the computed
calls with growth of BW25113 deletion strains in glucose MOPS after 48 hours. The endpoint is
the reported OD600 relative to the Figure 6 cutoff of 0.084. Both strains are K-12. The model’s
finite oxygen uptake cap is hypothetical, and the experiment reports an incubation without
shaking. The workbook provides comparable readings for 128 of the 134 modeled genes.
124 calls agree and four disagree. The paper gives no assay-specific false-positive rate
for this cutoff. [Baba et al., Figure 6 and Supplementary Table 3](https://doi.org/10.1038/msb4100050).
