# A first biology layer that is real

- **Status:** Proposal for discussion, followed by
  [ADR 51](../../adr/0051-describe-the-chemistry-of-life.md), which also brings in genetics and a
  short list of variants in a person's genome.
- **Date:** 2026-12-10

[`README.md`](README.md) reviews what the field's languages can and cannot do.
This page answers the design question: if Chemlean is to reach from molecules towards
organisms, what is the smallest first step that is honest? Everything below is about
describing and checking biochemistry. Nothing here is about designing or enhancing
organisms or pathogens.

## The answer in one paragraph

Add `src/lib/biochemistry/`, with four programs, built on the `kinetics`,
`thermodynamics`, `equilibrium`, `matter` and `constants` programs that already exist. Keep
species as they are: ordered atoms and a charge. Claim nothing about genomes, cells,
phenotypes or disease, and write the reasons into the world map's "what nobody knows" and
"what cannot be computed" sections. This buys a real, testable layer of life — the part of
biology that is chemistry with a particular stoichiometry — without a single claim the
literature cannot support.

## Why stop at biochemistry

Three measured facts from [`README.md`](README.md) set the boundary.

- **Stoichiometry holds.** A metabolic reaction conserves atoms and charge, exactly as a
  combustion reaction does. Chemlean's `conserved`, `balanced` and `balance` already work on
  it, unchanged. Genome-scale reconstructions are mostly stoichiometric matrices for this
  reason: it is the one part of cellular chemistry that is exactly right.
- **Thermodynamics holds, with a stated error.** eQuilibrator's component-contribution
  method produces standard transformed Gibbs energies for genome-scale networks with
  uncertainties, trained on NIST's thermodynamics of enzyme-catalysed reactions database
  ([Beber et al. 2022](https://doi.org/10.1093/nar/gkab1106);
  [Noor et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3708888/)). An error bound
  exists, which is exactly what ADR 0004 requires of an inexact quantity.
- **Rates do not generalise.** `kcat` is measured for about 9% of *E. coli*'s roughly 2,000
  enzyme–reaction pairs, and a random draw from the overall distribution errs by more than
  tenfold on average ([Davidi & Milo
  2017](https://weizmann.elsevierpure.com/ws/files/111308597/rm_COBIOT_LessonsonEnzymeKinetics_AM2017.pdf)).
  So a kinetics program may hold *named, cited* enzymes and refuse to be generic.

Everything above biochemistry fails one of those three tests. That is the line.

## Rows to add to `docs/specs/world.md`

A new section, **Biochemistry**, placed after **Chemistry**. Each row follows the existing
format, and each program's status would be `planned` until it is written.

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `metabolites` | the common metabolites as species: glucose, pyruvate, lactate, ATP, ADP, phosphate, NAD+, NADH, acetyl groups; their molar masses and charges | a metabolite is a species; charge depends on pH, so each is stated at a named pH | dilute aqueous solution near pH 7 | `molecules` | planned |
| `pathways` | a pathway as an ordered list of reactions, with its net reaction | each step conserves atoms and charge; the net reaction is the sum of the steps | the steps are the ones listed; alternative routes exist in a real cell | `conservation` | planned |
| `bioenergetics` | ATP, reducing equivalents, and the energy of a pathway | the Gibbs energy of a pathway is the sum of its steps; coupling to ATP hydrolysis; a pathway must be downhill overall to run | dilute aqueous solution, 298.15 K, stated pH and ionic strength; the concentrations are the ones given | `thermodynamics` | planned |
| `enzymes` | a named enzyme with a measured `kcat` and `K_M` for a named substrate and organism | the Michaelis-Menten rate law; the turnover ceiling `v_max = kcat * [E]`; the diffusion limit on `kcat/K_M` | one substrate, steady state, no allostery or inhibition, at the conditions the constants were measured in | `kinetics` | planned |

Four rows. Nothing about cells, genomes, regulation or organisms, because none of those has
a computable range.

### The measured values each row would be tested against

Each row needs at least one theorem checked against a cited number, as
[AGENTS.md](../../../AGENTS.md) requires. Proposed tests, with the source for each value:

| Program | Theorem | Value, and where it comes from |
| --- | --- | --- |
| `metabolites` | the molar mass of glucose from its formula matches the standard value | `mass(glucose)` already gives 180.156 g/mol from IUPAC abridged weights; the test is that the metabolite table agrees with `molecules.py` |
| `pathways` | glycolysis balances: glucose + 2 NAD+ + 2 ADP + 2 Pi -> 2 pyruvate + 2 NADH + 2 ATP + 2 H2O + 2 H+ | the net reaction is checked by `conserved`, so the test is internal: atoms and charge balance on both sides |
| `pathways` | complete oxidation of glucose balances: C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O | internal; `balance` must find the coefficients 1, 6, 6, 6 |
| `bioenergetics` | ATP hydrolysis is downhill, and the physiological value is more negative than the standard one | Δ<sub>r</sub>G'° ≈ −26 kJ/mol at pH 7.5, ionic strength 250 mM, 298.15 K; Δ<sub>r</sub>G'<sup>m</sup> ≈ −44 kJ/mol at 1 mM reactants ([eQuilibrator, Energy Currency and ATP Hydrolysis](https://equilibrator.weizmann.ac.il/static/classic_rxns/classic_reactions/atp.html)) |
| `bioenergetics` | the ATP yield of glycolysis is 2 per glucose, and the net energy released exceeds the energy stored in 2 ATP | stoichiometry from the `pathways` row; ATP energy from the eQuilibrator value above |
| `enzymes` | the median enzyme is far from the diffusion limit: `kcat` ≈ 10 /s and `kcat/K_M` ≈ 10⁵ M⁻¹s⁻¹, against a diffusion limit of 10⁸–10⁹ M⁻¹s⁻¹ | [Bar-Even et al. 2011](https://doi.org/10.1021/bi2002289): median `kcat` ~10 /s (n = 1,942), median `kcat/K_M` ~10⁵ M⁻¹s⁻¹ (n = 1,882), median `K_M` ~100 µM (n = 5,194) |
| `enzymes` | central carbon and energy metabolism is faster than secondary metabolism | same paper: median `kcat` 79 /s for central-CE versus 2.5 /s for secondary metabolism |
| `enzymes` | Michaelis-Menten reduces to first order well below `K_M` and to zero order well above it | internal: a limit check on the rate law, which is what makes the approximation's range computable |

The glycolysis and glucose-oxidation stoichiometries above are standard textbook
biochemistry, written from memory rather than from a source I opened for this review; they
must be checked against a cited textbook in the change that writes the program, and the
balance check will catch an error in them anyway.

Those are enough to make the layer earn its place: two internal consistency theorems, two
thermodynamic values with a named condition, and three statistics from one paper with
sample sizes.

## Syntax sketch

A proposal. None of this is implemented.

```python
# src/lib/biochemistry/bioenergetics.chem.py  — PROPOSED, does not exist
"""The energy budget of a cell, in ATP."""

from chemlean import *

_thermo = use("thermodynamics")
_metabolites = use("metabolites")

atp_hydrolysis_standard = measured("-26 kJ/mol", "eQuilibrator 3.1, pH 7.5, I = 250 mM, 298.15 K")
atp_hydrolysis_physiological = measured("-44 kJ/mol", "eQuilibrator 3.1, 1 mM reactants")


def pathway_energy(steps, energies):
    """The Gibbs energy of a pathway: the sum of its steps, because energy is a state function."""
    return sum(energies[step] for step in steps)


@law
def runs_downhill(steps, energies):
    """A pathway can proceed only if its total Gibbs energy change is negative.

    This says nothing about how fast it goes, or whether a cell has the enzymes for it.
    """
    return pathway_energy(steps, energies) < quantity("0 kJ/mol")
```

And a test, in the style the language already uses:

```python
# examples/glycolysis.chem.py  — PROPOSED
from chemlean import *

pathways = use("pathways")
energy = use("bioenergetics")

assert pathways.atp_yield(pathways.glycolysis) == 2
assert conserved(
    pathways.net(pathways.glycolysis).reactants, pathways.net(pathways.glycolysis).products
)
assert energy.atp_hydrolysis_physiological < energy.atp_hydrolysis_standard
```

Two things to notice. First, `atp_yield` returns the integer `2`, not a float: the ATP yield
of glycolysis is a stoichiometric coefficient and is exact. Second, the comparison of the
two ATP energies works only because both carry bounds; if the bounds overlapped, Chemlean
would raise rather than guess, which is the right answer.

### One language word this layer would need

Proposal: extend `measured` so a biological constant must state its conditions.

```python
# PROPOSED
hexokinase_kcat = measured(
    "...", "Bar-Even 2011", organism="...", temperature=quantity("298.15 K"), ph=exact("7.0")
)
```

Under the project's rules this is a change to the language, so it goes in `language.py`,
`__init__.py` and `docs/specs/language.md` together, with tests. The justification is
evidential, not aesthetic: `kcat` values vary by orders of magnitude between isozymes and
across organisms, and on average double between 25 °C and 37 °C
([Bar-Even et al. 2011](https://doi.org/10.1021/bi2002289)). A `kcat` without its
conditions is not a measurement of anything.

## What this deliberately does not do

- **No genome, gene or sequence type.** See [`disease-mechanism.md`](disease-mechanism.md):
  53.4% of ClinVar variants are of uncertain significance, and only ~2% of
  amino-acid-changing variants have been interpreted at all. There is nothing to compute.
- **No flux balance.** FBA needs a linear-programming solver, which means either a runtime
  dependency (forbidden without an ADR) or writing a simplex implementation, and it would
  produce an answer that depends on a chosen objective function — a guess dressed as a
  result. The honest version of FBA in Chemlean is the *infeasibility* half: a `@theorem`
  that a proposed flux pattern violates stoichiometry needs no solver.
- **No time-course simulation.** `simulate` has no rates today, and the roadmap already
  lists rate-based simulation as "Next". A biochemistry layer should not be the reason that
  lands; it should use it once it exists.
- **No regulation, allostery or signalling.** Those are where rule-based languages gave up
  mass balance (see PySB in [`README.md`](README.md)), and Chemlean's whole claim rests on
  keeping it.
- **No proteins as structures.** A species is an ordered list of atoms. A 300-residue
  protein is formally expressible and completely useless that way, and ADR 0005's
  build-from-variables rule would make it unreadable. Leave it.

## Draft text for the world map's limits sections

For **What nobody knows**, two entries:

> - **Genotype to phenotype:** which trait, or which disease, a given genome produces. Over
>   half of the human variants on record have no known effect, and the methods that estimate
>   a causal effect from genetics rest on assumptions that no data can test.
> - **Enzyme rates:** the turnover number of most enzymes. Even in *E. coli*, the
>   best-studied organism, about nine in ten enzyme–reaction pairs have never been measured.

For **What cannot be computed**, one entry:

> - **A cell from its parts.** Whole-cell models exist, but each is a list of the processes
>   somebody wrote down, parameterised by constants borrowed from other organisms, and none
>   has a computable range of validity. The published ones state their own error rates
>   honestly and are useful for finding where biology is misunderstood, not for prediction.

And the **Outside this map** section would change from "Biology, geology, weather, and
engineering" to name biochemistry as inside and the rest of biology as outside, with a
pointer to the reason.

## The decisions this needs, in order

1. **An ADR superseding part of ADR 0003.** It must say what "biology" means in scope terms:
   biochemistry in, cells and organisms out, with the evidence above as the reason. Without
   it, `src/lib/biochemistry/` contradicts a decision that is recorded as Accepted.
2. **The world-map rows, merged before any code.** The project's rule is map first.
3. **Whether `measured` gains conditions.** This is the only language change proposed here,
   and it is the one that makes the kinetics row honest rather than decorative.
4. **A decision on pH.** A metabolite's charge depends on pH: ATP is ATP⁴⁻ at pH 7 and a
   different species at pH 4. Chemlean's `ion(atoms, charge)` can express one of them, and
   the `metabolites` row above dodges the problem by naming the pH in the row's "holds when".
   That is a dodge, and somebody should decide whether it is good enough before the layer is
   written.

## Sources

- Beber ME et al. (2022). eQuilibrator 3.0. *NAR* 50:D603.
  https://doi.org/10.1093/nar/gkab1106
- Noor E et al. (2013). Consistent estimation of Gibbs energy using component contributions.
  *PLoS Comput Biol* 9:e1003098. https://pmc.ncbi.nlm.nih.gov/articles/PMC3708888/
- eQuilibrator, Energy Currency and ATP Hydrolysis.
  https://equilibrator.weizmann.ac.il/static/classic_rxns/classic_reactions/atp.html
- Bar-Even A et al. (2011). The moderately efficient enzyme. *Biochemistry* 50:4402.
  https://doi.org/10.1021/bi2002289
- Davidi D, Milo R (2017). Lessons on enzyme kinetics from quantitative proteomics.
  https://weizmann.elsevierpure.com/ws/files/111308597/rm_COBIOT_LessonsonEnzymeKinetics_AM2017.pdf
- Brunk E et al. (2018). Recon3D. https://doi.org/10.1038/nbt.4072
- Tiwari K et al. (2021). Reproducibility in systems biology modelling.
  https://doi.org/10.15252/msb.20209982
