# Formalising disease mechanism

- **Status:** Literature review. Not a decision.
- **Date:** 2026-12-10

The goal behind this page is the owner's: work backwards from a disease to its mechanism.
This is a review of how that is done formally today, what the formalisms can prove, and
what the record shows about whether their conclusions hold up. As in
[`README.md`](README.md), everything here is about understanding disease. Nothing here
concerns designing or enhancing pathogens.

The short answer: the chain from a molecular lesion to a phenotype is formalised in three
disconnected pieces — an ontology that *names* the phenotype, a diagram or network that
*asserts* the mechanism, and a statistical method that *estimates* a causal effect. No
formalism joins all three, and the joins are where the errors live.

## The four layers, and what each one can prove

| Layer | Formalism | Can prove | Cannot say anything about |
| --- | --- | --- | --- |
| Naming | HPO, Mondo, GO, ChEBI, SNOMED CT | subsumption, inconsistency of a classification | whether a term applies to a patient |
| Asserting | BioPAX, Reactome, SBGN, Disease Maps, INDRA | that an assertion exists, with provenance | that the assertion is true, or quantitative |
| Executing | SBML-qual, Boolean networks, ODE/QSP models | the consequences of the stated assumptions | whether the assumptions hold in a patient |
| Estimating | potential outcomes, SCMs, Mendelian randomisation | a causal effect *given* untestable assumptions | mechanism; the assumptions themselves |

## Naming: the ontologies are the only part that is genuinely solid

The ontology layer is the mature part of this stack, because the formal object is simple: a
directed acyclic graph of subsumption with disjointness axioms, which a reasoner can check.

- **HPO** (Human Phenotype Ontology) describes phenotypic abnormalities. Release
  `v2026-09-01` was tagged on 2026-09-03; the project reports "over 18,000 terms and over
  156,000 annotations to hereditary diseases"
  ([hpo.jax.org](https://hpo.jax.org/)). The repository is active, last pushed 2026-12-09
  ([GitHub](https://github.com/obophenotype/human-phenotype-ontology)).
- **Mondo** unifies disease definitions across OMIM, Orphanet, DO and NCIt. Release
  `v2026-12-01`, CC-BY-4.0 ([GitHub](https://github.com/monarch-initiative/mondo)).
- **GO** had 39,906 terms at the 2025-07-22 release — 10,155 molecular function, 4,052
  cellular component, 25,699 biological process — and 1,135,364 experimentally supported
  annotations drawn from over 185,000 publications as of July 2025
  ([GO Consortium 2026](https://doi.org/10.1093/nar/gkaf1292)). That same paper reports 768
  terms added and 4,173 obsoleted over three years, which is the number to remember: an
  ontology is not a fixed vocabulary, and an analysis that does not record its release
  version is not reproducible. The Consortium says so explicitly.
- **ChEBI** supplies chemical identity, and GO's `go-plus` edition imports it. This is the
  one ontology directly relevant to Totum: it is the standard answer to "which molecule
  is this", and the thing Totum's `molecule(C + H * 4)` deliberately does *not* defer to.
- **SNOMED CT** is the clinical terminology, licensed per country, and the HPO–SNOMED
  mapping work is maintained separately
  ([SNOMED, updated 2025-12-16](https://conf.spaces.snomed.org/wiki/spaces/CC/pages/131826267/Human+Phenotype+Ontology+and+SNOMED+CT)).

What this layer got right, and Totum should copy: a term is an identifier with a
definition and a release date, and every annotation carries an evidence code saying how it
was obtained. What it cannot do: no amount of ontology says *why* a variant causes the
phenotype it is annotated with.

## Asserting: GO-CAM is the interesting development

GO has added **GO Causal Activity Models** (GO-CAMs), which link several annotations into a
causal model of a pathway rather than a bag of independent statements
([GO Consortium 2026](https://doi.org/10.1093/nar/gkaf1292)). That is the field moving in
the direction Totum cares about: from a labelled graph towards something with semantics.
The PAN-GO human functionome v2.0 now covers 84% of human protein-coding genes, with 47%
annotated in all three aspects (same paper). So even the most complete causal annotation of
human gene function leaves more than half of genes without a full functional description.

Disease Maps and INDRA are covered in [`README.md`](README.md). The important point for
disease mechanism is the translation step: CaSQ turns a curated CellDesigner diagram into an
SBML-qual Boolean network that GINsim, MaBoSS or CellCollective can simulate, preserving
annotations and layout ([Ostaszewski et al.
2021](https://doi.org/10.15252/msb.202110387)). This is the only place in the literature
where "a drawing of a mechanism" becomes "a thing that computes" by a documented, reusable
translation. It is also where the information loss happens, and the paper is clear that
large-scale mechanistic modelling needs the diagrams transformed into causal networks first.

The COVID-19 Disease Map's own results page is a fair measure of what this buys: from 3,573
proteins and the compiled drug-target information they inferred 1,429 drugs, chemicals and
miRNAs against the identified nodes, narrowing to 228 unique drugs or chemicals for 46
targets ([Niarakis et al. 2024](https://doi.org/10.3389/fimmu.2023.1282859)). The paper
reports that the results "revealed drugs already tested for anti-COVID-19 efficacy,
providing a mechanistic context for their mode of action" — that is, retrospective
explanation plus a candidate list, not a validated prediction.

## Estimating: Mendelian randomisation as a formal method

Mendelian randomisation is the most formal causal-inference method in common use in disease
genetics. It is instrumental-variable estimation with a genetic variant as the instrument,
and it rests on three assumptions:

1. relevance — the variant is associated with the exposure;
2. exchangeability — the variant is not associated with the outcome through a confounder;
3. exclusion restriction — the variant affects the outcome only through the exposure.

**Only the first can be verified from data.** The other two "cannot be formally tested and
must be justified either on the basis of scientific understanding, or empirically supported
based on the application of statistical methods"
([Burgess et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11389083/)). That paper is titled
"Addressing the credibility crisis in Mendelian randomization", which tells you the state of
the field from the inside.

The replication record is weaker than the method's reputation. A 2015 analysis assembled 29
MR applications from two reviews, found five that were also RCT targets, and reported that in
nearly all of those the MR study came *after* the trial and confirmed it; the one case where
MR led — homocysteine and stroke — was followed by folic-acid trials with conflicting
results ([Pickrell 2015, preprint](https://www.biorxiv.org/content/biorxiv/early/2015/04/16/018150.full.pdf); a preprint, not
peer-reviewed, and I flag it as such). The same work shows by simulation that a small number
of pleiotropic loci produces false positives, and that the problem *grows worse as sample
sizes increase*.

A 2023 systematic attempt to triangulate MR against RCTs across ClinicalTrials.gov, PubMed
and EpigraphDB concluded that it could not derive a numerical estimate of MR's reliability at
all, because too few matched exposure–outcome pairs exist; it also found that only 13% of
completed RCTs it identified had submitted results to the database
([Sobczyk et al. 2023, PMC10533809](https://pmc.ncbi.nlm.nih.gov/articles/PMC10533809/)). And a
meta-epidemiological review of 116 UK Biobank MR papers found that completeness of reporting
on individual items ranged from 3% to 100%, with palindromic variants, variant replication
and missing data "often not completely addressed (<11%)"
([BMJ EBM 2022](https://ebm.bmj.com/content/ebmed/early/2022/12/08/bmjebm-2022-112006.full.pdf)).

**What this means for a language.** MR's output is a number with a confidence interval whose
validity depends on assumptions the data cannot check. A language built on exact arithmetic
and guaranteed error bounds has no honest way to represent that: the bound is not
computable. The correct representation of an MR estimate in Totum is not a `measured`
quantity. It is a cited claim, outside the computation.

## Reproducibility and FAIR-model standards

This is where the evidence is strongest and the lesson for Totum sharpest.

| Standard | Year | What it fixes | Status |
| --- | --- | --- | --- |
| MIRIAM | 2005 | minimum annotation so a model can be reused and searched | [Le Novère et al. 2005](https://doi.org/10.1038/nbt1156) |
| MIASE | 2011 | minimum information about a simulation experiment | referenced by SED-ML |
| SED-ML | 2011 | the experiment: which model, which solver, which plot | L1V5 tagged 2024-11-18 |
| COMBINE archive (OMEX) | 2014 | one ZIP with model + experiment + data + manifest | [Bergmann et al. 2014](https://doi.org/10.1186/s12859-014-0369-z) |
| OMEX metadata v1.0 | 2020 | how to annotate everything inside the archive | [Neal et al. 2020](https://doi.org/10.1515/jib-2020-0020) |
| BioSimulators | 2022 | containerised simulators behind one CLI | registry pushed 2026-12-04; last release 2022-02-28 |

MIRIAM is honest about its own limits in a way worth quoting: "even if it is MIRIAM
compliant, a model may not necessarily make sense in biological terms"
([Le Novère et al. 2005](https://doi.org/10.1038/nbt1156)). Compliance is about the
correspondence between an encoded model and its description, not about the model being right.

And after twenty years of those standards, the measured outcome is the Tiwari result: of 455
curated ODE models, **51% reproduced their paper's results directly**, 9% needed manual
correction of errors in the published equations or parameters, 3% were rescued by author
help, and **37% could not be rescued at all**. The leading causes among the diagnosable
failures were missing parameter values (52 models), missing initial conditions (44) and
inconsistent model structure (36). Of 90 corresponding authors contacted, 27 replied
([Tiwari et al. 2021](https://doi.org/10.15252/msb.20209982)). The authors state that 49%
is an underestimate, because models that looked non-reproducible on first inspection were
less likely to be selected for curation in the first place.

## How much of this has been prospectively validated?

Honestly: very little, and the field mostly does not measure it.

- **Whole-cell models.** One prospective test exists at scale, and it is the one Karr's group
  ran on itself: 86 viable knockout strains, 84% of growth rates statistically
  indistinguishable from experiment, against a 94% null baseline
  ([Sanghvi et al. 2013](https://www.nature.com/articles/nmeth.2724)). Three `kcat` predictions were
  made from the model and then measured, and matched
  ([same paper](https://www.nature.com/articles/nmeth.2724)) — three, out of a model with hundreds of
  parameters. The *E. coli* models have never been tested against multi-gene knockouts
  ([Gherman et al. 2025](https://www.cell.com/cell-systems/fulltext/S2405-4712(25)00225-X)).
- **Constraint-based models.** Agreement with experiment exceeds 80–90% for well-studied
  organisms on single-gene essentiality, and collapses for epistasis: 2.8% recall of negative
  genetic interactions in yeast, about 50% precision when a call was made
  ([O'Brien, Monk & Palsson 2015](https://www.cell.com/cell/fulltext/S0092-8674(15)00568-1), citing
  Szappanos et al. 2011). Predictions for eukaryotes and higher organisms are described as
  "mixed results" ([FlowGAT, 2024](https://www.nature.com/articles/s41540-024-00348-2)).
- **QSP.** Here prospective validation genuinely happens, because a trial follows. 367 QSP
  submissions reached the FDA by December 2023, 65% supporting Phase I and II
  ([Bai et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11646928/)). Documented prospective successes
  exist — the ISB 2001 trispecific first-in-human dose, where a model built before any
  clinical data predicted a 5 µg/kg starting dose and the first patient results came in line
  ([Rowland Yeo & van der Graaf 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13590434/)), and the Paxlovid
  immunocompromised-duration prediction later confirmed post hoc in EPIC-IC
  ([Wang et al. 2026](https://doi.org/10.70534/qm-2026-0012)). But the same 2026 review
  states that QSP outputs "have rarely been considered as primary evidence of effectiveness",
  that applications are confined to low and moderate model-risk scenarios, and that "there is
  currently no well-defined regulatory path for QSP models to support high-risk scenarios".
- **Disease Maps.** No prospective validation reported; the output is hypotheses and
  prioritised drug candidates.
- **Variant effect prediction.** Deep-learning predictors fail where it matters most: on
  ClinVar VUS carriers alone, AlphaMissense and ESM1b could not distinguish pathogenic
  variants in BRCA1, BRCA2, ATM or CHEK2 that conferred increased cancer risk, and composite
  classifiers had *reduced* discriminative power compared with ClinVar annotations alone
  ([Nature Precision Oncology 2024](https://www.nature.com/articles/s41698-024-00710-x)). A
  calibration study found that about 70% of the gene-score intervals with enough control
  variants exceeded the error budget implied by ClinGen's recommendations, affecting roughly
  22% of analysed VUS ([Tejura et al. 2024](https://doi.org/10.1016/j.ajhg.2024.07.018)).

So: for the question "will this intervention change this phenotype", the only formalism with
a real prospective track record is pharmacokinetic and pharmacodynamic modelling, which
works precisely because it stays close to measurements and far from mechanism.

## The gap from sequence to phenotype

Stated with numbers, because the owner's goal depends on it.

- 53.4% of roughly 4 million ClinVar variants were classified as uncertain significance as of
  December 2025, up from 8.2% in 2013; 90.2% of those are missense, and in a study of over
  1.6 million tested individuals, 41% had at least one VUS and 32% had only VUS findings
  ([Li et al. 2026](https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/200dc514-36da-46e6-ab36-ba201421d52e/content)).
- Of amino-acid-changing variants, only about 2% have been clinically interpreted at all, and
  about 80% of those were interpreted as uncertain
  ([Sinnott-Armstrong et al. 2024](https://doi.org/10.7554/elife.88231)).
- Only about 11% of diagnostic reports from a 2020–21 survey of 19 North American
  laboratories contained a causal pathogenic or likely pathogenic variant, and that is for
  the roughly 2% of the genome where interpretation is possible at all
  ([Fowler & Rehm 2024](https://www.cell.com/ajhg/fulltext/S0002-9297(23)00400-7)).
- Multiplexed assays of variant effect (MAVEs) are the one approach that scales
  experimentally, and they reinterpreted about 70% of TP53 VUS, 50% of BRCA1 and 15% of PTEN
  ([Sinnott-Armstrong et al. 2024](https://doi.org/10.7554/elife.88231)). But MAVEs measure
  one cellular property in one context, and do not cover structural or copy-number variation.
- Protein structure does not close the gap either. AlphaFold's authors state it "has not been
  trained or validated for predicting the effect of mutations", and independent work confirms
  it often returns the wild-type conformation for a variant known to misfold
  ([Agarwal & McShan 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11956457/);
  [Garrido-Rodríguez et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11226102/)).

There is no formalism, and no prospect of one, that takes a genome and returns a phenotype.
This is not a tooling gap. It is the state of knowledge.

## What Totum should take

Proposals, not existing features.

1. **Put the gap in the world map, not on the roadmap.** Draft wording for `world.md`'s
   "What nobody knows": *"Genotype to phenotype: which trait, or which disease, a given
   genome produces. Over half the human variants on record have no known effect, and the
   methods that estimate a causal effect from genetics rest on assumptions that data cannot
   test."* And for "What cannot be computed": *"A cell cannot be computed from its genome.
   The rate constants are missing for about nine in ten enzymes even in the
   best-characterised bacterium, and a whole-cell model is a list of the processes somebody
   wrote down, not a theory with a range."*
2. **Treat a causal estimate as a citation, never as a quantity.** MR estimates, GWAS effect
   sizes and variant-effect predictions must not enter arithmetic. If Totum ever needs
   them, the right word is something like `claim("LDL raises CHD risk", source=..., method="MR")`
   — carried, printed, never computed with. This follows directly from ADR 0004: an inexact
   quantity must carry a *guaranteed* bound, and none of these do.
3. **Require the release version of any ontology or database a program names.** The GO
   Consortium's own instruction — always cite the release — is exactly the discipline
   Totum's `measured(text, source)` already imposes on numbers. Extend it to identifiers.
4. **Make reproducibility the selling point, because the field's failure is specific and
   measured.** Of the diagnosable reproducibility failures in Tiwari's 455 models, the top
   three causes were missing parameters, missing initial conditions and inconsistent
   structure. All three are *type errors* in a language where every quantity must exist, carry
   units, and come from somewhere. That is the one place where Totum's design beats SBML
   on its own ground, and the claim is defensible with numbers.
5. **Do not model disease.** Nothing in this literature supports a `disease` type or a
   mechanism inference engine. What is defensible is the layer below: biochemistry with
   conserved atoms, sourced thermodynamics and measured kinetics — see
   [`biochemistry-layer.md`](biochemistry-layer.md).

## Sources

- GO Consortium (2026). The Gene Ontology knowledgebase in 2026. *NAR* 54:D1779.
  https://doi.org/10.1093/nar/gkaf1292
- Human Phenotype Ontology. https://hpo.jax.org/ ·
  https://github.com/obophenotype/human-phenotype-ontology
- Mondo Disease Ontology. https://github.com/monarch-initiative/mondo
- HPO and SNOMED CT (updated 2025-12-16).
  https://conf.spaces.snomed.org/wiki/spaces/CC/pages/131826267/Human+Phenotype+Ontology+and+SNOMED+CT
- Ostaszewski M et al. (2021). COVID-19 Disease Map. *Mol Syst Biol* 17:e10387.
  https://doi.org/10.15252/msb.202110387
- Niarakis A et al. (2024). Drug-target identification in COVID-19 disease mechanisms.
  https://doi.org/10.3389/fimmu.2023.1282859
- Burgess S et al. (2024). Addressing the credibility crisis in Mendelian randomization.
  *BMC Medicine*. https://pmc.ncbi.nlm.nih.gov/articles/PMC11389083/
- Sobczyk MK et al. (2023). Systematic comparison of Mendelian randomisation studies and
  randomised controlled trials. *BMJ EBM*. https://pmc.ncbi.nlm.nih.gov/articles/PMC10533809/
- Reporting and methodological quality of MR studies in UK Biobank (2022). *BMJ EBM*,
  accepted manuscript. https://ebm.bmj.com/content/ebmed/early/2022/12/08/bmjebm-2022-112006.full.pdf
- Pickrell J (2015). Fulfilling the promise of Mendelian randomization. Preprint, not
  peer-reviewed. https://www.biorxiv.org/content/biorxiv/early/2015/04/16/018150.full.pdf
- Le Novère N et al. (2005). MIRIAM. *Nat Biotechnol* 23:1509.
  https://doi.org/10.1038/nbt1156
- Bergmann FT et al. (2014). COMBINE archive and OMEX. *BMC Bioinformatics* 15:369.
  https://doi.org/10.1186/s12859-014-0369-z
- Neal ML et al. (2020). OMEX metadata specification v1.0.
  https://doi.org/10.1515/jib-2020-0020
- Tiwari K et al. (2021). Reproducibility in systems biology modelling. *Mol Syst Biol*
  17:e9982. https://doi.org/10.15252/msb.20209982
- Sanghvi JC et al. (2013). Accelerated discovery via a whole-cell model. *Nat Methods*
  10:1192. https://www.nature.com/articles/nmeth.2724
- Gherman IM et al. (2025). *Cell Syst*. https://www.cell.com/cell-systems/fulltext/S2405-4712(25)00225-X
- O'Brien EJ, Monk JM, Palsson BO (2015). *Cell* 161:971.
  https://www.cell.com/cell/fulltext/S0092-8674(15)00568-1
- FlowGAT (2024), npj Systems Biology and Applications. *npj Syst Biol Appl*.
  https://www.nature.com/articles/s41540-024-00348-2
- Bai JPF et al. (2024). Regulatory QSP submissions to the FDA.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11646928/
- Wang W et al. (2026). Strategies for successful application of QSP platform models.
  https://doi.org/10.70534/qm-2026-0012
- Rowland Yeo K, van der Graaf PH (2026). From prediction to decision making: PBPK and QSP as
  regulatory-grade NAMs. https://pmc.ncbi.nlm.nih.gov/articles/PMC13590434/
- Li Q et al. (2026). Variants of uncertain significance. *Genome Med*.
  https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/200dc514-36da-46e6-ab36-ba201421d52e/content
- Sinnott-Armstrong N et al. (2024). Understanding genetic variants in context. *eLife*.
  https://doi.org/10.7554/elife.88231
- Fowler DM, Rehm HL (2024). Will variants of uncertain significance still exist in 2030?
  *AJHG*. https://www.cell.com/ajhg/fulltext/S0002-9297(23)00400-7
- Tejura M et al. (2024). Calibration of variant effect predictors. *AJHG*.
  https://doi.org/10.1016/j.ajhg.2024.07.018
- Phenotypic evaluation of deep learning models for germline variant pathogenicity (2024).
  *npj Precis Oncol*. https://www.nature.com/articles/s41698-024-00710-x
- Agarwal V, McShan AC (2024). https://pmc.ncbi.nlm.nih.gov/articles/PMC11956457/ ·
  Garrido-Rodríguez P et al. (2024). https://pmc.ncbi.nlm.nih.gov/articles/PMC11226102/
