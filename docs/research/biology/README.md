# Languages for living systems

- **Status:** Literature review. Not a decision.
- **Date:** 2026-12-10

## Scope

This folder reviews the languages, notations and data models used to describe living
systems, from a DNA sequence up to a whole cell, a patient and a population: what each can
say, how it runs, and where it stops. Two companion pages go deeper —
[`disease-mechanism.md`](disease-mechanism.md) on how disease mechanism is formalised, the
ontologies behind it, causal inference as a formal method and the reproducibility record;
[`biochemistry-layer.md`](biochemistry-layer.md) on a small first step for Totum, with
the rows it would add to the world map and the numbers each would be tested against.

**What this review is not about.** Everything here is about modelling and understanding
living systems. Nothing in it is about designing, enhancing or making pathogens more
dangerous, and no recommendation below should be read that way. The genetic-design languages
are reviewed as languages — type systems, grammars, compilers — because that is where the
formal ideas are, not as a route to building organisms.

## Conclusions

1. **It is not one language, and the literature has already proved that.** Biology's
   standards split by *what mathematics they commit to*, not by scale: SBML for
   concentrations and rates, SBML-FBC for a stoichiometric linear program, SBML-qual for
   Boolean networks, BioPAX for assertions with no dynamics, SBOL for designs with no
   dynamics, SED-ML for the experiment and OMEX for the bundle. Thirty years of attempts to
   unify them produced a *family* with converters, not one language. Totum reaching
   "molecules to organisms" means several layers with declared ranges — exactly the shape of
   [`docs/specs/world.md`](../../specs/world.md) — not one notation.
2. **Stoichiometry and thermodynamics are formalisable today with sound semantics. Rates
   are only formalisable where somebody measured them.** `kcat` values exist for about 9–10%
   of the roughly 2,000 enzyme–reaction pairs in *E. coli*, the best-characterised organism
   on earth ([Davidi & Milo 2017](https://weizmann.elsevierpure.com/ws/files/111308597/rm_COBIOT_LessonsonEnzymeKinetics_AM2017.pdf);
   [Davidi et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4812741/)). A yeast
   enzyme-constrained model found direct `kcat` matches for 5% of its 3,249 enzymatic
   reactions ([Nilsson et al. 2017](https://doi.org/10.1016/j.cels.2017.11.013)). Every
   genome-scale kinetic model therefore fills the gap by guessing, and the guess errs by
   more than tenfold on average. This is the single hardest fact in the field.
3. **Flux balance analysis is a theorem about a polytope, not about a cell.** It assumes
   steady state and an optimised objective; it cannot predict metabolite concentrations and
   does not represent regulation. Gene-essentiality agreement exceeds 80–90% for
   well-characterised microbes, but in a yeast double-knockout screen the models recovered
   only 2.8% of negative genetic interactions, while being right about half the time when
   they did call one ([O'Brien, Monk & Palsson
   2015](https://www.cell.com/cell/fulltext/S0092-8674(15)00568-1)).
4. **Whole-cell models exist, are honest about their errors, and are not predictive
   engines.** Karr's *M. genitalium* model accounted for known gene essentiality with 79%
   accuracy and got two-thirds of twelve measured knockout growth rates right
   ([Karr et al. 2012](https://www.cell.com/fulltext/S0092-8674(12)00776-3)); the follow-up
   matched 84% of 86 viable strains, against 94% for a null model assuming every viable
   strain grows like wild type
   ([Sanghvi et al. 2013](https://www.nature.com/articles/nmeth.2724)). The *E. coli* models
   cover part of the genome and have never been tested on multi-gene knockouts
   ([Gherman et al. 2025](https://www.cell.com/cell-systems/fulltext/S2405-4712(25)00225-X)).
5. **Half the published dynamical models in biology cannot be reproduced.** Of 455 curated
   ODE models, 51% reproduced their paper's figures directly; 12% more needed corrections or
   author help; 37% could not be rescued, and 70% of contacted authors never replied
   ([Tiwari et al. 2021](https://doi.org/10.15252/msb.20209982)). The authors call 49% an
   underestimate. This is the strongest argument in the whole literature for Totum's
   design: a model whose checks run is worth more than a model with a nicer notation.
6. **The gap from sequence to phenotype is not a software problem.** 53.4% of the roughly
   4 million ClinVar variants are of uncertain significance, 90.2% of those missense
   ([Li et al. 2026](https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/200dc514-36da-46e6-ab36-ba201421d52e/content));
   only about 2% of amino-acid-changing variants have been clinically interpreted at all
   ([Sinnott-Armstrong et al. 2024](https://doi.org/10.7554/elife.88231)). Nobody can compute
   a phenotype from a genome; that belongs in "what cannot be computed", not on a roadmap.
7. **The one successful compiler in this space compiled Boolean logic, not biology.** Cello
   turned Verilog into DNA for 60 circuits in *E. coli*; 45 worked in every output state, and
   92% of 412 output states behaved as predicted
   ([Nielsen et al. 2016](https://doi.org/10.1126/science.aac7341)). It worked because the
   gates were insulated until composition became sound — a language lesson.

## The systems

Maintenance evidence is the latest release or last push, read from the GitHub API or the
project's own release page on 2026-12-10.

| System | Year | Describes | Runs / compiles | License | Maintained | Link |
| --- | --- | --- | --- | --- | --- | --- |
| FASTA | 1985 | sequence, as text | nothing; read by tools | n/a (de facto) | no formal spec exists | [Pearson & Lipman 1988](https://doi.org/10.1073/pnas.85.8.2444) |
| GenBank flat file | 1982 | sequence + annotation records | parsers only | public domain | yes (NCBI releases) | [NCBI](https://www.ncbi.nlm.nih.gov/genbank/) |
| GFF3 | 2005 | feature intervals on a sequence | parsers only | spec in public repo | spec repo last pushed 2024-06-18 | [SO Specifications](https://github.com/The-Sequence-Ontology/Specifications) |
| SAM/BAM, VCF, FASTQ | 2009–11 | alignments, variants, reads | parsers, index formats | Apache-2.0 tools | hts-specs pushed 2026-10-20 | [hts-specs](https://github.com/samtools/hts-specs) |
| SBOL 3 | 2020 (3.1.0, 2022-10-26) | genetic designs, structure + function | data model; no simulator | spec CC-BY; pySBOL3 MIT | pySBOL3 pushed 2026-12-07, v1.2 in 2025-02 | [sbolstandard.org](https://sbolstandard.org/datamodel-specification/) |
| SBOL Visual | 2015 (3.0 in 2021) | glyphs for designs | drawing only | NOASSERTION | repo pushed 2026-11-09, release 2021-05 | [SBOL-visual](https://github.com/SynBioDex/SBOL-visual) |
| GenoCAD | 2007 | construct structure as a context-free grammar | parses and generates designs | web service | site no longer serving content | [Cai et al. 2007](https://doi.org/10.1093/bioinformatics/btm446) |
| Eugene | 2011 | rules and constraints over parts | constraint solving inside Cello | BSD-3-Clause | repo last pushed 2020-08-04 | [CIDARLAB/eugene](https://github.com/CIDARLAB/eugene) |
| Cello / Cello 2.0 | 2016 / 2022 | Boolean circuits in Verilog | compiles Verilog to DNA | MIT (2.0) | Cello-v2 last pushed 2022-05-16 | [Nielsen et al. 2016](https://doi.org/10.1126/science.aac7341) |
| SBML L3V2 Core | 2019-03-29 (Release 2) | reaction networks, math, units | read by ~300 tools | spec free; libSBML LGPL | libSBML 5.22.0 on 2026-12-02 | [sbml.org](https://sbml.org/documents/specifications/level-3/version-2/) |
| Antimony | 2009 | SBML models as readable text | converts to/from SBML | BSD-3-Clause | v3.3.0 on 2026-10-28 | [antimony](https://github.com/sys-bio/antimony) |
| Tellurium | 2016 | SBML + SED-ML in Python | libRoadRunner integrator | Apache-2.0 | 2.2.11.2 on 2025-12-05 | [tellurium](https://github.com/sys-bio/tellurium) |
| COPASI | 2006 | ODE/stochastic biochemical models | own solvers, GUI + CLI | Artistic-2.0 | Build-311 on 2026-10-22 | [copasi.org](http://copasi.org/) |
| BioNetGen (BNGL) | 2004 | rules over structured molecules | network generation or NFsim | MIT | 2.9.5 on 2026-11-25 | [bionetgen.org](https://bionetgen.org/) |
| PySB | 2013 | rule-based models as Python | exports to BNGL/Kappa, SciPy ODE | BSD-2-Clause | v1.17.0 on 2026-02-17 | [pysb.org](https://pysb.readthedocs.io/) |
| Bioscrape | 2019 | stochastic CRNs, inference | Cython simulators | MIT | v1.4.1 on 2026-08-20 | [bioscrape](https://github.com/biocircuits/bioscrape) |
| SBML-FBC + COBRApy | 2013 / 2011 | stoichiometry + flux bounds | linear programming | GPL-2.0 (COBRApy) | 0.32.1 on 2026-08-11 | [cobrapy](https://github.com/opencobra/cobrapy) |
| Recon3D | 2018 | human metabolism, 13,543 reactions | FBA via COBRA | academic, VMH | model frozen; successor is Human-GEM | [Brunk et al. 2018](https://doi.org/10.1038/nbt.4072) |
| Human-GEM | 2020 (v2.1.1, 2026-10-07) | human metabolism, 12,748 reactions | FBA via COBRA/RAVEN | CC-BY-4.0 | yes | [Human-GEM](https://github.com/SysBioChalmers/Human-GEM) |
| CellML | 2001 | component equations, any domain | solved by OpenCOR etc. | Apache-2.0 (libcellml) | libcellml v0.7.2 on 2026-10-20; OpenCOR archived 2025-07-29 | [cellml.org](https://www.cellml.org/) |
| NeuroML 2 + LEMS | 2014 | neurons, channels, networks | LEMS semantics → NEURON etc. | LGPL-3.0 | NMLv2.3.1 in 2024-08; pyNeuroML 2026-11-13 | [neuroml.org](https://docs.neuroml.org/) |
| Virtual Cell | 1997 | spatial reaction-diffusion | own solvers, server-side | NOASSERTION | 8.3.10.01 on 2026-12-10 | [vcell](https://github.com/virtualcell/vcell) |
| Smoldyn | 2004 | particle-based diffusion + reactions | own simulator | GPL-3.0 | v2.76 on 2026-10-26 | [Smoldyn](https://github.com/ssandrews/Smoldyn) |
| MCell | 2001 | Monte Carlo cell microphysiology | own simulator | NOASSERTION | pushed 2026-12-09; last tagged 2020 | [mcell](https://github.com/mcellteam/mcell) |
| WholeCell (M. genitalium) | 2012 | one whole bacterium, 28 processes | MATLAB simulation | MIT | last pushed 2015-10-06 | [Karr et al. 2012](https://www.cell.com/fulltext/S0092-8674(12)00776-3) |
| wcEcoli / vEcoli | 2020 / 2023 | whole *E. coli*, modular | Python; ParCa + processes | NOASSERTION / MIT | vEcoli pushed 2026-12-09 | [vEcoli](https://github.com/CovertLab/vEcoli) |
| Vivarium | 2022 | composition of heterogeneous models | engine over Python processes | Apache-2.0 | vivarium-core pushed 2026-10-11 | [Agmon et al. 2022](https://doi.org/10.1093/bioinformatics/btac049) |
| BioPAX Level 3 | 2010 | pathway assertions, no dynamics | OWL; query, convert | CC-BY-2.0 | spec unchanged since 2010 | [biopax.org](http://www.biopax.org/) |
| Reactome | 2005 | curated human reactions (16,614) | SBML/BioPAX/SBGN export | CC-BY-4.0 | V99 on 2026-12-14 | [reactome.org](https://reactome.org/) |
| SBGN + SBGN-ML | 2009 | diagram semantics | rendering, conversion | NOASSERTION | libsbgn pushed 2024-10-08 | [sbgn.org](https://sbgn.github.io/) |
| COVID-19 Disease Map | 2021 | 42 curated diagrams, 1,836 interactions | SBML-qual via CaSQ, then Boolean sim | CC-BY-4.0 | project reporting through 2024 | [Ostaszewski et al. 2021](https://doi.org/10.15252/msb.202110387) |
| INDRA | 2017 | machine-read mechanism statements | assembles to PySB/BNGL/networks | BSD-2-Clause | 1.24.0 on 2025-07-30 | [Gyori et al. 2017](https://doi.org/10.15252/msb.20177651) |
| SED-ML | 2011 (L1V5, 2024-11-18) | the simulation experiment | executed by Tellurium, COPASI | spec open | L1V5 tag 2024-11-18 | [sed-ml.org](https://sed-ml.org/) |
| COMBINE archive (OMEX) | 2014 | the bundle: model + experiment + data | a ZIP with a manifest | CC-BY | spec stable; metadata v1.0 in 2020 | [Bergmann et al. 2014](https://doi.org/10.1186/s12859-014-0369-z) |
| mrgsolve | 2017 | PK/PD and QSP ODE models in R | C++ translation, ODE solve | GPL-2.0 | 2.1.0 on 2026-11-17 | [mrgsolve](https://github.com/metrumresearchgroup/mrgsolve) |
| nlmixr2 | 2021 | population PK/PD, mixed effects | compiled ODE + estimation | GPL-3.0 | v7.0.1 on 2026-08-05 | [nlmixr2](https://github.com/nlmixr2/nlmixr2) |
| NONMEM | 1980 | population PK/PD control streams | Fortran, commercial | proprietary (ICON) | commercial releases | [nonmem.iconplc.com](https://www.iconplc.com/solutions/technologies/nonmem) |
| PDB / mmCIF | 1971 / 1997 | atomic coordinates | nothing; read by everything | CC0 (PDB data) | weekly releases | [wwPDB](https://www.wwpdb.org/) |
| RosettaScripts | 2011 | protein-design protocols in XML | Rosetta executables | free for academics | rosetta pushed 2026-12-04 | [RosettaScripts](https://docs.rosettacommons.org/docs/latest/scripting_documentation/RosettaScripts/RosettaScripts) |
| RFdiffusion | 2023 | backbone generation, not a language | PyTorch inference | NOASSERTION (BSD-style + terms) | v1.1.0 in 2023-04; pushed 2026-10-28 | [RFdiffusion](https://github.com/RosettaCommons/RFdiffusion) |

Unverified: I could not open a live GenoCAD service (`genocad.org` and `genocad.com` both
returned no content on 2026-12-10), so that row records those two fetches, not a statement
from its authors.

## Sequence formats are formats, not languages

FASTA, GenBank, GFF3, FASTQ, SAM/BAM and VCF carry almost all of biology's primary data, and
none is a language in the sense this project cares about. They have no semantics beyond "here
are records": nothing in a FASTA file says what the sequence does, nothing in a GFF3 line can
be checked beyond the interval arithmetic of its own coordinates, and nothing in a VCF
asserts a consequence. The one piece of formal structure is borrowed — GFF3's `type` column
must be a Sequence Ontology term, the only place a parser can call a record *wrong* rather
than *malformed*. FASTA has no specification document at all, only conventions inherited from
the 1988 FASTP/FASTA programs
([Pearson & Lipman 1988](https://doi.org/10.1073/pnas.85.8.2444)). These formats won on
ubiquity because they promise nothing, and promising nothing is why none can tell you a model
is inconsistent. Totum's bet is the opposite, and only worth making if the checks are
real.

## SBML, and why readable text beat XML

SBML is the centre of the field. Level 3 Version 2 Core Release 2 dates from 2019-03-29 and
is small: compartments, species, reactions with kinetic laws, rules, events, units
([spec](https://sbml.org/documents/specifications/level-3/version-2/)). Everything else
arrived as *packages*, each with its own mathematics and its own status: `fbc` for
constraint-based models, `qual` for logical networks, `multi` for structured species,
`spatial`, `comp` for model composition, `distrib`, `layout`, `render`, `groups` — released;
`arrays` and `dyn` still drafts; extended `math` never started
([package table](https://sbml.org/documents/specifications/level-3/packages/)). That list is
the honest shape of the problem: one language could not hold the semantics of a Boolean
network and a stoichiometric linear program at once, so it did not try. What SBML got right:
a tiny core, versioned packages that declare themselves so a tool can refuse a model it
cannot interpret, mandatory units, annotation to resolvable identifiers. What it got wrong:
humans cannot write it. That gap produced Antimony, the same model as text:

```text
# Simple UniUni reaction with first-order mass-action kinetics
model example1
  S1 -> S2; k1*S1
  S1 = 10
  S2 = 0
  k1 = 0.1
end
```

(from the [Antimony reference](https://tellurium.readthedocs.io/en/latest/antimony.html),
whose release notes make the strongest round-tripping claim in this review: the whole SBML
Test Suite, except deprecated `fast` reactions, converts to Antimony and back without loss
of information, verified by comparing simulations.) A readable surface syntax with a checked
mapping to a verbose interchange format is a solved problem, and the check is a simulation
comparison, not schema validation. Where it stopped: Antimony is a *notation* for an SBML
model, with no theorems, no declared range of validity, and no way to say a rate law is an
approximation. Its semantics are "whatever libRoadRunner integrates".

## Rules over species: BioNetGen and PySB

The combinatorial explosion in signalling — a protein with five phosphorylation sites has 32
states, a complex of three such proteins thousands — killed species-by-species modelling.
BNGL and PySB answer it with rules over *patterns*, generating the network or avoiding
generating it. PySB puts this in Python, close in spirit to a Totum program:

```python
from pysb import *

Model()
Monomer("Raf", ["s", "k"], {"s": ["u", "p"]})
Monomer("MEK", ["s218", "s222", "k"], {"s218": ["u", "p"], "s222": ["u", "p"]})
```

(from the [PySB tutorial](https://pysb.readthedocs.io/en/stable/tutorial.html)). What PySB
got right: a model is a Python file, components self-register under their own names so the
file reads as a declaration rather than a script, and the same model exports to BNGL, Kappa,
SBML and an ODE system. One source, many back ends, no hand-written XML. What it got wrong,
by Totum's standards: self-export assigns names the user never wrote, the trick Totum
avoids by making every element a variable; and a `Monomer` has *sites*, not atoms, so PySB
abandons mass balance. You cannot ask a PySB model whether its rules conserve atoms, because
its species are not made of anything.

## Constraint-based metabolism: what flux balance can and cannot conclude

COBRApy over SBML-FBC is the most used quantitative-biology stack there is, and the clearest
case of a formalism whose soundness is well understood. A genome-scale model is a
stoichiometric matrix plus flux bounds plus a gene-protein-reaction mapping; FBA maximises an
objective over the resulting polytope by linear programming.

It can conclude: that a flux distribution is impossible given the stoichiometry; that a
knockout removes every route to biomass; the maximum theoretical yield of a product; an ATP
yield per substrate, which Recon3D used as a quality-control test
([Brunk et al. 2018](https://doi.org/10.1038/nbt.4072)).

It cannot conclude: anything about metabolite concentrations, anything about time, anything
about regulation, and nothing at all unless the modeller's choice of objective happens to
match what the cell does ([O'Brien, Monk & Palsson
2015](https://www.cell.com/cell/fulltext/S0092-8674(15)00568-1)). The optimality assumption is doubly
suspect for knockouts, which were never under selection for the wild-type objective
([FlowGAT, 2024](https://www.nature.com/articles/s41540-024-00348-2)). Different
solvers return different flux vectors with the same objective value, because the optimum is
usually a face and not a vertex ([Angione 2019](https://doi.org/10.1155/2019/8304260)).

The scale is real: Recon3D has 13,543 reactions over 4,140 metabolites and 3,288 open reading
frames, about 17% of functionally annotated human genes; its flux-consistent model keeps
10,600 of those reactions. Human-GEM v2.1.1 lists 12,748 reactions, 8,374 metabolites and
2,870 genes, and its 2026 reconstruction paper used large language models to assemble
candidate reactions ([Luo et al. 2026](https://doi.org/10.1073/pnas.2516511123); abstract
only — I did not open the full text). So: a complete-looking stoichiometric description of
human metabolism exists and is maintained. It still cannot tell you a concentration.

## Whole-cell models: the honest ones

Karr's 2012 *M. genitalium* model is the field's landmark: 28 sub-models over 525 genes,
integrated by letting each process run on a shared state for one second at a time. The
reported validation is specific and mixed — metabolite concentrations within an order of
magnitude for 70% of a high-throughput data set, burst-like protein synthesis, 79% accuracy
on known gene essentiality, and two-thirds of twelve measured knockout growth rates
([Karr et al. 2012](https://www.cell.com/fulltext/S0092-8674(12)00776-3)).

The 2013 follow-up is more useful than the original, because it reports a null test: across
86 viable single-gene disruption strains, 84% of simulated growth rates were statistically
indistinguishable from experiment — but assuming every viable strain grows exactly like wild
type would have scored 94%
([Sanghvi et al. 2013](https://www.nature.com/articles/nmeth.2724)). The model's value lay in
the five strains where it failed qualitatively and the three where reconciling it required
new `kcat` values, later measured and found to differ by one to four orders of magnitude from
the values used to train it. A hypothesis generator, not a predictor — said by its authors.

The *E. coli* line (wcEcoli, now vEcoli on Vivarium) is active: an operon-structure expansion
in 2024 that corrected RNA-seq counts the model was parameterised from
([Sun et al. 2024](https://www.sciencedirect.com/science/article/pii/S2405471224000346)), and a 2025 machine-learning
surrogate that cut a genome-reduction search from an estimated 36 years of desktop compute to
about 2.5 years. Its authors note that a direct comparison with experiment "is not possible
because the WCM only includes the functionality of a fraction of *E. coli*'s MG1655 genome",
and that single-gene knockout accuracy has never been extended to multi-gene knockouts
([Gherman et al. 2025](https://www.cell.com/cell-systems/fulltext/S2405-4712(25)00225-X)).
vEcoli also publishes every known reason its results differ from wcEcoli's, down to NumPy
float layout ([diffs](https://covertlab.github.io/vEcoli/diffs.html)) — the kind of honesty
Totum should imitate.

Vivarium is the interesting formalism here rather than any one model: not a modelling
language but a composition semantics. Processes expose update functions, stores hold state,
and a bigraph topology wires ports to stores so heterogeneous simulators run at their own
timescales ([Agmon et al. 2022](https://doi.org/10.1093/bioinformatics/btac049)). Its paper
states its limits better than a critic would — there is no mechanism for model uncertainty,
and "good models can be combined with bad models, timescales can be mishandled". Composition
without a contract is the failure mode.

## Design languages: grammars, rules, and one real compiler

GenoCAD formalised construct design as a context-free grammar: `CAS -> PRO CIS TER` (an
expression cassette is a promoter, a cistron and a terminator), `CIS -> RBS GEN`
([Czar, Cai & Peccoud 2009](https://doi.org/10.1093/nar/gkp361)). Parts are terminals,
functional categories are non-terminals, and parsing an existing sequence *verifies* it
against the grammar. This is the closest thing in biology to a type system, and the papers are
candid that it was never experimentally validated at scale — the 2009 paper calls GenoCAD "in
beta test until extensive characterization of GenoCAD-designed systems has been described in
peer-reviewed publications".

Eugene added rules and constraints over parts; SBOL 3 provides the data model, with
`Component`, `Feature`, `Interaction` and `Constraint`, every type drawn from SBO or the
Sequence Ontology:

```python
>>> cas9 = sbol3.Component('Cas9', sbol3.SBO_PROTEIN)
>>> target_promoter = sbol3.Component('target_promoter', sbol3.SBO_DNA,
...                                   roles=[sbol3.SO_PROMOTER])
```

(from [pySBOL3 getting started](https://pysbol3.readthedocs.io/en/stable/getting_started.html)).
SBOL 3.1.0 (2022-10-26) is notable for two things: it ships a *complete set of validation
rules*, so "valid SBOL 3" is a decidable property, and it exists because SBOL 2 was too
complicated — the spec's own change list is a record of merging and simplifying classes
([SBOL 3.1.0](https://doi.org/10.1515/jib-2022-0058)).

Cello is the one that worked. Verilog in, DNA out, with a user constraint file naming the
organism and the gate library. 60 circuits built as designed with no tuning; 45 correct in
every output state; 92% of 412 output states as predicted
([Nielsen et al. 2016](https://doi.org/10.1126/science.aac7341)). The reason it worked is a
language-design reason: the gates were physically insulated with strong terminators,
ribozymes and spacers until they behaved the same in any context, so composition became
sound. Note a citation hazard here: a *Nature Reviews Genetics* research highlight on the
same paper reports "52 circuits ... 37 functioned as predicted"
([Cloney 2016](https://www.nature.com/articles/nrg.2016.50)), which contradicts the paper's own
abstract. I use the Science abstract's numbers.

## Knowledge bases as formal languages

BioPAX Level 3 (July 2010) is an OWL ontology for pathway *assertions*: entities, states,
controls, conversions. It deliberately excludes dynamics, saying so in its own
documentation, and it admits it does not fully respect OWL semantics because it assumes a
closed world ([BioPAX L3
documentation](http://www.biopax.org/release/biopax-level3-documentation.pdf)). The spec has
not changed since 2010, and Reactome dropped BioPAX Level 2 export at V94. Reactome itself is
very much alive: Release 99 (2026-12-14) has 2,902 human pathways, 16,614 reactions and
44,026 literature references, with SBML, BioPAX and SBGN export
([reactome.org](https://release.reactome.org/)).

Disease Maps are the field's answer to "work backwards from a disease to its mechanism". The
COVID-19 Disease Map gathered 42 curated diagrams, 1,836 interactions among 5,499 elements
from 617 publications, in SBML, SBGN-ML and GPML, then converted them to SBML-qual with CaSQ
so they could be simulated as Boolean networks
([Ostaszewski et al. 2021](https://doi.org/10.15252/msb.202110387)). The pipeline is the
contribution: a drawing with ontology-grounded nodes becomes an executable model by a
documented translation. INDRA attacks the same bottleneck from the other side, reading
mechanisms out of papers into Statements and assembling those into PySB or network models
([Gyori et al. 2017](https://doi.org/10.15252/msb.20177651)). Its 2023 paper is the valuable
one because it measures its own error: across a curated corpus of 1,800 Statements with 6,022
mentions, about 73% were correct, and statements supported by many sentences could still be
wrong through systematic reader errors
([Bachman, Gyori & Sorger 2023](https://doi.org/10.15252/msb.202211325)). INDRA's design
conclusion is the right one: separate curation from assembly, and attach provenance and a
belief score to every assertion rather than pretending extracted knowledge is knowledge.
Both are discussed further in [`disease-mechanism.md`](disease-mechanism.md).

## Physiology, pharmacology, structure: brief

- **CellML and the Physiome project** describe components and equations with units in any
  domain, and were the first standard to insist that every variable carry units. libcellml is
  maintained (v0.7.2, 2026-10-20) but the flagship desktop solver OpenCOR was archived on
  GitHub on 2025-07-29 — the tooling thins even where the standard does not.
- **NeuroML 2 with LEMS** is biology's best example of a language with *defined semantics*:
  models are built from ComponentTypes whose dynamics are written in LEMS, so one NeuroML
  file maps onto NEURON, Brian or jNeuroML. Schema NMLv2.3.1 dates from 2024-08-20.
- **PK/PD** is where mechanistic modelling actually drives decisions. NONMEM (1980,
  proprietary) defined the control-stream style; nlmixr2 and mrgsolve reimplement it openly
  in R with compiled ODE back ends, both released within the last four months. QSP reached
  367 FDA submissions by December 2023, 65% supporting Phase I and II
  ([Bai et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11646928/)). Even there the
  field is explicit: QSP outputs "have rarely been considered as primary evidence of
  effectiveness", and there is no defined regulatory path for high-risk use
  ([Wang et al. 2026](https://doi.org/10.70534/qm-2026-0012)).
- **Structure.** PDB and mmCIF are coordinate formats; RosettaScripts is an XML protocol
  language for design moves; AlphaFold's output is data, not a model of anything. The 2024–25
  assessments agree: AlphaFold2 predicts one static structure, misses alternative
  conformations and side minima of the free-energy surface, and its own authors note it "has
  not been trained or validated for predicting the effect of mutations"
  ([Agarwal & McShan 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11956457/);
  [Riccabona et al. 2024](https://www.cell.com/structure/fulltext/S0969-2126(24)00370-8)).
  Totum should treat a predicted structure as a quantity whose error it cannot bound,
  which under ADR 0004 means not treating it as a quantity at all.

## What Totum should take

Each item is a proposal, not an existing feature.

1. **Add a biochemistry layer, not a biology module.** The smallest real step is
   `src/lib/biochemistry/` built on the existing `kinetics`, `thermodynamics`,
   `equilibrium` and `acids` programs: stoichiometry of the central pathways, ATP and
   reducing-equivalent accounting, and Michaelis-Menten kinetics with measured constants.
   Full design, rows and test numbers in
   [`biochemistry-layer.md`](biochemistry-layer.md). This conflicts directly with
   [ADR 0003](../../adr/0003-describe-the-physical-world.md), which says "Biology, geology,
   and weather stay out" and that biology "needs maps of its own". A new ADR has to settle
   that, not a quietly added folder. My reading: biochemistry is chemistry with biological
   stoichiometry and belongs in the existing map; cells, organisms and disease do not.
2. **Copy SBML's package discipline, not its syntax.** Each layer of life needs its own
   mathematics, and the world map already has the right shape for that. What is missing is
   that a program cannot declare which *kind* of claim it makes. Proposal: a program may
   declare `commits("stoichiometry")` or `commits("rates")`, and a program that `use`s it
   fails if it needs more than the dependency promises. This is SBML's "if an application
   detects a package it does not support, it may refuse the model", made into a compile-time
   error instead of a suggestion.
3. **Make every biological number carry its source, and refuse the ones that do not.**
   `measured(text, source)` is the most important feature Totum already has for this
   domain, given that 49% of published models cannot be reproduced, most often for missing
   parameters or initial conditions
   ([Tiwari et al. 2021](https://doi.org/10.15252/msb.20209982)). Extend it: a biochemical
   rate constant should require the organism, the temperature and the pH alongside the
   citation, because an unlabelled `kcat` is not a number. Proposal:
   `measured("79 /s", "Bar-Even 2011", organism="median", temperature=quantity("298.15 K"))`.
4. **Keep the ban on floats, and extend the error bounds to parameter provenance.** The
   field's real error is not rounding, it is a `kcat` borrowed from a different organism.
   Totum's bounds machinery can express that honestly — a borrowed constant gets an
   order-of-magnitude bound, which will make most derived comparisons *error out* rather than
   return a confident wrong answer. That is the correct behaviour, and the literature's
   tenfold-average-error finding is the justification
   ([Davidi & Milo 2017](https://weizmann.elsevierpure.com/ws/files/111308597/rm_COBIOT_LessonsonEnzymeKinetics_AM2017.pdf)).
5. **Do not add a `genome` or `organism` type.** Nothing in this literature supports
   computing a phenotype from a sequence. Both the "what nobody knows" and "what cannot be
   computed" sections of the world map should say so explicitly; draft wording is in
   [`biochemistry-layer.md`](biochemistry-layer.md).
6. **Take Antimony's round-trip test as the standard for any exporter.** If Totum ever
   exports to SBML, the test is not schema validity: it is that simulating the exported model
   reproduces the Totum result. Antimony proved that is achievable across an entire test
   suite.
7. **Take Cello's insulation lesson as a language rule.** Composition is sound only when the
   pieces are context-independent. Totum's equivalent is that a law's `when=` range must
   be computable, and `use` must refuse a program used outside its range. That rule already
   exists for laws; it should extend to whole programs.
8. **Do not copy PySB's self-export, SBOL's URI identity model, or BioPAX's OWL.** Self-export
   assigns names the programmer never wrote. Globally unique IRIs solve a federation problem
   Totum does not have. And BioPAX is a cautionary tale: a formalism that cannot be run
   stopped changing in 2010.
9. **Do not build a Disease Map, but take its translation idea.** The valuable part is CaSQ:
   one documented, checkable translation from an annotated description to an executable
   model. Totum's analogue already exists — the `@theorem` linking a layer to its deeper
   theory, which the world map requires of every approximate theory.

## Open questions

- **Is "organism" a level of theory at all?** Every row of the world map has a range and a
  deeper theory. Nothing in this literature gives a *range* for a whole-cell model: Karr's
  model is not valid "below 1 atm", it is valid for the processes somebody wrote down.
- **What is the right semantics for composition?** Vivarium's bigraph is the most serious
  attempt, and its authors say it cannot prevent a bad composition; SBML `comp` flattens.
  Nobody has a composition rule that *fails* when two sub-models disagree about one quantity.
- **Can a conserved-quantity check survive structured species?** `conserved` works because
  species are made of atoms. The moment species have sites and states, every rule-based
  language drops mass balance. Whether both can be kept is, as far as I found, unanswered.
- **Is there a usable formal object between stoichiometry and rates?** Thermodynamic
  feasibility is the candidate — eQuilibrator gives Gibbs energies with covariance at genome
  scale ([Beber et al. 2022](https://doi.org/10.1093/nar/gkab1106)) — but nobody has made
  "this pathway is thermodynamically infeasible" a type error.
- **How should a language hold an assertion it does not believe?** INDRA attaches a belief
  score; Totum has no notion of a claim that is probably true, and whether that belongs in
  a language built on exact computation is a real design question.

## Sources

Read on 2026-12-10. Abstract-only reads are flagged inline. Links are the copies I opened,
so some are PMC or publisher pages rather than DOIs.

- Pearson & Lipman (1988), FASTA. https://doi.org/10.1073/pnas.85.8.2444
- hts-specs. https://github.com/samtools/hts-specs · GFF3:
  https://github.com/The-Sequence-Ontology/Specifications
- SBML L3V2 Core Release 2 (2019-03-29).
  https://sbml.org/documents/specifications/level-3/version-2/ · packages:
  https://sbml.org/documents/specifications/level-3/packages/
- Antimony reference. https://tellurium.readthedocs.io/en/latest/antimony.html
- PySB tutorial. https://pysb.readthedocs.io/en/stable/tutorial.html
- pySBOL3 getting started. https://pysbol3.readthedocs.io/en/stable/getting_started.html
- O'Brien, Monk & Palsson (2015), genome-scale models.
  https://www.cell.com/cell/fulltext/S0092-8674(15)00568-1
- Angione (2019), metabolic modelling, https://doi.org/10.1155/2019/8304260 · FlowGAT
  (2024), FBA optimality for knockouts, https://www.nature.com/articles/s41540-024-00348-2
- Brunk et al. (2018), Recon3D. https://doi.org/10.1038/nbt.4072
- Human-GEM. https://github.com/SysBioChalmers/Human-GEM · Luo et al. (2026), *PNAS*
  123:e2516511123, https://doi.org/10.1073/pnas.2516511123 (abstract only)
- Karr et al. (2012), whole-cell model.
  https://www.cell.com/fulltext/S0092-8674(12)00776-3
- Sanghvi et al. (2013), accelerated discovery. https://www.nature.com/articles/nmeth.2724
- Sun et al. (2024), operon structures in a whole-cell model.
  https://www.sciencedirect.com/science/article/pii/S2405471224000346
- Gherman et al. (2025), reduced *E. coli* genomes.
  https://www.cell.com/cell-systems/fulltext/S2405-4712(25)00225-X
- vEcoli differences from wcEcoli. https://covertlab.github.io/vEcoli/diffs.html
- Agmon et al. (2022), Vivarium. https://doi.org/10.1093/bioinformatics/btac049
- Cai et al. (2007), context-free grammars for constructs.
  https://doi.org/10.1093/bioinformatics/btm446 · Czar, Cai & Peccoud (2009), GenoCAD,
  https://doi.org/10.1093/nar/gkp361
- Nielsen et al. (2016), Cello. https://doi.org/10.1126/science.aac7341 · Jones et al.
  (2022), Cello 2.0, https://www.nature.com/articles/s41596-021-00675-2 · Cloney (2016),
  highlight with conflicting counts, https://www.nature.com/articles/nrg.2016.50
- Buecherl et al. (2023), SBOL 3.1.0. https://doi.org/10.1515/jib-2022-0058 ·
  https://sbolstandard.org/datamodel-specification/
- BioPAX Level 3. http://www.biopax.org/release/biopax-level3-documentation.pdf
- Reactome Release 99. https://release.reactome.org/ · V98 statistics:
  https://reactome.org/about/news/299-version-98-released
- Ostaszewski et al. (2021), COVID-19 Disease Map. https://doi.org/10.15252/msb.202110387
- Gyori et al. (2017), INDRA. https://doi.org/10.15252/msb.20177651 · Bachman, Gyori &
  Sorger (2023), https://doi.org/10.15252/msb.202211325
- Tiwari et al. (2021), reproducibility. https://doi.org/10.15252/msb.20209982
- Le Novère et al. (2005), MIRIAM. https://doi.org/10.1038/nbt1156 · Bergmann et al. (2014),
  COMBINE archive, https://doi.org/10.1186/s12859-014-0369-z
- Bai et al. (2024), QSP submissions to the FDA.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11646928/ · Wang et al. (2026),
  https://doi.org/10.70534/qm-2026-0012
- Davidi & Milo (2017), enzyme kinetics from proteomics.
  https://weizmann.elsevierpure.com/ws/files/111308597/rm_COBIOT_LessonsonEnzymeKinetics_AM2017.pdf
  · Davidi et al. (2016), https://pmc.ncbi.nlm.nih.gov/articles/PMC4812741/
- Nilsson, Nielsen & Palsson (2017), the kinetome.
  https://doi.org/10.1016/j.cels.2017.11.013
- Bar-Even et al. (2011), the moderately efficient enzyme. https://doi.org/10.1021/bi2002289
- Beber et al. (2022), eQuilibrator 3.0. https://doi.org/10.1093/nar/gkab1106
- Agarwal & McShan (2024), AlphaFold2 pitfalls.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC11956457/ · Riccabona et al. (2024),
  https://www.cell.com/structure/fulltext/S0969-2126(24)00370-8
- Li et al. (2026), variants of uncertain significance.
  https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/200dc514-36da-46e6-ab36-ba201421d52e/content
  · Sinnott-Armstrong et al. (2024), https://doi.org/10.7554/elife.88231
