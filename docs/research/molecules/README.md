# Languages for describing molecules and reactions

This review covers notations, file formats and formalisms that describe molecules and reactions
as structures. That means line notations (WLN, SMILES, InChI, SELFIES and their relatives),
macromolecule notations, file formats, graph-rewriting models of reactions, typed functional
representations, and the toolkits whose behaviour has become the real standard. It ends with
what Totum should take from them. Companion files:
[where-graphs-break.md](where-graphs-break.md) covers each place where "a molecule is a graph"
stops being true, and what that costs. [design-proposal.md](design-proposal.md) is a concrete
path from today's ordered atom list to molecules as graphs, with the algorithms and their cost.
[other-notations.md](other-notations.md) covers polymers, names, old notations and file formats.

## Summary

- **Every successful notation is a serialization of one model: the valence graph.** Atoms are
  vertices with an element, charge, isotope and hydrogen count. Bonds are edges with an
  integer order. Stereo is a parity attached to a neighbour ordering. SMILES, InChI, molfiles,
  SELFIES and HELM monomers all share it. OpenSMILES says so plainly and lists what does not fit:
  delocalised, bond-centred and hydrogen bonds ([OpenSMILES §1.4][osmi]).
- **Equality is the hard part, not syntax.** To decide that two drawings are the same substance
  you need canonical labelling, a choice of aromaticity model, tautomer and resonance rules,
  and stereo perception. Thirty-five years on, the leading implementations still get it
  wrong. RDKit keeps a "mega issue" of SMILES whose canonical form changes when re-read
  ([rdkit#8775][rd8775]), and has open bugs from November 2026 ([#9907][rd9907],
  [#9797][rd9797]). InChI has an open bug where canonicalization fails for 793 of 1000 random
  atom orders of one PubChem compound ([InChI#322][in322]).
- **InChI is the only open, specified answer to "are these the same substance?"** It says
  what it ignores: bond orders, mobile hydrogens, bonds to metals ([Heller 2015][heller]).
  But it is about 8.4 MB of C ([GitHub language stats][inchigh]), it does not round-trip
  structures exactly, and it saw only about half of the tautomer cases in a 400-million
  structure study ([Dhaked 2020][dhaked]). A metal-aware release appeared as a beta on 3
  December 2026 ([InChI releases][inchirel]).
- **Strings are a poor core representation, typed graphs a good one, and neither solves
  equality.** SELFIES makes every string decode to *some* molecule, but it does so by quietly
  changing molecules that break its valence table ([SELFIES README][selfiesgh]). MolADT puts
  molecules into Haskell algebraic data types with Dietz-style multicentre bonding systems
  ([Goldstein and March 2025-26][moladt]). Its own equality still treats a relabelled molecule
  as different ([MolADT docs][moladteq]).
- **Reactions are best modelled as graph rewriting with atom maps.** SMIRKS, the
  Dugundji-Ugi BE-matrix equation `B + R = E`, condensed graphs of reaction and MØD's
  double-pushout rules are one idea at different levels of formality. MØD's rules come from
  category theory and can be composed ([Andersen 2016][mod]).
- **For Totum:** make a species a labelled graph whose equality is isomorphism. Hydrogens,
  charge and stereo are on the atoms. Bond orders are exact integers, with an optional
  multicentre layer. Geometry is optional and exact. Decide equality by search that returns a
  checkable witness, rather than by trusting a canonical string. Read and write SMILES in pure
  Python, write it Kekulé to avoid aromaticity models, and read InChI's connection layers. Do
  not try to generate standard InChI without the official library. Details are in
  [design-proposal.md](design-proposal.md).

## Comparison

"Maintained" gives the last release or push found with `gh api` on 2026-12-10, unless a link
says otherwise.

| Name | Year | Describes | How it runs | License | Maintained (evidence) | Link |
| --- | --- | --- | --- | --- | --- | --- |
| WLN | 1949-54 | organic molecules | parsed by readers; no canonical writer today | spec in books; parser MIT | parser last push 2025-12-31 | [Blakey 2024][wln] |
| SLN | 1997 | molecules, queries, reactions, Markush | Tripos/Certara software | proprietary | not verified | [Ash 1997][sln] |
| SMILES | 1988 | molecular graphs, stereo | every toolkit parses it | Daylight spec free to read | Daylight theory manual online | [Weininger 1988][smiles] |
| OpenSMILES | 2007 | SMILES grammar and semantics | spec only | GNU FDL | repo push 2026-05-05 | [spec][osmi] |
| IUPAC SMILES+ | 2019- | stricter SMILES | spec draft | GNU FDL | draft v0.1 (2023), repo push 2023-12-12 | [repo][smilesplus] |
| SMARTS | ~1990s | substructure patterns | toolkits | Daylight spec | in RDKit, CDK, Open Babel | [Daylight][smirks] |
| SMIRKS | ~1990s | reaction transforms | toolkits | Daylight spec | as above | [Daylight][smirks] |
| InChI | 2000- | canonical identifier, layered | C library and CLI | MIT | v1.07.5 2026-02-17; beta 2026-12-03 | [GitHub][inchigh] |
| RInChI | 2018 | reaction identifier | C++ on top of InChI | see repo | repo push 2026-02-09 | [Grethe 2018][rinchi] |
| SELFIES | 2020 | robust ML strings | Python library | Apache-2.0 | v2.2.0 2025-01-15 | [GitHub][selfiesgh] |
| DeepSMILES | 2018 | ML-friendly SMILES | Python library | MIT | 1.0.1 2018-09; push 2021 | [GitHub][deepsmiles] |
| SAFE | 2024 | fragment-ordered SMILES | Python library | Apache-2.0 | 0.2.1 2026-09-03 | [Noutahi 2024][safe] |
| BigSMILES | 2019 | stochastic polymers | reference parsers | see repo | repo push 2020-12 | [Lin 2019][bigsmiles] |
| G-BigSMILES | 2023 | polymers with distributions | Python generator | see paper | paper 2024 | [Schneider 2024][gbig] |
| CurlySMILES | 2011 | annotated SMILES, surfaces, devices | reference tool | see paper | no activity found | [Drefahl 2011][curly] |
| HELM | 2008-12 | biopolymers from monomers | Java toolkit | MIT | toolkit push 2026-04-02; spec 2.04 | [Zhang 2012][helm] |
| IUPAC names (OPSIN) | 2011 | names as a grammar | Java parser | MIT | 2.10.0 2026-11-19 | [Lowe 2011][opsin] |
| Molfile/SDF (CTfile) | 1992 | connection tables, 2D/3D | every toolkit | BIOVIA spec | V2000/V3000 in daily use | [Dalby 1992][ctfile] |
| CML | 1999 | XML for chemistry | Java libraries | open | not checked | [Murray-Rust 1999][cml] |
| CDXML | 1990s | ChemDraw drawings | ChemDraw, RDKit reader | vendor spec | RDKit fixes in 2026 ([#9330][rd9330]) | - |
| PDBx/mmCIF | 1990s- | macromolecular structures | dictionary-driven text | open | sole PDB format from 2027-07-21 | [wwPDB][pdbid] |
| MMTF | 2016 | compressed PDB | libraries | open | retired by RCSB 2024-07-02 | [RCSB][mmtfend] |
| BinaryCIF | 2020 | compressed CIF, column-wise | Mol*, CIFTools | open | RCSB's preferred format since 2020 | [Sehnal 2020][bcif] |
| CIF | 1991 | crystals: cell, symmetry, sites | dictionary-driven text | open | IUCr standard | [Hall 1991][cif] |
| QCSchema | 2017- | quantum chemistry inputs/outputs | JSON; QCElemental | BSD-3 | QCElemental 0.51.4 2026-10-21 | [docs][qcs] |
| BE-matrix | 1973 | constitution, reactions as matrices | EROS, IGOR (historic) | papers | historic | [Dugundji 1973][du] |
| CGR | 2005-11 | reaction as one graph | CGRtools, chython | LGPL-3.0 | chython 3.8 2026-11-13 | [Nugmanov 2019][cgrtools] |
| MØD | 2016 | DPO graph rewriting, networks | C++ with Python | GPL-3.0 | v1.0.0 2025-05-14 | [Andersen 2016][mod] |
| Dietz model | 1995 | multicentre bonding systems | paper only | - | - | [Dietz 1995][dietz] |
| MolADT | 2025-26 | typed molecules (ADTs) | Haskell, Python | MIT | push 2026-06 | [arXiv][moladt] |
| chemf | 2012 | immutable molecular graphs | Scala | GPL-3.0 | dormant | [Höck 2012][chemf] |
| TUCAN | 2022 | identifier for all elements | Python | GPL-3.0 | push 2026-10-20 | [Brammer 2022][tucan] |
| RDKit | 2006- | de facto semantics | C++/Python | BSD-3 | 2026.09.3 2026-11-26 | [GitHub][rdkit] |
| Open Babel | 2001- | format conversion | C++ | GPL-2.0 | 3.2.1 tag 2026-07-11 | [GitHub][obabel] |
| CDK | 2000- | Java toolkit | Java | LGPL-2.1 | 2.14.1 2026-11-10 | [GitHub][cdk] |

## The systems

### SMILES, OpenSMILES and IUPAC SMILES+

**Idea.** SMILES writes a depth-first walk of the molecular graph. Branches go in parentheses,
ring closures are digit pairs, and hydrogens are implied for the "organic subset" by a table
of normal valences ([Weininger 1988][smiles]). OpenSMILES is a community specification of the
grammar and semantics ([spec][osmi]). From [OpenSMILES §3.8.2][osmi], all three strings below
are the same stereocentre:

```text
N[C@](Br)(O)C      Br[C@](O)(N)C      C[C@@](Br)(O)N
```

**What it got right.** It is compact and easy to type, and every toolkit reads it. It
separates syntax from semantics. Its stereo model is a parity over the written neighbour
order, with `@` for anticlockwise. That model is small, local and exact, and it extends to
square planar, trigonal bipyramidal and octahedral centres (`@SP1`..`@OH30`, [§3.8][osmi]).

**Where it stopped.** Too much is left to "semantics" that implementations choose for
themselves:

- **Aromaticity.** OpenSMILES says its aromaticity is "not intended to imply anything about the
  physical or chemical properties" ([§3.5.1][osmi]), and its Hückel section has carried the note
  "under major revision" for years ([§3.5.3][osmi]).
- **Implicit hydrogens** depend on a valence table that toolkits extend differently.
- **No canonical form.** The 1989 canonicalization algorithm was published without its stereo
  part ([Weininger 1989][canon]; [Heller 2015][heller]), so every toolkit wrote its own.
  O'Boyle's Universal SMILES borrowed InChI's labels instead ([O'Boyle 2012][usmiles]).
- **What it cannot say.** It cannot express multicentre bonds, haptic bonds, atropisomers
  (except as CXSMILES extensions), conformations or helicity ([§3.8.1][osmi]).

The IUPAC SMILES+ task group is tightening the grammar. It drops ring number `0`, removes
`%nnn` and fixes the order of fields inside brackets. It is still a "work in progress draft",
v0.1 from 2023 ([repo][smilesplus]).

### SMARTS and SMIRKS

SMARTS is a pattern language over the same graph: an atom can be a set of conditions, such as
"aromatic nitrogen with one H". SMIRKS is a reaction transform. Mapped atoms must appear on
both sides, and bond expressions must be plain SMILES ([Daylight SMIRKS §5.2][smirks]). The
manual's own example converts between the two ways of drawing a nitro group:

```text
[*:1][N:2](=[O:3])=[O:4]>>[*:1][N+:2](=[O:3])[O-:4]
```

**Right:** a reaction is a list of atom and bond changes, and the atom map makes that list
explicit ([§5.1][smirks]). As the example shows, the same machinery normalises *notation*. The
manual states that "transforms need not represent real reactions".
**Stopped:** SMIRKS has no formal semantics beyond the manual. It also has no notion of
composing transforms, which MØD later supplied (below).

### InChI and RInChI

**Idea.** InChI is a layered identifier for a "core parent structure" ([Heller 2015][heller]).
Bonds lose their orders, mobile hydrogens are pooled over groups of atoms, bonds to metals
are broken, and the structure is neutralised. Stereo, isotopes and fixed hydrogens are added
back as optional layers. From [Heller 2015][heller]:

> All bonds are simple links (connections). That is, they have no "double", "triple" or other
> attributes.

**Right:** it states its chemical model. Canonical numbering and equality are its whole
purpose. Its granularity can be tuned: two tautomers share a Standard InChI if InChI
recognises the tautomerism. It is open source, under MIT since 1.07 ([InChI
releases][inchirel]).

**Stopped:**

- **It is lossy on purpose.** Structure to InChI to structure restored about 99.95% of 39
  million PubChem structures ([Heller 2015][heller]).
- **Tautomer coverage is partial.** Across 86 tautomer rules and over 400 million structures,
  even non-standard InChI covered only "between a quarter and one-half" of the cases
  ([Dhaked 2020][dhaked]).
- **Metals and stereo.** Metals were long handled by cutting their bonds. The 2026 beta adds a
  `MolecularInorganics` option and enhanced stereo groups, and switches to calendar versions
  ([CHANGELOG][inchicl]).
- **Open bugs.** These include achiral labels for chiral spiro compounds ([#40][in40]),
  different InChIs for two mesomeric drawings of [H2NO3]+ ([#95][in95]), different InChIs for
  two drawings of one sugar ([#135][in135]), and failure that depends on atom order
  ([#322][in322]).
- **Size.** It is a large C program (about 8.4 MB of C source per GitHub), so other languages
  bind to it rather than reimplement it.

RInChI layers reactants, products and agents as InChIs ([Grethe 2018][rinchi]), so it inherits
InChI's model and adds no atom maps.

### SELFIES, DeepSMILES, SAFE and other strings for machine learning

DeepSMILES writes a ring as one symbol for its size and closes branches with `)` as a pop:
`c1ccccc1` becomes `cccccc6` ([README][deepsmiles]). SELFIES is a grammar in which every
string decodes to a valid graph ([Krenn 2020][selfies]; [Krenn 2022][selfies2], abstract
read). SAFE reorders SMILES into fragments ([Noutahi 2024][safe], abstract read). Newer work
tokenises SMILES under a grammar rather than replacing it (TokenSMILES, Chemical Science
2025, search abstract only).

The SELFIES README shows the price of guaranteed validity. In its own example, orthoperiodic
acid comes back from the decoder as a different molecule:

```python
hypervalent_sf = sf.encoder("O=I(O)(O)(O)(O)O", strict=False)  # orthoperiodic acid
standard_derived_smi = sf.decoder(hypervalent_sf)
# OI (the default constraints for I allows for only 1 bond)
```

**Right:** a representation that sampling cannot make invalid suits generative models.
**Stopped:** robustness comes from truncating whatever breaks a valence table. That is the
opposite of Totum's "reject, do not guess". There is also contrary evidence on whether
validity helps at all: Skinnider argues invalid SMILES are *beneficial* to chemical language
models ([Skinnider 2024][skinnider], title and abstract only). None of these strings changes
the underlying graph model.

### Dietz bonding systems and MolADT

**Idea.** Dietz (1995) represents constitution as atoms plus **bonding systems**. A bonding
system is a number of shared electrons spread over a set of atom pairs. A normal bond is
`(2, {{i,j}})`, and benzene's π sextet is one system of 6 electrons over the six ring edges. Bond
orders and formal charges are derived, not stored. (We read Dietz only through the quotations
and definitions in [MolADT][moladt]. We could not open the 1995 paper itself.)

MolADT (Goldstein and March, arXiv 2025, v5 January 2026) puts this into Haskell types
([arXiv][moladt]). It has three layers: constitution, optional coordinates, and optional
orbital annotations. Listing 2 of the paper:

```haskell
data BondingSystem = BondingSystem
  { sharedElectrons :: NonNegative, memberEdges :: Set Edge } deriving (Eq, Show, Read)

data Molecule = Molecule
  { atoms :: Map AtomId Atom, localBonds :: Set Edge, systems :: [(SystemId, BondingSystem)] }
  deriving (Eq, Show, Read)
```

**Right:**

- **Multicentre bonds without new bond types.** Diborane's 3-centre 2-electron bridges and
  ferrocene's η⁵ rings are written as electron pools, while each Fe–C adjacency stays an
  explicit edge.
- **Layers.** Constitution, configuration and conformation are separate, so geometry is
  optional.
- **Validation.** Smart constructors and a validator turn validity into stated invariants.

**Stopped:**

- **Equality.** The derived `Eq` compares atom IDs. The Python port's `same_molecule`
  ignores incidental ordering but says outright that "atom IDs and system IDs still matter. If
  atom 1 and atom 2 are swapped throughout the whole molecule, that is a relabelled molecule"
  ([docs][moladteq]). So the typed representation has not solved the equality problem.
- **Floats and loose checks.** Atomic weights and coordinates are `Double`. The validator
  checks only structural invariants and a maximum valence. Aufbau, Hund and Pauli are
  "documented as invariants" but not enforced ([§3.3][moladt]).
- **Choices left open.** "The precise choice of bonding systems is not unique" for ferrocene
  ([§1.1.5][moladt]). The model can say *more*, but two authors can say the same thing
  differently.
- **Reactions.** Coefficients are `Double` and balance is not enforced (Listing 4).

Older typed toolkits went less far. chemf (Scala, 2012) used immutable labelled graphs with
`Option` for an unknown isotope ([Höck 2012][chemf]). Ouch (Haskell, 2010) and Radium (Haskell,
2017) are described only in the MolADT paper. We did not check them further.

### Reaction formalisms: BE-matrices, CGR and MØD

**BE-matrices (Dugundji and Ugi 1973).** A molecule set is a symmetric integer matrix. The
off-diagonal entry `b_ij` is the formal bond order and the diagonal entry `b_ii` holds the free
valence electrons. A reaction is a matrix `R` with `B + R = E`. Because valence electrons are
conserved, the entries of `R` sum to zero ([Ugi 1978][ugi78]). Programs such as EROS and IGOR
searched over `R` to propose reactions ([Ugi 1988][ugi88]).
**Right:** conservation of electrons is a one-line check on integers.
**Stopped:** there is one row per atom, so the size grows with the square of the system, and
the model cannot express delocalisation or stereo.

**Condensed graph of reaction (CGR).** A CGR overlays the atom-mapped reactants and products
as one graph with "dynamic bonds", such as `1>2` for a single bond becoming double or `0>1`
for a new bond ([CGRtools SI][cgrsi]; [Hoonakker 2011][cgr]). Standard graph methods then work
on reactions. It is implemented in pure Python by CGRtools and its successor chython
([Nugmanov 2019][cgrtools]).
**Stopped:** it needs a correct atom map, and automatic mapping makes errors ([Hoonakker
2011][cgr]).

**MØD.** Molecules are graphs and reactions are double-pushout rules `L <- K -> R`. Rules
apply to multisets of graphs, so they can generate whole reaction networks under a strategy
language ([Andersen 2016][mod]). Rules can be *composed*, which collapses a pathway into one
overall rule while keeping track of every atom ([Andersen 2018][modcomp]). The keto-enol rule,
abridged from Fig. 2 of [Andersen 2016][mod]:

```text
rule [
  left    [ edge [ source 1 target 4 label "-" ] edge [ source 1 target 2 label "-" ]
            edge [ source 2 target 3 label "=" ] node [ id 3 label "O" ] node [ id 4 label "H" ] ]
  context [ node [ id 1 label "C" ] node [ id 2 label "C" ] ]
  right   [ edge [ source 1 target 2 label "=" ] edge [ source 2 target 3 label "-" ]
            node [ id 3 label "O-" ] node [ id 4 label "H+" ] ]
]
```

**Right:** it has a formal semantics, rule composition, and atom traces through pathways.
**Stopped:** labels are strings, so stereo and charge are conventions inside labels, and
graphs may not have parallel edges or loops ([§2][mod]). It is GPL-3.0 C++ with a small user
base (43 stars on GitHub).

### Macromolecules, names, older notations and files

These matter less for Totum's core, so they are covered in
[other-notations.md](other-notations.md). In short:

- HELM and BigSMILES show that above about 100 atoms, practice moves from atoms to monomers
  with named attachment points, and from one molecule to a distribution.
- OPSIN shows that IUPAC names are a grammar, good for reading and poor for computing.
- WLN shows that a notation which is canonical only by hand-applied rules leaves broken data.
- MMTF was retired in 2024 and BinaryCIF survived because it kept the shared CIF schema. CIF
  has no bonds, and QCSchema keeps the recipe of a calculation apart from the structure.

### De facto semantics: RDKit, Open Babel, CDK, TUCAN

In practice "what does this SMILES mean" is answered by RDKit, Open Babel or CDK. They differ.
RDKit ships four aromaticity models (RDKit, simple, MDL, custom) and documents that "neither
experimental nor theoretical chemists can agree" on a definition ([RDKit Book][rdbook]). It
marks a bond as an atropisomer from wedges and coordinates and "makes no attempt to determine
if the bond is actually rotationally constrained" ([RDKit Book][rdbook]). Its issue tracker
shows what canonicalization costs. Kekulization depended on atom order ([#9122][rd9122]).
Canonical tautomers merged enantiomers ([#9518][rd9518]). Isomeric SMILES cycled between two
"canonical" forms ([#8089][rd8089]). [where-graphs-break.md](where-graphs-break.md) collects
these. TUCAN is the opposite design choice: it serialises only element, connectivity and
explicit hydrogens, with no bond orders, so that it works for any element ([TUCAN][tucangh];
[Brammer 2022][tucan]).

## What Totum should take

Syntax sketches in [design-proposal.md](design-proposal.md) are proposals, not features.

1. **Adopt the valence graph as the core, with explicit hydrogen counts and integer bond
   orders.** Every interchange format shares it ([OpenSMILES §1.4][osmi]; [Heller
   2015][heller]). Today's ordered atom list cannot tell `H*2+O` from `O+H*2` without
   declaring them different. A graph makes them equal by construction.
2. **Make equality isomorphism, checked by search with a witness.** Do not use string
   comparison of a home-made canonical form. Toolkit bugs show canonical writers going wrong
   in ways that are hard to see ([rdkit#8775][rd8775]; [InChI#322][in322]). An isomorphism found
   by search can be re-checked in linear time, in the spirit of "do not trust the solver". This
   needs no new ADR.
3. **Keep aromaticity out of the core.** Store Kekulé bond orders. Treat two Kekulé structures
   as equal when they differ only by alternating cycles. That is pure graph theory, with no
   Hückel table ([pysmiles][pysmiles] calls this "delocalization induced molecular
   equivalence"). Write SMILES in Kekulé form, which OpenSMILES says is always acceptable
   ([§3.5.2][osmi]).
4. **Offer several named equivalences instead of one overloaded `==`.** These are: same
   structure (graph, charges, stereo), same constitution (ignore stereo), same formula (what
   `conserved` checks today), and later same tautomer family. InChI's layers are the model
   ([Heller 2015][heller]).
5. **Store stereo as parity over a neighbour order, as SMILES does,** and derive it from
   coordinates with an exact sign test. Reject what is not modelled, such as atropisomers and
   helicity, rather than drop it.
6. **Leave room for Dietz bonding systems as an optional layer** for multicentre and haptic
   bonds ([MolADT][moladt]). Canonicalize them as extra vertices.
7. **Read SMILES and InChI connection layers in pure Python. Do not generate standard InChI
   without the official library.** It is about 8.4 MB of C, and its output is defined by that
   code.
8. **Model reactions as atom-mapped rewrites,** keeping stoichiometric reactions as today. The
   BE-matrix gives an exact electron-conservation theorem, CGR a graph to compute on, and MØD a
   semantics for composing rules.

**What not to copy:** SELFIES-style silent repair, which breaks "reject, do not guess";
implicit-hydrogen rules that vary by toolkit (use one stated table, or require explicit
hydrogens); a home-made aromaticity model; equality by unverified canonical strings;
floating-point coordinates and weights, as in MolADT and QCSchema; and letting a drawing decide
identity, as molfile stereo does ([#135][in135]).

**Conflicts with current rules:**

- [ADR 5](../../adr/0005-build-chemistry-from-variables.md) rejects text where chemistry is
  expected. Reading SMILES is text, so it needs an ADR that allows it at an I/O boundary.
- [`language.md`](../../specs/language.md) says `H * 2 + O` and `O + H * 2` differ. A graph
  model reverses that. `molecules.py` depends on atom order to tell ethanol from dimethyl
  ether, so it would move to bonds.
- Calling the official InChI library, even optionally, touches "no runtime dependencies"
  ([AGENTS.md](../../../AGENTS.md)): an ADR.

## Open questions

- **Which equality is the default `==`?** Strict structure, or modulo tautomers? The literature
  has no agreed tautomer rule set. InChI V2's handling of tautomers is still being designed
  ([Dhaked 2020][dhaked]).
- **How should resonance forms with moved charges compare?** Nitro written two ways, or the
  [H2NO3]+ case in [InChI#95][in95]. Kekulé equivalence does not cover them. Normalisation
  rules are conventions.
- **Is there a canonical way to choose Dietz bonding systems** for metals, or is a "bonding
  system" an observation-dependent model? MolADT itself says the choice is not unique.
- **How should stereo be defined where the CIP rules disagree with themselves?** Examples are
  pseudo-asymmetric centres and cages ([rdkit#9701][rd9701], [#9907][rd9907]). Only an
  isomorphism-based definition avoids CIP, but then R/S labels must be derived separately.
- **What identity do polymers, mixtures and crystals have?** For polymers it is ensembles. For
  crystals it is isometry classes, which Widdowson and Kurlin show cannot be decided from unit
  cells ([2024][pdd2]). Neither is a graph question.
- **Should Totum emit identifiers others trust** (canonical SMILES, InChI), or only check?

## Sources

Specifications and documentation: [OpenSMILES][osmi], [IUPAC SMILES+ draft][smilesplus],
[Daylight SMIRKS theory][smirks], [RDKit Book][rdbook], [QCSchema][qcs], [InChI
CHANGELOG][inchicl], [wwPDB extended IDs][pdbid], [RCSB MMTF to BCIF][mmtfend].

Papers (DOIs checked against Crossref unless noted):

- Weininger D. 1988, SMILES 1 [10.1021/ci00057a005][smiles]; 1989, SMILES 2
  [10.1021/ci00062a008][canon]
- O'Boyle N. 2012, Universal SMILES. [10.1186/1758-2946-4-22][usmiles]
- Schneider N., Sayle R., Landrum G. 2015, canonicalization. [10.1021/acs.jcim.5b00543][schn]
- Heller S. et al. 2015, InChI. [10.1186/s13321-015-0068-4][heller]
- Blanke G. et al. 2025, InChI and inorganics. [10.1039/d4fd00145a][blanke] (title only)
- Grethe G. et al. 2018, RInChI. [10.1186/s13321-018-0277-8][rinchi] (title only)
- Dhaked D. et al. 2020, tautomerism and InChI V2. [10.1021/acs.jcim.9b01080][dhaked]
- Krenn M. et al. 2020, SELFIES. [10.1088/2632-2153/aba947][selfies]. Krenn M. et al. 2022.
  [10.1016/j.patter.2022.100588][selfies2]
- O'Boyle N., Dalke A. 2018, DeepSMILES. [10.26434/chemrxiv.7097960.v1][dsdoi]
- Noutahi E. et al. 2024, SAFE. [10.1039/D4DD00019F][safe]
- Skinnider M. 2024, invalid SMILES. [10.1038/s42256-024-00821-x][skinnider]
- Papers on polymers, biopolymers, names, WLN, SLN and file formats are listed in
  [other-notations.md](other-notations.md#sources).
- Dugundji J., Ugi I. 1973. [10.1007/BFb0051317][du] (title only). Ugi I. et al. 1978.
  [10.1351/pac197850111303][ugi78]. Ugi I. et al. 1988. [10.1351/pac198860111573][ugi88]
- Hoonakker F. et al. 2011, CGR. [10.1142/s0218213011000140][cgr]. Nugmanov R. et al. 2019,
  CGRtools. [10.1021/acs.jcim.9b00102][cgrtools]
- Andersen J. et al. 2016, MØD. [10.1007/978-3-319-40530-8_5][mod]. Andersen J. et al. 2018,
  rule composition, MATCH 80:661 ([PDF][modcomp])
- Dietz A. 1995. [10.1021/ci00027a001][dietz] (not opened; read through MolADT)
- Goldstein O., March S. 2025-26, MolADT. [arXiv:2501.13633][moladt]
- Höck S., Riedl R. 2012, chemf. [10.1186/1758-2946-4-38][chemf]
- Brammer J. et al. 2022, TUCAN. [10.1186/s13321-022-00640-5][tucan]
- Widdowson D., Kurlin V. 2024, crystal duplicates. [10.1107/s2053273324096669][pdd2]

Repositories: [RDKit][rdkit], [Open Babel][obabel], [CDK][cdk], [InChI][inchigh],
[SELFIES][selfiesgh], [DeepSMILES][deepsmiles], [pysmiles][pysmiles], [partialsmiles][partial],
[MØD][modgh], [chython][chython], [MolADT-Bayes-Python][moladtpy], [TUCAN][tucangh],
[HELMNotationParser][helmparser].

[osmi]: http://opensmiles.org/opensmiles.html
[smilesplus]: https://github.com/IUPAC/IUPAC_SMILES_plus
[smirks]: https://www.daylight.com/dayhtml/doc/theory/theory.smirks.html
[smiles]: https://doi.org/10.1021/ci00057a005
[canon]: https://doi.org/10.1021/ci00062a008
[usmiles]: https://doi.org/10.1186/1758-2946-4-22
[schn]: https://doi.org/10.1021/acs.jcim.5b00543
[heller]: https://doi.org/10.1186/s13321-015-0068-4
[blanke]: https://doi.org/10.1039/d4fd00145a
[inchigh]: https://github.com/IUPAC-InChI/InChI
[inchirel]: https://github.com/IUPAC-InChI/InChI/releases
[inchicl]: https://github.com/IUPAC-InChI/InChI/blob/main/INCHI-1-DOC/CHANGELOG.md
[in40]: https://github.com/IUPAC-InChI/InChI/issues/40
[in95]: https://github.com/IUPAC-InChI/InChI/issues/95
[in135]: https://github.com/IUPAC-InChI/InChI/issues/135
[in322]: https://github.com/IUPAC-InChI/InChI/issues/322
[rinchi]: https://doi.org/10.1186/s13321-018-0277-8
[dhaked]: https://doi.org/10.1021/acs.jcim.9b01080
[selfies]: https://doi.org/10.1088/2632-2153/aba947
[selfies2]: https://doi.org/10.1016/j.patter.2022.100588
[selfiesgh]: https://github.com/the-matter-lab/selfies
[deepsmiles]: https://github.com/baoilleach/deepsmiles
[dsdoi]: https://doi.org/10.26434/chemrxiv.7097960.v1
[safe]: https://doi.org/10.1039/D4DD00019F
[skinnider]: https://doi.org/10.1038/s42256-024-00821-x
[bigsmiles]: https://doi.org/10.1021/acscentsci.9b00476
[gbig]: https://doi.org/10.1039/d3dd00147d
[curly]: https://doi.org/10.1186/1758-2946-3-1
[helm]: https://doi.org/10.1021/ci3001925
[helmparser]: https://github.com/PistoiaHELM/HELMNotationParser
[opsin]: https://doi.org/10.1021/ci100384d
[wln]: https://doi.org/10.1186/s13321-024-00831-2
[sln]: https://doi.org/10.1021/ci960109j
[ctfile]: https://doi.org/10.1021/ci00007a012
[cml]: https://doi.org/10.1021/ci990052b
[pdbid]: https://www.wwpdb.org/documentation/new-format-for-pdb-ids
[mmtfend]: https://www.rcsb.org/news/65a1af31c76ca3abcc925d0c
[bcif]: https://doi.org/10.1371/journal.pcbi.1008247
[cif]: https://doi.org/10.1107/S010876739101067X
[qcs]: https://molssi-qc-schema.readthedocs.io/en/latest/spec_components.html
[du]: https://doi.org/10.1007/BFb0051317
[ugi78]: https://doi.org/10.1351/pac197850111303
[ugi88]: https://doi.org/10.1351/pac198860111573
[cgr]: https://doi.org/10.1142/s0218213011000140
[cgrsi]: http://pstorage-acs-6854636.s3.amazonaws.com/15265010/ci9b00102_si_001.pdf
[cgrtools]: https://doi.org/10.1021/acs.jcim.9b00102
[chython]: https://github.com/chython/chython
[mod]: https://doi.org/10.1007/978-3-319-40530-8_5
[modcomp]: https://match.pmf.kg.ac.rs/electronic_versions/Match80/n3/match80n3_661-704.pdf
[modgh]: https://github.com/jakobandersen/mod
[dietz]: https://doi.org/10.1021/ci00027a001
[moladt]: https://arxiv.org/abs/2501.13633
[moladteq]: https://github.com/oliverjgoldstein/MolADT-Bayes-Python/blob/main/docs/molecule-equality.md
[moladtpy]: https://github.com/oliverjgoldstein/MolADT-Bayes-Python
[chemf]: https://doi.org/10.1186/1758-2946-4-38
[tucan]: https://doi.org/10.1186/s13321-022-00640-5
[tucangh]: https://github.com/TUCAN-nest/TUCAN
[rdkit]: https://github.com/rdkit/rdkit
[obabel]: https://github.com/openbabel/openbabel
[cdk]: https://github.com/cdk/cdk
[rdbook]: https://www.rdkit.org/docs/RDKit_Book.html
[rd8089]: https://github.com/rdkit/rdkit/issues/8089
[rd8775]: https://github.com/rdkit/rdkit/issues/8775
[rd9122]: https://github.com/rdkit/rdkit/issues/9122
[rd9330]: https://github.com/rdkit/rdkit/issues/9330
[rd9518]: https://github.com/rdkit/rdkit/issues/9518
[rd9701]: https://github.com/rdkit/rdkit/issues/9701
[rd9797]: https://github.com/rdkit/rdkit/issues/9797
[rd9907]: https://github.com/rdkit/rdkit/issues/9907
[pysmiles]: https://github.com/pckroon/pysmiles
[partial]: https://github.com/baoilleach/partialsmiles
[pdd2]: https://doi.org/10.1107/s2053273324096669
