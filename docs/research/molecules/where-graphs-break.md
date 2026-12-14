# Where the graph model breaks

A companion to [README.md](README.md). Every notation in that review rests on one model: atoms
are labelled vertices, bonds are edges with integer orders, and stereo is a parity over a
neighbour order. OpenSMILES admits that the model "has little resemblance to the underlying
quantum-mechanical reality" ([§1.4][osmi]). This file goes through each place where it breaks,
how the main systems patch it, and what the patch costs. The short version is that most
breaks show up as an *equality* problem: two descriptions of one substance compare unequal, or
two substances compare equal.

## Aromaticity

**The problem.** Benzene has two Kekulé structures. If bond orders are integers, the same
molecule has two graphs. SMILES's answer is lowercase "aromatic" atoms, and toolkits then have
to *perceive* aromaticity to decide which atoms get lowercase letters.

**Evidence.**

- OpenSMILES says aromaticity in SMILES is "primarily for cheminformatics purposes" and "not
  intended to imply anything about the physical or chemical properties" ([§3.5.1][osmi]).
  Its proposed Hückel rule section is marked "under major revision" ([§3.5.3][osmi]).
- RDKit has four models: RDKit, simple, MDL and custom. They disagree on five-membered rings,
  exocyclic double bonds and fused systems. The MDL model was reverse-engineered from another
  vendor's documentation because it "isn't well documented". Perception is skipped for fused
  systems over 24 atoms ([RDKit Book][rdbook]).
- O'Boyle called "the lack of a standard aromatic model for SMILES" a "major obstacle" to a
  canonical SMILES that works across toolkits ([O'Boyle 2012][usmiles]).
- Kekulization, turning lowercase back into alternating bonds, is a perfect matching on the
  aromatic atoms. It can fail, and the choice of matching is arbitrary. RDKit closed a bug in
  2026 where kekulization depended on atom and bond order, with knock-on effects on
  canonicalization and tautomers ([#9122][rd9122]). Its canonical SMILES has also failed to
  kekulize when read back ([#8670][rd8670]).
- Looking at every cycle does not scale. Buckminsterfullerene has 374,237,206 simple cycles,
  so pysmiles approximates ring systems above 30 atoms ([pysmiles README][pysmiles]).

**What avoids it.** Do not perceive aromaticity at all. Pysmiles defines "aromatic" as
"delocalization induced molecular equivalence": fragments that are equivalent under moving
alternating bonds get one representation ([README][pysmiles]). Two Kekulé structures of one
skeleton differ by a set of alternating cycles, which is the symmetric difference of two perfect
matchings. So "same structure up to Kekulé form" is a matching question, decidable in
polynomial time with Edmonds' blossom algorithm ([Edmonds 1965][edmonds]). It needs no Hückel
table and makes no claim about physics. [design-proposal.md](design-proposal.md) uses this.

## Resonance with moved charges

Kekulé equivalence does not cover resonance that moves charges. A nitro group can be drawn as
`N(=O)=O` or `[N+](=O)[O-]`. Daylight's own SMIRKS example is a transform between the two
([Daylight][smirks]).

- InChI has an open issue: two molfiles of [H2NO3]+ with the same atoms and bonds, differing
  only in where the charges sit, give different InChIs ([#95][in95]).
- InChI ignores bond orders and charge positions when it numbers atoms. O'Boyle found this made
  Universal SMILES non-canonical for structures such as `C[n+]1ccn(C)c1`, where only a
  delocalised charge breaks the symmetry ([O'Boyle 2012][usmiles]).

There is no agreed rule set for this. Every system that handles it applies normalisation
transforms, which are conventions.

## Tautomers

Tautomers are distinct molecules that interconvert quickly by moving a hydrogen, so they are
usually treated as one substance.

- **Coverage.** Dhaked et al. collected 86 tautomer transforms: 54 prototropic, 21 ring-chain
  and 11 valence. They tested them on more than 400 million structures. The 1,3 heteroatom
  H-shift (keto-enol) rule applied to over 70% of molecules. Even non-standard InChI with
  extra tautomer options recapitulated "between a quarter and one-half" of the cases. Applying
  all the rules would "approximately triple" the number of compounds affected by tautomerism
  in InChI V2 ([Dhaked 2020][dhaked]).
- **Interaction with stereo.** RDKit's canonical tautomer has merged enantiomers ([#9518][rd9518]),
  lost sp3 stereo ([#7969][rd7969], [#8390][rd8390]), and depended on stereo elsewhere in the
  molecule ([#7499][rd7499]).

**Lesson.** A tautomer-aware equality is a separate, opt-in equivalence with a named rule set.
It cannot be the default meaning of "same molecule".

## Delocalised and multicentre bonds, and metals

- **Pairwise bonds only.** In InChI's model "no bond may involve three or more atoms", except
  for hydrogens shared by a group of atoms ([Heller 2015][heller]). SMILES has only pairwise
  bonds.
- **Bonds to metals.** InChI's core parent structure breaks "all the bonds to metal atoms
  (although the bonding pattern is saved)" ([Heller 2015][heller]). The December 2026 beta adds
  a `MolecularInorganics` option. It no longer adds implicit hydrogens to metals and keeps some
  chelates connected (a Ti complex becomes `C30H18O14Ti` rather than `2C15H10O7.Ti`). It also
  raises the bond limit per atom from 20 to 50 ([CHANGELOG][inchicl]). Open issues remain:
  InChI does not round-trip when metal bonds are disconnected ([#263][in263]), and bonds that
  carry stereo must not be broken ([#243][in243]).
- **Hapticity and 3-centre bonds.** Ferrocene's η⁵ rings and diborane's B–H–B bridges must be
  approximated in any pairwise graph. Either the graph gets ten Fe–C bonds and miscounts
  electrons, or it gets two abstract Fe–ring bonds and loses Fe–C adjacency ([MolADT
  §1.1.5][moladt]). Dietz's bonding systems keep every pairwise adjacency and add electron pools
  over sets of edges. Dietz rejected hypergraphs because a hyperedge "gives us no information
  about the binary neighborhood relationships" (quoted in [MolADT][moladt]).
- **Choosing bonding systems is not unique** for ferrocene, by MolADT's own account. A richer
  model can say more, but it also gives two authors more ways to write the same molecule.

## Stereochemistry

**Tetrahedral centres.** SMILES `@`/`@@` give a parity over the written neighbour order
([§3.8.2][osmi]). This is the cleanest stereo model in the literature. It is local, exact,
and does not use CIP rules. Hard cases are where symmetry makes a centre stereogenic only
relative to another one:

- InChI labels C2-symmetric spiro compounds achiral and drops their stereo ([#40][in40]).
- RDKit's newer stereo perception gives non-unique canonical SMILES for inositol, which has
  pseudo-asymmetric centres ([#9701][rd9701]).
- On substituted cubanes, one 3D structure written as random SMILES gave three different
  InChIKeys, and canonical round trips cycle ([#9907][rd9907], open November 2026).

**Double bonds.** `/` and `\` are relative to the atom, not the bond. OpenSMILES says "several
SMILES interpreters are known to interpret the `/` and `\` symbols incorrectly" ([§3.8.3][osmi]).
RDKit has had canonical SMILES depend on input order for conjugated stereo double bonds since
2026.03 ([#9797][rd9797]).

**Beyond tetrahedral.** OpenSMILES defines `@SP`, `@TB` and `@OH` classes for square planar,
trigonal bipyramidal and octahedral centres ([§3.8.5-3.8.7][osmi]). Support varies. InChI has
open issues for square-planar platinum: stereo not recognised when only isotopes differ
([#175][in175]), and how to canonicalize within an equivalence class ([#169][in169]).

**Atropisomers.** RDKit marks a single bond as atropisomeric from wedges or 3D coordinates. It
requires sp2 ends, and ring bonds only in rings of 8 atoms or more. It "makes no attempt to
determine if the bond is actually rotationally constrained" ([RDKit Book][rdbook]). Since 2024
its tracker shows canonicalization and sanitization bugs for atropisomers ([#7290][rd7290],
[#7427][rd7427], [#8616][rd8616], [#8687][rd8687]). Being stuck is a question of energy
barriers and temperature, not of graph topology.

**Enhanced stereo (relative, racemic, unknown).** These are groups of centres whose relative
or absolute configuration is known only partly. InChI's 2026 beta reads V3000
`STEABS`/`STEREL`/`STERAC` collections so that such structures "no longer receive identical
identifiers" ([CHANGELOG][inchicl]). It asks for validation in [#286][in286]. RDKit has fixed
several stereo-group canonicalization bugs since 2025 ([#8718][rd8718], [#8901][rd8901],
[#8949][rd8949]).

**Not expressible in SMILES at all:** helicity, mechanical interference such as hindered
rotation, and protein folds ([§3.8.1][osmi]).

**Lesson.** Store stereo as parity, which is exact. Define equality by an isomorphism that
preserves parity, not by CIP descriptors. Reject stereo kinds that are not modelled.

## Isotopes

SMILES puts the mass number in brackets: `[13CH4]`, `[2H+]` ([§3.1.4][osmi]). The specifications
disagree on zero. OpenSMILES says `[0S]` is not the same as `[S]`, while the IUPAC SMILES+
draft says "a 0 isotope is now undefined" and removes the `D` and `T` symbols
([SMILES+ revision history][smilesplus]). Isotopes can create stereocentres, which is why InChI
gives its isotopic layer its own stereo sublayer ([Heller 2015][heller]). O'Boyle traced some
canonical SMILES failures to isotopes not being canonicalized ([O'Boyle 2012][usmiles]).
**Lesson.** Make an isotope an optional atom label. "Natural abundance" is a different value
from any mass number.

## Radicals

SMILES has no radical syntax. A radical is implied by a bracket atom with too few hydrogens,
such as `[CH3]`. Molfiles have a separate radical field. Radicals interact with aromaticity:
RDKit does not treat heteroatom radicals or charged carbon radicals as aromatic, but does treat
neutral carbon radicals as aromatic ([RDKit Book][rdbook]). **Lesson.** Store unpaired
electrons as an explicit count, which is a Dietz-style "unshared electrons" field. Do not infer
them from missing hydrogens.

## Canonicalization: algorithms and their failures

To compare two graphs you either test isomorphism directly or compute a canonical labelling and
compare the results.

- **Morgan-style relaxation (Weininger 1989).** CANON ranks atoms by iterated neighbour
  invariants ([Weininger 1989][canon]). Schneider et al. note "known issues with that algorithm
  that lead to noncanonical atom orderings as well as problems when it is applied to large
  molecules like proteins" ([Schneider 2015][schn], abstract).
- **RDKit (2015).** It uses stable sorting with new invariants for dependent chirality and
  highly symmetric rings. It was tested on 1.45 million ChEMBL compounds under random
  renumbering and SMILES round trips ([Schneider 2015][schn]). Ten years later its tracker has
  a consolidated issue of SMILES that need several canonicalization passes to stabilise or that
  oscillate. The legacy stereo code had 115 failures on that list and the modern code 22
  ([#8775][rd8775]).
- **InChI.** It canonicalizes the constitution, then maps stereo exhaustively over atoms found
  to be equivalent ([Heller 2015][heller]). A 2026 issue shows `CANON_ERR` for 793 of 1000
  random atom orders of one PubChem compound. All 207 successful orders gave the same InChI, so
  the fault is in the code, not the input ([#322][in322]). The follow-up names the code path
  that reused a partition refined for a different atom ([#325][in325]).
- **Universal SMILES.** It takes InChI's canonical labels and writes SMILES from them. Testing
  with ten shuffles per molecule found 0.21% failures on 1.1 million ChEMBL compounds, mostly
  where Open Babel and InChI disagree on which centres are stereogenic ([O'Boyle 2012][usmiles]).
- **General graph theory.** Isomorphism of graphs of bounded degree, which covers molecules,
  is solvable in polynomial time ([Luks 1982][luks]). General graph isomorphism is
  quasipolynomial ([Babai 2016][babai]). Practical tools such as nauty and Traces use partition
  refinement plus "individualise one vertex and refine again", with automorphism pruning
  ([McKay and Piperno 2014][nauty]). Colour refinement on its own (1-dimensional
  Weisfeiler-Leman) cannot tell apart regular graphs of the same degree. No fixed-dimension
  Weisfeiler-Leman suffices for all graphs ([Cai, Fürer, Immerman 1992][cfi]). Every correct
  canonicalizer therefore needs a search step. The bugs above are found in that search and in
  the stereo layer on top of it.

**Lesson.** A canonical string is a convenience with a long history of subtle bugs. For a
checker, decide equality by search, return the mapping as a witness, and re-check it. That
check is linear in the size of the molecule and does not depend on the search being right. Use
canonical forms only for hashing and printing.

## Mixtures, salts and disconnected structures

In SMILES a `.` means "not bonded here", not "separate molecules". Ring-closure digits can join
across a dot, as in `C1.C1` for ethane ([§3.7.1][osmi]). `[Na+].[Cl-]` is a common way to write
a salt as one "structure". InChI writes disconnected components as one identifier ([Heller
2015][heller]). The IUPAC Mixture InChI project is listed as a separate effort ([IUPAC digital
standards][iupacds]; not reviewed here). Totum already separates a species from a mixture
(`molecule(...)` against `+`), and that is stricter than SMILES. **Lesson.** Keep that
distinction. A salt is a mixture of ions with a stated ratio, or a lattice. It is not a
disconnected molecule.

## Conformers and 3D geometry

SMILES and InChI carry no coordinates. Molfiles carry 2D or 3D coordinates, and wedges plus 2D
coordinates *define* stereo, so how a structure is drawn changes its identity ([InChI
#135][in135]). QCSchema has a flat `geometry` array with `symbols` and no bonds ([QCSchema][qcs]).
MolADT keeps coordinates as an optional layer over constitution ([MolADT][moladt]). That
separation has been the consensus since Dietz split constitution, configuration and
conformation.

Coordinates in every format surveyed are floating-point decimals. Totum can read them as
exact decimals, and then the chirality of four positions is the sign of a 3x3 determinant of
rationals. That sign is computed exactly, with no tolerance (our own observation, not from a
source). Distances and angles need square roots and so carry error bounds under
[ADR 4](../../adr/0004-bound-the-error-of-inexact-numbers.md).

## Periodic crystals

CIF describes a crystal as a unit cell, a space group and atom sites, with no bonds ([Hall
1991][cif]). Equality is hard. One crystal can be written with many unit cells and motifs, and
a tiny displacement of atoms can change the reduced cell and symmetry group ([Anosova
2025][anosova]). Widdowson and Kurlin define the Pointwise Distance Distribution, which does
not depend on the choice of cell. They compared over 1.2 million CSD entries with 508,392 COD
entries in 17 minutes and matched over 400,000. They found thousands of unlisted duplicates and
over 1,000 duplicates in the GNoME set of AI-predicted crystals ([Widdowson 2024][pdd]). By
their count, about a third of the ICSD consists of near-duplicates ([Widdowson, SIAM][pdds]).
**Lesson.** A crystal is not a molecule with more atoms. It needs its own type, and its
equality is geometric (isometry) with tolerances, so under Totum's rules the answer may be
"undecided".

## Polymers and other ensembles

BigSMILES describes an ensemble of molecules, and HELM 2 adds probabilities and mixtures
([other-notations.md](other-notations.md)). An ensemble is a distribution over graphs, not a
graph. Its equality, through canonical BigSMILES, was still an open problem in 2024.

[osmi]: http://opensmiles.org/opensmiles.html
[smirks]: https://www.daylight.com/dayhtml/doc/theory/theory.smirks.html
[smilesplus]: https://github.com/IUPAC/IUPAC_SMILES_plus/blob/master/IUPAC_SMILES%2B.asciidoc
[rdbook]: https://www.rdkit.org/docs/RDKit_Book.html
[pysmiles]: https://github.com/pckroon/pysmiles
[usmiles]: https://doi.org/10.1186/1758-2946-4-22
[canon]: https://doi.org/10.1021/ci00062a008
[schn]: https://doi.org/10.1021/acs.jcim.5b00543
[heller]: https://doi.org/10.1186/s13321-015-0068-4
[dhaked]: https://doi.org/10.1021/acs.jcim.9b01080
[moladt]: https://arxiv.org/abs/2501.13633
[edmonds]: https://doi.org/10.4153/CJM-1965-045-4
[luks]: https://doi.org/10.1016/0022-0000(82)90009-5
[babai]: https://doi.org/10.1145/2897518.2897542
[nauty]: https://doi.org/10.1016/j.jsc.2013.09.003
[cfi]: https://doi.org/10.1007/BF01305232
[cif]: https://doi.org/10.1107/S010876739101067X
[qcs]: https://molssi-qc-schema.readthedocs.io/en/latest/spec_components.html
[pdd]: https://doi.org/10.1107/s2053273324096669
[pdds]: https://doi.org/10.1137/25m1736657
[anosova]: https://doi.org/10.1016/j.patcog.2025.112108
[iupacds]: https://iupac.org/what-we-do/digital-standards/
[inchicl]: https://github.com/IUPAC-InChI/InChI/blob/main/INCHI-1-DOC/CHANGELOG.md
[in40]: https://github.com/IUPAC-InChI/InChI/issues/40
[in95]: https://github.com/IUPAC-InChI/InChI/issues/95
[in135]: https://github.com/IUPAC-InChI/InChI/issues/135
[in169]: https://github.com/IUPAC-InChI/InChI/issues/169
[in175]: https://github.com/IUPAC-InChI/InChI/issues/175
[in243]: https://github.com/IUPAC-InChI/InChI/issues/243
[in263]: https://github.com/IUPAC-InChI/InChI/issues/263
[in286]: https://github.com/IUPAC-InChI/InChI/issues/286
[in322]: https://github.com/IUPAC-InChI/InChI/issues/322
[in325]: https://github.com/IUPAC-InChI/InChI/issues/325
[rd7290]: https://github.com/rdkit/rdkit/issues/7290
[rd7427]: https://github.com/rdkit/rdkit/issues/7427
[rd7499]: https://github.com/rdkit/rdkit/issues/7499
[rd7969]: https://github.com/rdkit/rdkit/issues/7969
[rd8390]: https://github.com/rdkit/rdkit/issues/8390
[rd8616]: https://github.com/rdkit/rdkit/issues/8616
[rd8670]: https://github.com/rdkit/rdkit/issues/8670
[rd8687]: https://github.com/rdkit/rdkit/issues/8687
[rd8718]: https://github.com/rdkit/rdkit/issues/8718
[rd8775]: https://github.com/rdkit/rdkit/issues/8775
[rd8901]: https://github.com/rdkit/rdkit/issues/8901
[rd8949]: https://github.com/rdkit/rdkit/issues/8949
[rd9122]: https://github.com/rdkit/rdkit/issues/9122
[rd9518]: https://github.com/rdkit/rdkit/issues/9518
[rd9701]: https://github.com/rdkit/rdkit/issues/9701
[rd9797]: https://github.com/rdkit/rdkit/issues/9797
[rd9907]: https://github.com/rdkit/rdkit/issues/9907
