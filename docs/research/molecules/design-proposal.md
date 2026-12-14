# A path from atom lists to molecular graphs

A companion to [README.md](README.md). **This is the proposal as it was written.** Much of it now
exists, sometimes in another form: [ADR 11](../../adr/0011-draw-molecules-with-bonds.md) records
what was decided, and [language.md](../../specs/language.md) describes the language. Molfiles,
geometry, multicentre bonds, and rules for reactions are not built. It answers one design question: today a Totum species is an ordered list of atoms
plus a charge, so `H * 2 + O` and `O + H * 2` are different species
([language.md](../../specs/language.md)). How do we get to molecules as graphs, with bonds,
charge, stereo and optional geometry? The result must stay pleasant to write in Python, give
sound equality, and read and write SMILES and InChI without runtime dependencies.

The evidence behind each choice is in [README.md](README.md) and
[where-graphs-break.md](where-graphs-break.md).

## Goals and non-goals

Goals:

- **Equality means "same structure".** `==` on two molecules is labelled-graph isomorphism.
  It ignores atom order, Kekulé form and how the molecule was written, and it respects
  charges, isotopes, unpaired electrons and stereo.
- **Every `True` comes with a witness.** That is an atom mapping a few lines of code can
  re-check, in the spirit of "do not trust the solver" ([AGENTS.md](../../../AGENTS.md)).
- **Exact numbers.** Bond orders and electron counts are integers. Coordinates are exact
  decimals with units. Stereo from coordinates comes from an exact sign test.
- **Interchange.** Read and write SMILES in Kekulé form. Read molfiles and the main InChI layers.
- **Reject rather than guess.** Unmodelled stereo, mobile-hydrogen InChIs and failed
  kekulization raise `ChemError`.

Non-goals for now: aromaticity perception, tautomer equivalence, crystals, polymers, and
byte-identical standard InChI generation.

## The data model

```python
# Proposal. Frozen dataclasses, as AGENTS.md prefers.
@dataclass(frozen=True)
class Atom:
    element: Element
    charge: int = 0  # formal charge
    hydrogens: int = 0  # attached H not drawn as atoms
    isotope: int | None = None  # None means natural abundance, distinct from any mass number
    unpaired: int = 0  # radical electrons, stated, never inferred


@dataclass(frozen=True)
class Bond:
    ends: frozenset[int]  # two atom indices
    order: int  # 1, 2, 3 (4 for metal-metal quadruple bonds)


@dataclass(frozen=True)
class Parity:  # tetrahedral: like SMILES @ / @@
    centre: int
    around: tuple[int, ...]  # neighbour indices in a stated order
    anticlockwise: bool  # looking from around[0]


@dataclass(frozen=True)
class Graph:
    atoms: tuple[Atom, ...]
    bonds: frozenset[Bond]
    parities: frozenset[Parity] = frozenset()
    double_bond_stereo: frozenset[...] = frozenset()  # cis/trans, same idea
    systems: tuple[BondingSystem, ...] = ()  # optional Dietz layer, later
    geometry: tuple[Point, ...] | None = None  # exact, optional
```

`Species` keeps its role and its `charge`. A species can then hold either a `Structure`, the
formula, or a `Graph`. Its net charge must equal the sum of the formal charges, and `ion(...)`
checks that.

The atom indices exist only for storage. They are never part of equality, unlike in MolADT,
whose equality still compares atom IDs ([MolADT docs][moladteq]).

## Writing molecules in Python

ADR 5's style is kept: atoms are variables and operators build structure. The one new operator
is `-` for a bond. A call on an atom attaches branches to it. Hydrogens are explicit, as they
are in today's programs, because implied hydrogens need a valence table, and toolkits'
valence tables differ ([OpenSMILES §3.1.5][osmi]).

```python
# Proposal, not an existing feature.
ethanol = molecule(C(H, H, H) - C(H, H) - O - H)
dimethyl_ether = molecule(C(H, H, H) - O - C(H, H, H))
assert ethanol != dimethyl_ether
assert formula(ethanol) == formula(dimethyl_ether)  # C2H6O

water = molecule(H - O - H)
assert water == molecule(O(H, H))  # same graph, written differently

acetic_acid = molecule(C(H, H, H) - C(double - O) - O - H)
ethylene = molecule(C(H, H) - double - C(H, H))
hydrogen_cyanide = molecule(H - C - triple - N)
benzene = molecule(ring(C(H) - double - C(H) - C(H) - double - C(H) - C(H) - double - C(H)))
assert benzene == molecule(ring(C(H) - C(H) - double - C(H) - C(H) - double - C(H) - double - C(H)))
```

`double` and `triple` are bond tokens. `a - double - b` reads like `a=b`, because Python
evaluates `(a - double) - b`. `ring(chain)` closes the chain with a single bond from its last
atom to its first. Fused rings need atom names, so they are better imported from SMILES (below).

Charges, isotopes and radicals are keywords on the atom:

```python
# Proposal.
ammonium = ion(N(H, H, H, H, charge=1))  # net charge is derived and checked
nitro_methane = molecule(C(H, H, H) - N(double - O, O(charge=-1), charge=1))
heavy_water = molecule(H(isotope=2) - O - H(isotope=2))
methyl = molecule(C(H, H, H, unpaired=1))
```

Stereo follows SMILES. `@` is "looking from the first neighbour, the rest go anticlockwise".
The alanine line is our own illustration, mirroring the SMILES `N[C@@H](C)C(=O)O`.
The first neighbour is the atom the centre is chained from. Cis and trans are properties of the
double bond, relative to the chain neighbours on each side:

```python
# Proposal.
alanine_l = molecule(N(H, H) - C(H, C(H, H, H), turn="@@") - C(double - O) - O - H)
trans_difluoroethene = molecule(F - C(H) - double.trans - C(H) - F)
```

Formulas written with `+` stay valid. They describe a species whose bonds are unknown.

## Equality, precisely

There are three named relations. Today's `conserved` stays as the fourth and weakest.

| Relation | Means | Decided by |
| --- | --- | --- |
| `a == b` (graphs) | same atoms, bonds up to Kekulé form, charges, isotopes, radicals, stereo | isomorphism search, with witness |
| `same_constitution(a, b)` | as above, ignoring stereo | the same search without parity checks |
| `formula(a) == formula(b)` | same atoms and charge | counting |
| `conserved(x, y)` | mixtures with the same atoms and charge | counting (exists today) |

**Formulas compare as multisets.** That makes `H * 2 + O == O + H * 2`, which reverses the
current rule in [language.md](../../specs/language.md).

**A formula compared with a graph raises `ChemError`.** For example: "water is known by its
bonds; compare formula(water) instead". If the comparison fell back to formulas, then
`ethanol == C2H6O == dimethyl_ether` while `ethanol != dimethyl_ether`. That breaks
transitivity, and with it every `dict` and `set` of species. The language.md example
`assert water == H * 2 + O` would become an error under this rule, and that is deliberate.

**Kekulé equivalence without aromaticity.** Take the atoms that carry exactly one double bond.
Triple bonds and cumulated double bonds stay as fixed labels on their skeleton edges. The
double bonds form a perfect matching on those atoms. Two perfect matchings on the same atoms
differ only by alternating cycles, so they are Kekulé forms of each other. So two structures
are equal modulo Kekulé form exactly when there is an isomorphism of the single-bond skeletons
that preserves atom labels and the flag "has one double bond". The equality test needs no
matching at all. A matching is needed only when bond orders must be written out, and Edmonds'
blossom algorithm finds one in polynomial time ([Edmonds 1965][edmonds]). This is the
"delocalization induced molecular equivalence" of [pysmiles][pysmiles], made exact.

The caveat is that this treats any two Kekulé forms as one substance. Bond-shift isomers of
some substituted cyclooctatetraenes are, as far as we know, separable compounds. We have not
verified this, so check it before relying on it. A strict mode could compare bond orders
exactly.

**Stereo under symmetry.** A parity is attached to a neighbour order, so after an isomorphism
`g` maps `around` to `g(around)`, the parity flips with the sign of the permutation needed to
reorder them. Equality is "there is an isomorphism that preserves every parity". This avoids
CIP rules entirely. R/S labels become a separate, derived, printable property, and CIP's
pseudo-asymmetry cases ([rdkit#9701][rd9701]) cannot make equality wrong. Some stated centres
are not stereogenic, such as a carbon with two identical substituents. There, an automorphism
swaps the two identical groups and flips the parity, so `@` and `@@` give equal molecules. The
search can find such an automorphism and reject the parity with a message, rather than silently
drop it.

## Algorithms and their cost

Let n be the number of atoms and m the number of bonds (m < 3n for most organic molecules).
Everything is pure Python with no dependencies.

| Task | Algorithm | Cost |
| --- | --- | --- |
| Build from operators | append atoms and bonds | O(n + m) |
| Valence check | per-atom table, stated in the spec | O(n + m) |
| Hash | colour refinement to a stable partition, then hash the sorted colour multiset | O((n + m) log n) |
| Equality | refinement, then individualise and refine (as in nauty) with backtracking; check parities at each complete mapping | polynomial on most molecules; exponential only on highly symmetric inputs |
| Check a witness | verify bijection, labels, bonds, parities | O(n + m) |
| Canonical form (printing, export) | smallest encoding over the leaves of the same search | the same search, exhaustive over symmetric leaves |
| Kekulize (export, SMILES input) | maximum matching (Edmonds) | O(n² m) in a plain implementation |
| SMILES read | recursive descent over the OpenSMILES grammar | O(length), plus kekulization |
| SMILES write | depth-first walk from the canonical order, Kekulé bonds | O(n + m) |
| InChI read | parse layers, rebuild bond orders by matching | O(length) plus matching |
| Stereo from 3D | sign of a 3x3 determinant of exact decimals | O(1) per centre, exact |

Notes on the costs:

- **Hash and equality must agree,** because Python requires equal objects to hash alike. The
  refined colour multiset is an isomorphism invariant, so it is safe to hash on. Parities are
  left out of the hash, and that is allowed: unequal objects may share a hash.
- **The search is where canonicalizers go wrong** ([InChI#322][in322]; [rdkit#8775][rd8775]).
  The witness makes a wrong `True` impossible to miss. A wrong `False` stays possible if the
  search is buggy. Two things guard against it. Tests can compare with RDKit and InChI as dev
  dependencies only. Property tests can shuffle atom order and check that equality and hash do
  not change, which is O'Boyle's "shuffle test" ([O'Boyle 2012][usmiles]).
- **Worst cases are not chemistry.** Bounded-degree isomorphism is polynomial ([Luks
  1982][luks]). The inputs that defeat refinement (CFI graphs, [Cai 1992][cfi]) are not
  molecules. Symmetric cages are the realistic hard case. C60 has 120 symmetries, so an
  exhaustive canonical search explores on the order of 120 leaves after refinement. That
  number is our own estimate, not measured.
- **Speed.** Pure Python suits molecules of up to a few thousand atoms. If proteins become
  common, profile before optimising. RDKit reports canonicalizing proteins "within a few
  milliseconds" in C++ ([Schneider 2015][schn]).

## SMILES in and out

- **Read.** Accept OpenSMILES with these rules:
  - Organic-subset implicit hydrogens use the OpenSMILES valence table, written into the spec
    ([§3.1.5][osmi]).
  - Lowercase atoms are kekulized by matching. A failure is a `ChemError` naming the atoms.
  - `@` and `@@` become parities, and `/` and `\` become cis/trans.
  - Reject `@SP`, `@TB`, `@OH`, CXSMILES extensions and dot-bonded fragments meant as one
    species, until they are modelled.
  - Where OpenSMILES and IUPAC SMILES+ disagree, follow the stricter draft and say so. Isotope
    0 and ring number 0 are examples ([SMILES+][smilesplus]).
- **Write.** Write Kekulé SMILES, which OpenSMILES says is always acceptable input
  ([§3.5.2][osmi]), in Totum's canonical order. Do not promise to match RDKit's canonical
  strings, because no two toolkits match.
- **Where it lives.** A function at the I/O boundary, such as `read_smiles(text)`. It is not a
  way to write chemistry inside programs.
- **ADR conflict.** [ADR 5](../../adr/0005-build-chemistry-from-variables.md) rejects text where
  chemistry is expected. A new ADR must allow text at a named boundary, or keep SMILES to the
  CLI and tests.

A pure-Python precedent exists. pysmiles reads OpenSMILES into graphs, but its writer ignores
stereo and it does not support extended stereo ([pysmiles README][pysmiles]). partialsmiles
validates syntax, valences and kekulization ([docs][partial]). Both show the scope is a few
hundred lines, not a toolkit.

## InChI in and out

- **Read** the formula, `/c`, `/h`, `/q`, `/p`, `/b`, `/t`, `/m`, `/s` and `/i` layers. Rebuild
  bond orders by matching, because InChI stores none ([Heller 2015][heller]).
- **Reject mobile-hydrogen groups** such as `(H,11,12,13)`. They describe a tautomer family,
  not one structure ([Heller 2015][heller]). Reject structures with metals too, since InChI
  breaks their bonds.
- **Do not generate standard InChI natively.** Its output is defined by about 8.4 MB of C that
  normalises, neutralises and canonicalizes, and it is still changing in 2026 ([InChI
  CHANGELOG][inchicl]). A Python port would drift. Options, each needing an ADR under "no
  runtime dependencies":
  1. Call the official `inchi-1` executable if it is installed. Without it, raise `ChemError`
     with an install hint.
  2. Use RDKit or the InChI library only in tests, to cross-check read and write.
- **InChIKey** is a hash of InChI, so it follows the same decision.

## Geometry

- **Coordinates are optional and exact.** Read them from molfile, XYZ or mmCIF as exact
  decimals in pm or Å, as `Quantity`.
- **Chirality from 3D** is the sign of a determinant of exact rationals. Check that it agrees
  with any stated parity, and raise an error if it does not.
- **Distances, angles and torsions** need square roots and inverse trigonometry, so they carry
  bounds under [ADR 4](../../adr/0004-bound-the-error-of-inexact-numbers.md).
- **Conformers** are several geometries over one graph. Two conformers are the same species,
  following Dietz's split of constitution, configuration and conformation ([MolADT][moladt]).
- **2D wedge stereo is out at first.** In molfiles the drawing defines the identity, which is
  fragile ([InChI#135][in135]).

## Multicentre bonds, later

Add Dietz bonding systems as an optional layer: a number of electrons over a set of bonds
([MolADT][moladt]). Diborane's bridges and ferrocene's rings can then be stated without fake
bond types. For equality, turn each system into an extra vertex labelled with its electron
count and joined to its member atoms. The same isomorphism search then works unchanged.
Validation is integer bookkeeping. With `u(x)` the unshared electrons, an atom's electrons are
`u(x)` plus its fractional share of each system, and formal charges follow ([MolADT
§1.1.4][moladt]). Those shares are fractions, so they suit Totum's `Fraction`. The open
problem is that two authors can choose different systems for one metal complex.

## Reactions, later

Keep stoichiometric reactions and the balance check. Then add:

- **Optional atom maps** on reactions written with graphs. The checker can verify that each
  mapped atom keeps its element and that only bonds and charges change.
- **An electron-conservation theorem** from the Dugundji-Ugi BE-matrix. The sum of bond
  orders, doubled, plus lone electrons is the same on both sides ([Ugi 1978][ugi78]). This is
  an exact integer check.
- **A `rule` object** with MØD's double-pushout meaning: left side, context, right side. It can
  be applied to a mixture and composed with other rules ([Andersen 2016][mod]). This
  generalises `simulate`, which today fires whole reactions.

## Staging and conflicts

| Stage | Change | Conflicts to resolve |
| --- | --- | --- |
| 1 | `Graph`, the `-` operator, `double` and `triple`, `ring`; formulas compare as multisets; graph against formula raises an error | language.md's statement that atom order matters; `molecules.py` rewritten with bonds; `assert water == H * 2 + O` in language.md |
| 2 | parities, cis/trans, isotopes, radicals; witness-based equality and hash | none |
| 3 | `read_smiles`, `write_smiles`, molfile read | ADR 5 (text); a new ADR |
| 4 | InChI read; optional InChI write | "no runtime dependencies"; an ADR |
| 5 | geometry; Dietz systems; atom-mapped reactions and rules | world.md rows first ("map first") |

Stage 1 also covers the ROADMAP item "molecules with more than one central atom". The library
program `molecules` ([src/lib/chemistry/molecules.totum.py](../../../src/lib/chemistry/molecules.totum.py))
builds one centre with neighbours. It could take a graph and run its VSEPR and octet laws on
every atom.

[osmi]: http://opensmiles.org/opensmiles.html
[smilesplus]: https://github.com/IUPAC/IUPAC_SMILES_plus/blob/master/IUPAC_SMILES%2B.asciidoc
[pysmiles]: https://github.com/pckroon/pysmiles
[partial]: https://baoilleach.github.io/partialsmiles/introduction.html
[moladt]: https://arxiv.org/abs/2501.13633
[moladteq]: https://github.com/oliverjgoldstein/MolADT-Bayes-Python/blob/main/docs/molecule-equality.md
[edmonds]: https://doi.org/10.4153/CJM-1965-045-4
[luks]: https://doi.org/10.1016/0022-0000(82)90009-5
[cfi]: https://doi.org/10.1007/BF01305232
[schn]: https://doi.org/10.1021/acs.jcim.5b00543
[usmiles]: https://doi.org/10.1186/1758-2946-4-22
[heller]: https://doi.org/10.1186/s13321-015-0068-4
[inchicl]: https://github.com/IUPAC-InChI/InChI/blob/main/INCHI-1-DOC/CHANGELOG.md
[in135]: https://github.com/IUPAC-InChI/InChI/issues/135
[in322]: https://github.com/IUPAC-InChI/InChI/issues/322
[rd8775]: https://github.com/rdkit/rdkit/issues/8775
[rd9701]: https://github.com/rdkit/rdkit/issues/9701
[ugi78]: https://doi.org/10.1351/pac197850111303
[mod]: https://doi.org/10.1007/978-3-319-40530-8_5
