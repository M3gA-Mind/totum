# Discovering reactions, molecules, and materials

Part of [the competitor analysis](README.md). These programs propose matter: reactions, routes,
molecules, and crystals. [Synthesis](../synthesis/README.md) covers the languages that run laboratories,
and [quantum chemistry](../quantum-chemistry/README.md) the energies that these programs rest on. Numbers
are as of 2026-12-10.

## In short

| Program | Proposes by | Rejects by | What was new, and who checked |
| --- | --- | --- | --- |
| [RMG](https://github.com/ReactionMechanismGenerator/RMG-Py) | families of reactions, fastest first | speed, and limits on size | nothing confirmed that we found |
| [Chemoton](https://github.com/qcscine/chemoton) | pushing atoms together | barriers | [found again 147 of 184](https://pmc.ncbi.nlm.nih.gov/articles/PMC11516015/) known reactions |
| [YARP](https://github.com/Savoie-Research-Group/yarp) | breaking and forming a few bonds in every way | charges and open shells | [pathways not reported before](https://www.nature.com/articles/s43588-021-00101-3), computed only |
| [AFIR](https://afir.sci.hokudai.ac.jp) | pushing molecules together, or backwards from a target | barriers | [a way to make difluoroglycine](https://pmc.ncbi.nlm.nih.gov/articles/PMC8159455/), made by its authors |
| [Allchemy](https://allchemy.net) | over 10,000 rules written by experts | the rules | [new one-pot reactions](https://www.nature.com/articles/s41467-024-54611-5), made by its authors |
| [AiZynthFinder](https://github.com/MolecularAI/aizynthfinder) | rules learned from patents, backwards | whether the start can be bought | proposes routes |
| [Synthia](https://doi.org/10.1038/s41586-020-2855-y) | expert rules, backwards | expert rules | planned routes were run by its authors |
| [GDB](https://gdb.unibe.ch) | every small graph | simple rules of stability | [trinorbornane](https://doi.org/10.1039/c7cc06273g), listed in 2007 and made by others in 2017 |
| [surge](https://github.com/StructureGenerator/surge), [MAYGEN](https://github.com/MehmetAzizYirik/MAYGEN) | every molecule of a formula | valence | complete lists |
| [GNoME](https://github.com/google-deepmind/materials_discovery) | changing known crystals | learned, then computed energy | 381,000 predictions, disputed |
| [MatterGen](https://github.com/microsoft/mattergen) | a network that draws crystals | computed energy, and a check against a database | one made, disputed |
| [A-Lab](https://github.com/CederGroupHub/alabos) | predicted crystals | X-rays, read by a program | claim of novelty corrected |
| [ChemCrow](https://github.com/ur-whitelab/chemcrow-public), [Coscientist](https://github.com/gomesgroup/coscientist) | a language model with tools | people | one dye; known reactions tuned |

## The gap between proposed and real

**A-Lab** (2023) used robots to make crystals that a computer had predicted. Critics looked at the X-ray
data again and concluded that [no new materials had been found](https://doi.org/10.1103/prxenergy.3.011002).
Many were ordered versions of known disordered crystals. The
[correction](https://pmc.ncbi.nlm.nih.gov/articles/PMC12872444/) of 2026 keeps 36 of 40 reported successes as
made, calls four inconclusive, and says that "new" meant new to the platform.

**GNoME** listed 381,000 stable crystals. Two experts found
["scant evidence for compounds that fulfill the trifecta of novelty, credibility, and utility"](https://pmc.ncbi.nlm.nih.gov/articles/PMC11044265/).
A [learned classifier](https://pmc.ncbi.nlm.nih.gov/articles/PMC12822528/) expects that 80 to 84% of the set
would really be disordered. That is a prediction as well.

**MatterGen** made one of its crystals, TaCr2O6. A
[later paper](https://pubs.rsc.org/mh/article/13/11/5672/1228702/Continued-challenges-in-high-throughput-materials)
says that it is a phase described in 1971, and that it was in the training data. We found no answer by the
authors.

**Routes.** A program that plans a synthesis calls a route solved when
[everything at its start can be bought](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/search/mcts/state.py#L46-L55).
[One benchmark](https://arxiv.org/html/2512.07079) looked inside such routes and found steps in which atoms
appear from nowhere. The best program for "solved" had 73.2%, and matched the known route in 10.0%.

**Mechanisms.** Five methods looked at the reactions of one small peroxide. Together they found
[75, of which 68 were unknown](https://doi.org/10.1021/jacs.7b11009), and nearly every method missed some that
the others had found. All of it was computed. So one search never shows that a list is complete.

## Where false discoveries come from

1. A competitor is missing. A crystal is stable only against the crystals that were
   [on the list](https://github.com/materialsproject/pymatgen-core/blob/be3179ac872dfb8810e55180a5ac9a83fceac12a/src/pymatgen/analysis/phase_diagram.py#L887).
2. Disorder is taken for order.
3. "New" is checked against the program's own database.
4. The error of the energy is larger than the margin that decides.
5. Success is measured by something that ignores chemistry.

Most of these are failures of bookkeeping, and not of physics. Bookkeeping is what Totum is good at.

## Reasons get lost

Programs work out why a candidate fails, and then throw that away.

- RMG's check [returns a reason](https://github.com/ReactionMechanismGenerator/RMG-Py/blob/032e9d20e953158e801f2de897dc5677d65bbccd/rmgpy/constraints.py#L63-L151)
  such as too many carbon atoms. One of its callers
  [drops it](https://github.com/ReactionMechanismGenerator/RMG-Py/blob/032e9d20e953158e801f2de897dc5677d65bbccd/rmgpy/data/kinetics/family.py#L2755-L2759).
- AiZynthFinder writes its rejections
  [to a log for debugging](https://github.com/MolecularAI/aizynthfinder/blob/21ff546d5f22331b078390a2f12dc04defc3f39c/aizynthfinder/search/mcts/node.py#L433-L448).
- YARP does better. It publishes
  [what it missed](https://github.com/Savoie-Research-Group/yarp/blob/d75574dcaff4ab0ab996c489e5138544018057cd/test/integration/RGD1/b2f2_recovery/02_batch_enum/outputs/full/summary.txt):
  it recovers 128,961 of 131,249 known reactions, and it looks into why the others fail.

So an answer such as "nothing else is possible" cannot be checked in any of them. We found no program that
says: here is the list, here are the rules, and here is why each candidate failed.

## Laboratories that choose

[BoTorch](https://github.com/meta-pytorch/botorch), [Ax](https://github.com/meta/Ax), and
[BayBE](https://github.com/emdgroup/baybe) pick the next experiment from a model that knows its doubt. They
find [better conditions](https://www.nature.com/articles/s41586-021-03213-y) within a space that people
define. This is mature, and it needs a laboratory.

Two results of 2026 came from a language model that worked with a robot laboratory and chemists: an
additive that raised yields, and a [short route to a bond between carbons](https://www.molecule.one/posts/near-autonomous-chemical-reaction-discovery-with-gemini-and-maria).
Chemists picked which proposals to run. We know of no repeat by others.

## What Totum should take

1. **A fate for every candidate**, with the reason kept.
2. **An audit of other programs' routes.** Totum reports missing atoms exactly. It could read routes from
   AiZynthFinder or a language model and name the atoms without a source. Patents often leave out what
   everyone knows to add, so the report must say "unaccounted for", and not "false".
3. **Proof that nothing on a list is better.** [`strange_mixtures`](../../../examples/strange_mixtures.totum.py)
   looks for the mixture with the strongest bonds. An exact linear program would also give each element a
   price. Those prices show, for each molecule on the shelf, why it lost.
4. **Complete lists of small molecules**, with a count that is worked out in a second way. Trinorbornane shows
   what a gap in such a list can lead to.
5. **"Undecided" as an answer** when the margin is smaller than the error.
6. **Publish what we miss**, as YARP does.

What we leave: networks that draw molecules, barriers and crystals, large lists (surge writes
[hundreds of thousands in a tenth of a second](https://github.com/StructureGenerator/surge/blob/3f8ad4c9ce96f6eef22ff5f25c30bfbdacc09911/README.md)),
and tuning reaction conditions. Kinds of reactions are now in scope
([ADR 15](../../adr/0015-describe-kinds-of-reactions.md)). Saying what happens in any flask is not, as the
[roadmap](../../../ROADMAP.md) says: average bond energies get even the direction wrong at times.

**The argument against.** Over
[99.9% of the molecules in GDB](https://doi.org/10.2533/chimia.2020.241) are unknown to chemistry. So new
molecules are not scarce at all. What is scarce is knowing which one is worth making, and someone to make it.
