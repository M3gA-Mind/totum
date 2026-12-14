# A search for laws about flat molecules

- **Status:** Done once, on 2026-12-10. Five claims are open.
- **In the language:** the laws are in [`flat_molecules`](../../../src/lib/chemistry/flat_molecules.totum.py), and a small
  version of the search is [`counting_levels`](../../../examples/counting_levels.totum.py), with its
  [record](../../../examples/counting_levels.jsonl)

This is idea 2 of [where Totum could discover something](../competitors/directions.md#2-conjectures-about-molecules-as-graphs):
let a program guess laws about flat carbon molecules, hunt for what breaks them, and prove what is left.

## Conclusions

1. **It found laws that have proofs, and that we did not find anywhere.** An AI agent, Claude, ran the search and wrote the proofs. No mathematician
   has read them, and no proof checker has. The clearest one: in a molecule in one piece with `m` links, at
   most `(m + 1) / 3` levels lie above 1, beyond the empty level of a double bond. It holds for any number of links to each
   atom. We cannot say that it is new, only where we looked.
2. **Small molecules mislead, again.** Guesses that held for more than a million molecules were false.
3. **The hunt decides more than the guessing.** Of 2,687 guesses that were true up to 14 atoms, 714 fell in the first
   forty seconds, to molecules that were larger or chosen for being odd.
4. **Our own proofs needed a second look.** Two were wrong at first, for laws that are true. Two more AI agents
   then looked for faults. They found no step that fails, and corrected reasons and what we had said about earlier work.

## What is counted

`conjugation` gives a molecule one level for each atom, in units of the step between neighbours. A lone atom has its level at 0, and a
double bond has -1 and 1. So we count levels that are high (above 1), low (below -1), weak (between), or at zero. Counts are whole
numbers, so each guess is decided exactly, where a guess about energies can depend on the last digit.

## The laws

`links`, `atoms`, and `bonds`, the most double bonds that can be drawn, are counts too.

| Law | Holds for | Proof | Found elsewhere |
| --- | --- | --- | --- |
| `3 * high <= links + 1` | any molecule in one piece | [1](proofs.md#1-3--high--m--1-for-every-molecule-in-one-piece) | no |
| `weak + bonds <= links + 1` | any molecule in one piece | [2](proofs.md#2-weak--bonds--m--1-for-every-molecule-in-one-piece) | no |
| `2 * weak <= links + 2` | in one piece, at most 3 links each | [3](proofs.md#3-2--weak--m--2-in-one-piece-with-at-most-three-links-for-each-atom) | no |
| `3 * zero <= links + 3` | in one piece, at most 3 links each | [4](proofs.md#4-3--zero--m--3-in-one-piece-with-at-most-three-links-for-each-atom) | for trees, and a weaker one for all |
| `2 * zero + bonds <= links + 2` | in one piece, at most 3 links each | [5](proofs.md#5-2--zero--bonds--m--2-in-one-piece-with-at-most-three-links-for-each-atom) | for trees |
| `high <= bonds`, `low <= bonds` | at most 3 links each | [6](proofs.md#6-high--bonds-and-low--bonds-with-at-most-three-links-for-each-atom), from a theorem of 2025 | no |

Each bound is reached by some molecule, so no number in it can be lowered. "No" means that about ten searches with two web search engines on
2026-12-10, and a few more by a second agent, did not show it. A library may well have it, perhaps in other words. The proofs are short, and someone who works on
such levels might call them exercises.

What they say about chemistry is modest. They bound how many electrons a flat molecule can hold loosely, whatever its
shape. They are exact about the model of Hückel, and that is a rough model of a molecule.

## What is open

These five held through all of the hunt. They may be false.

| Claim, for 2 or more atoms in one piece, with at most 3 links each | What we know |
| --- | --- |
| `zero <= bonds + 1` | true if `links <= 3 * bonds + 1`, from law 5 |
| `3 * weak <= atoms + 2 * bonds` | false for one atom alone |
| `links <= 3 * bonds + high` | nothing |
| `links <= 3 * bonds + low` | nothing |
| `links <= 3 * bonds + weak` | nothing |

## How it was done

1. **List.** `geng` from [nauty](https://pallini.di.uniroma1.it) gave every way to link 2 to 14 atoms in one piece, with at most three
   links for each: 358,890 molecules.
2. **Measure.** For each, 26 numbers such as atoms, links, ends, small rings, double bonds, and levels in some range.
3. **Guess.** Take one count of levels and two or three other numbers. Each molecule is a point. The flat faces around the cloud of
   points are the strongest laws of that shape that hold for all of them, so nothing has to be guessed one by one. 3,528 such
   choices gave 2,687 faces with small whole numbers that are exact at six or more sizes.
4. **Break.** All molecules with 15 atoms, those of 18 with three links each, trees to 18 atoms, famous graphs and changes of them, and 9,600 made at
   random. This broke 714.
5. **Drop what follows.** A linear program dropped each law that is a sum of known ones and of simpler survivors. That left 716.
6. **Break again.** All 4,101,318 molecules with 16 atoms and all with 20 atoms and three links each, then three climbs for each law: programs that change one link at a time
   and keep what comes closer to breaking it. This broke 97. The 215 shortest of the rest went on to all 16,996,157 molecules with 17 atoms, all with 22 atoms and three
   links each, trees of 21, and 30 more
   climbs. The five open claims had a run of their own: the same molecules, all 7,319,447 with 22 atoms and three links
   each, trees of 22, and 150 climbs.
7. **Prove.** The agent tried the shortest, and stopped after six laws. About 200 others are left. Nobody tried to prove them, or looked them
   up, and some follow from the six.

The first four steps used floats, and they only propose. Totum counts levels exactly, on 54 molecules in the record and 50 in the
library. The programs for the large search are not in this repository, since they need numpy and nauty. Steps 1 to 5 take a few
minutes on a large machine.

## How it fooled us

| Guess | Held for | Broken by |
| --- | --- | --- |
| `links <= zero + 3 * bonds + 1` | all 1,375,630 molecules with 2 to 15 atoms | 3 of the 4,101,318 with 16 |
| `3 * low <= links + 1` | all with 2 to 6 atoms | a ring of seven |
| `weak <= bonds + 1` | all with 2 to 8 atoms | one with nine |
| `links <= zero + 3 * bonds + 2` | all with 2 to 17 atoms | one with 22 |
| `3 * weak <= atoms + 2 * bonds` | all with 2 or more atoms so far | an atom alone, which our list had left out |

We nearly published the second one. A draft listed it as proved, because the same law is true for levels on the other side and for every
small molecule. The proof did not cover it, and comparing with the full list showed that.

Of 192 guesses that the small program makes, 100 still hold there. Only those named on this page went through the hunt. **The others
should be read as not broken yet.**

## What was known

- The middle levels of every such molecule but Heawood's graph lie from -1 to 1: [Acharya, Jeter, and Jiang
  2025](https://arxiv.org/abs/2502.13139), after a conjecture of Fowler and Pisanski. Law 6 rests on it.
- Molecules with three links on each atom and no weak level at all are [all known](https://arxiv.org/html/2409.02678v1).
- In one piece, with at most `d` links for each atom, the levels at zero are at most `((d - 2) * atoms + 2) / (d - 1)`: [Wang and Guo
  2019](https://doi.org/10.1016/j.laa.2019.09.007). For three links that is `atoms / 2 + 1`. Law 4 gives the same if all atoms have three links, and less when enough have fewer.
- For trees, laws 4 and 5 both follow from a result of [Fiorini, Gutman, and Sciriha 2005](https://doi.org/10.1016/j.laa.2004.10.024). What we did not find is the same for
  molecules with rings.
- The count of levels above or below zero differs from the most double bonds by at most the number of rings: [Fan and Wang
  2014](https://arxiv.org/abs/1409.5328).
- No level of a tree with more than 6 atoms, apart from those at 0, 1, and -1, is repeated for more than a third of the atoms: [Rowlinson
  2010](https://doi.org/10.1016/j.laa.2010.01.003). Law 1 counts all levels above 1 in a tree together, and has the same third.
- How few double bonds such a molecule can have was settled by [Haxell and Scott 2014](https://arxiv.org/abs/1406.7227). The search found laws of that kind too. We did not pursue
  them.

## What to do next

- Have a mathematician who works on the levels of graphs read the [proofs](proofs.md), or write them in Lean. Until then, trust the laws as far as they were tested.
- Try the five open claims, `zero <= bonds + 1` first.
- The record has no word for "proved". It says `not found` for these laws, and this page has the proofs. If more searches end in proofs, it
  should have one.
