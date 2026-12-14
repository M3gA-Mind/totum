# Where Totum could discover something

Part of [the competitor analysis](README.md). Seven ideas, ranked by the chance of something new, and
what has to exist first. All of this is a proposal. Nothing here is built, apart from the record, the search of idea 2,
and the trials whose numbers are given.

## In short

| # | Idea | Built on | Chance of something new |
| --- | --- | --- | --- |
| 1 | [Invent forces and rules](#1-invent-forces-and-rules), and collect motions unlike any known | `world()`, `moving_bodies.pushes` | best |
| 2 | [Conjectures about molecules as graphs](#2-conjectures-about-molecules-as-graphs), and a hunt for what breaks them | `conjugation` | good, and can be proved |
| 3 | [Maps of where formulas break](#3-maps-of-where-formulas-break) | `@reduction`, `gap` | some |
| 4 | [Seams between laws](#4-seams-between-laws) | `@law(when=...)` | good questions, fewer answers |
| 5 | [Laws from programs that are far apart](#5-laws-from-programs-that-are-far-apart) | the whole library | mostly things found before |
| 6 | [Other constants of nature](#6-other-constants-of-nature) | `hydrogen`, `stars`, `binding` | new maps, and no new physics |
| 7 | [Coincidences between constants](#7-coincidences-between-constants) | `constants` | none, as far as we can tell |

Proposed order: the record, then 2, then 1, with 3 beside them. Idea 2 is quick, and tests the
whole path from a guess to a proof. Idea 1 is the real bet.

## First: the record

**This is built,** as [records of a search](../../specs/records.md). Two things differ from the plan below. Nothing
stops a case that takes too long, so undecided only means that bounds overlap. And a shuffled version may find
something: what holds there too is about the numbers one by one, and not about how they go together.

Every search writes to one shared list, and every candidate ends with one of these:

| Fate | Means |
| --- | --- |
| rejected | it failed, and here is the case that shows it |
| undecided | the bounds overlap, or the time ran out |
| rediscovered | it is known, and here is the source |
| not found in these sources, on this date | we looked, and where |
| survived an attempt to break it | a second search tried to, with this much effort |
| confirmed by someone else | who, and how |

It never says "new". It keeps the failures and the number of tries, since one success among a million tries
means little. A candidate is a small expression and not code, so that it cannot change its judge.

Each idea also writes down two controls before it runs: something known that it must find again, and a shuffled
version in which it must find nothing.

## 1. Invent forces and rules

**This was done once,** for two bodies whose push grows with their distance: see [a search for rhythms under invented forces](../invented-forces/README.md).
It asked how many rhythms a force can give, and did not look at three bodies. What follows is the plan from before.

- **Space.** `pushes(force)` takes any force between two bodies. Change how it falls with distance, let it fade
  out, let some bodies repel, add drag. Change where the bodies start.
- **Interesting.** The bodies return to where they began, stay near that path when nudged, and pass between each
  other in an order that no known orbit has. Pick odd behaviours at random and look for them, as the
  [droplet robot](creativity.md#look-for-results-and-not-for-recipes) did.
- **Judge.** The motion survives `finer(2)` and `finer(4)`, then a second program with more digits. Compare it
  with the catalogues of [orbits](https://arxiv.org/abs/1705.00527).
- **Known already.** Gravity is well searched. So are forces of
  [the Lennard-Jones kind](https://arxiv.org/abs/1606.08760). Whether forces that fade out were searched since
  is the first thing to look up.
- **Scale.** Each start is its own job. A million starts of 10,000 steps would take about 145 days on one core, at
  the speed below, so floats should propose and `world()` confirm.
- **How it fools us.** Steps that are too coarse, near collisions, and the same orbit at another size. And most new
  orbits are new without being important.

The first control works today. This program starts three bodies on the figure-eight, an orbit that was proved to
exist [in 2000](https://arxiv.org/abs/math/0011268):

```python
from totum import *

_bodies = use("moving_bodies")
_forces = use("interacting_bodies")

metre, speed = quantity("1 m"), quantity("1 m/s")
x, y = exact("0.97000436"), exact("-0.24308753")  # where Simo's search puts the first body
u, v = exact("-0.93240737"), exact("-0.86473146")  # how fast the middle one moves


def eight(tick, push):
    def body(a, b, c, d):
        return _bodies.body(quantity("1 kg"), (a * metre, b * metre), (c * speed, d * speed))

    start = world(tick).add("a", body(x, y, -u / 2, -v / 2))
    start = start.add("b", body(-x, -y, -u / 2, -v / 2)).add("c", body(0, 0, u, v))
    return start.let(_bodies.moves, _bodies.pushes(push))


def miss(start, time):
    """How far the bodies are from where they began, at most."""
    end = start.after(time)
    pairs = ((start.a, end.a), (start.b, end.b), (start.c, end.c))
    return max(abs(p - q) for one, two in pairs for p, q in zip(one.place, two.place))


gravity = _forces.gravity(quantity("1 m^3 kg^-1 s^-2"))


@theorem
def three_bodies_chase_each_other_in_an_eight():
    coarse = miss(eight(quantity("20 ms"), gravity), quantity("6.32 s"))
    fine = miss(eight(quantity("2 ms"), gravity), quantity("6.326 s"))
    return coarse < quantity("1 cm") and fine < quantity("0.1 mm")
```

The checker answers `ok (1 theorems; resting 1 on steps in time)` after six seconds. In a trial, the bodies came
back to within 3.8 mm with steps of 10 ms, 0.85 mm with 5 ms, and 0.08 mm with 2 ms, on a path about two metres
wide. Those ends were rounded to whole steps, so part of each miss is the time and not the method.

## 2. Conjectures about molecules as graphs

**This was done once,** for counts of levels: see [a search for laws about flat molecules](../flat-molecules/README.md). An AI wrote
proofs of six laws, which no mathematician has checked, and five claims are open. What follows is the plan from before.

- **Space.** All connected graphs in which each atom has at most three links. These are the skeletons of flat
  carbon molecules, and `conjugation` gives their electron levels. A candidate is an inequality between two or three
  numbers: atoms, links, rings, ends, energy, gap.
- **Interesting.** True for all small graphs, and tighter than every other candidate on at least one.
- **Judge.** A hunt for a counterexample among larger graphs, then a proof by a person or in Lean. Check
  [House of Graphs](https://houseofgraphs.org), [AutoGraphiX](https://gerad.ca/fr/papers/1957/view), and
  the [Encyclopedia of Integer Sequences](https://oeis.org).
- **Scale.** Split by the size of the graph. Agents propose new numbers to compare.
- **How it fools us.** Small graphs agree on many things that are false.

We tried it outside the library, with floats, in two seconds. There are 306 such graphs with 2 to 8 atoms. Of
9,990 candidates, 23 were true up to 6 atoms and said something that the others did not. Adding the graphs with 7
and 8 atoms refuted six, which left 17.

At least three of those 17 are still false. They say that the middle level lies no more than 1 from zero unless
the graph has triangles, ends, or levels at zero. One graph with 14 atoms,
[found by Heawood](https://arxiv.org/html/2502.13139v2), has none of these and a middle level at 1.414. So the hunt for
a counterexample must be aimed, and graphs with much symmetry are the first place to look.

## 3. Maps of where formulas break

- **Space.** Every formula with `@reduction`, tried outside its range. `gap` already works there.
- **Interesting.** The gap jumps, or many cases fall on one curve.
- **Judge.** The gap stays when the simulation is made finer, and a deeper program predicts it.
- **Scale.** One formula for each machine.
- **How it fools us.** It may measure the simulation. And the raw physics may share the mistake.

We measured both sides of that. For 27 molecules in a box of 8 nm at 300 K, the gap of `pressure_of_molecules` grows
as it should when the molecules get larger:

| Width of a molecule | In range | Gap |
| --- | --- | --- |
| 0.4 nm | yes | 1.3% |
| 1.2 nm | no | 14% |
| 1.6 nm | no | 26% |
| 1.9 nm | no | 39% |

`two_body_period` shows nothing of the kind. Its gap is 0.0015% at one distance of the Earth from the Sun, and the
same at three times GM/c², deep inside the range of Einstein. Its raw physics is Newton's too, so it cannot see
Newton fail. **Each reduction should first say which failures its raw physics can see.**

## 4. Seams between laws

- **Space.** Pairs of laws about the same things, where neither applies, or both apply and disagree.
- **Interesting.** A wide seam with no deeper program for it.
- **Judge.** Raw physics where there is some. Otherwise the seam is recorded as open *in Totum*.
- **First try.** `rayleigh` holds for specks much smaller than a wave of light, and `thin_lens` for openings much
  larger. Between them lies a theory from 1908, by Mie, that the library lacks.
- **Scale.** Pairs are independent, and agents can search the literature for each.
- **How it fools us.** Most seams are holes in our library and not in science. They are still a good list of what to
  write next.

## 5. Laws from programs that are far apart

- **Space.** Combine functions of two programs, as long as the units fit, shortest first.
- **Interesting.** Two routes to one number agree, and share few programs on the way.
- **Judge.** Drop what follows from a shared definition. Then change the constants a little: an identity survives, and
  a coincidence does not.
- **First try.** Hide `arrhenius_is_the_boltzmann_factor` in `kinetics`, and see if the search finds it again.
- **Scale.** Split by length and by pairs of programs.
- **How it fools us.** Programs `use` each other, so many agreements are circles.

## 6. Other constants of nature

- **Space.** Other values for the strengths of forces and the masses of particles.
- **Interesting.** An order flips, or something stops existing, such as stars or bound atoms.
- **Judge.** Every law checks its range again with the new values.
- **First try.** How `white_dwarf_limit` moves with the strength of gravity.
- **Scale.** A grid over the constants.
- **How it fools us.** Fitted numbers keep the values of our universe. The energies of nuclei are an example.
- **Needed.** Constants are fixed when a program loads, so there must be a way to set them.

## 7. Coincidences between constants

We tried this one, to have a search that should fail. We multiplied small powers of five measured numbers without
units, such as 1/137 and the mass of the proton over that of the electron. Of 1,562 products, five came within 0.1% of
one of 546 simple numbers.

Then we moved the constants at random, 400 times. On average 7.4 products came as close, and nine out of ten
shifted sets did at least as well as nature. **There is no signal**, and more machines would only find more
coincidences. It is useful as the shuffled control for the others.

## How it scales

1. **Propose anywhere.** Many machines and agents, with any tool and with floats. Each gets its own odd constraint.
2. **Decide in one way.** Totum checks every candidate. It is slow, and it sees only what passed a quick filter.
3. **Write to one record**, with failures, so that no one repeats them.
4. **Try to break it.** Other machines do nothing but look for counterexamples to what was accepted.
5. **Look it up last.** Searching the literature was the [hardest part](https://math.berkeley.edu/~fengt/Erdos.pdf) for
   others. Do it for the few that survive, and name what was searched.

## What the language lacks

| Needed | For |
| --- | --- |
| `@reduction` that draws fresh cases, requires a range, and fails without an answer | 3 |
| A law that says by how much it fails, as it now answers only yes or no | 3, 4 |
| A finder of conserved quantities, from the rates that `@rule` gives | 1 |
| A label for each motion: the order in which bodies pass | 1 |
| A way to set the constants | 6 |

Each needs its own decision, and a new word of the language needs a row in
[the specification](../../specs/language.md).

## Sources

Orbits: [Šuvakov and Dmitrašinović](https://arxiv.org/abs/1303.0181), [Li and Liao](https://arxiv.org/abs/1705.00527),
[Li, Jing, and Liao](https://arxiv.org/abs/1709.04775), and [Chenciner and Montgomery](https://arxiv.org/abs/math/0011268).
We read these as abstracts. Graphs: [the theorem on middle levels](https://arxiv.org/html/2502.13139v2). The trials ran
on 2026-12-10, and only the figure-eight is a Totum program.
