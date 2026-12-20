# 67. A theorem has to show what it speaks of

- **Status:** Accepted
- **Date:** 2026-12-15

## Context

A theorem passes if it returns `True`. A claim about unknowns is shown when it is asked for, by `show`, by a
comparison that is asked whether it is true, or by a word such as `lasts`. Nothing asked that one was. So these
passed, and `totum --evidence` said of each that it "rests on nothing but its own numbers":

```python
x, y = unknown("x"), unknown("y")


@theorem
def two_numbers_are_never_the_same():
    return x is not y


@theorem
def all_of_nothing():
    return all(show(q > 5) for q in [])
```

The first is true of two Python objects, and says nothing of two numbers: it is false for `x = y = 0`. The second
is true of an empty list. A reader who trusts the name of a theorem, and its evidence, is misled by both.

## Decision

**A theorem that speaks of unknowns, and shows nothing on any way through it, is refused.** It speaks of unknowns
if its code, or a function of the program that it calls, three calls down at most, reads a name that holds an
unknown, a claim, a list, tuple, set, or dict of them, or one of the words that prove: `show`, `lasts`,
`happens`, `hits`, `settles`, `reaches`, `encloses`, `joined`, `repeats`, `comes_back`, `gronwall`, `lift_angle`,
`for_each_n`, `increases`, `mean_value`, `taylor_bound`, `geometric_sum`, and `power_series_tail`. It shows
nothing if no proof was kept while it ran, on any path. The code is read, and not run, so `x is not y` speaks of
`x` and `y` though it makes no claim, and the generator above speaks of `show` though it never calls it.

The message is "theorem 'two_numbers_are_never_the_same' speaks of unknowns, or of a word that proves, but shows
nothing: no claim about unknowns was shown on any way through it. Show one, as in `return show(x != y)`, or say it
with numbers".

This is `_speaks_of_unknowns` in `language/theorems.py`. `certificates.py` does not change: a theorem that shows nothing
writes nothing for it to check.

## What it was tried on

Each theorem that showed nothing was counted, by running every program with a probe, before the rule:

| Programs | Theorems that showed nothing | Of those, the rule refuses |
| --- | --- | --- |
| `src/lib` and `examples` | 3645 | 0 |
| the programs in the docs | 748 | 0 |
| the programs in 29 files of tests | 1248 | 1 |

All the others name no unknown and no word that proves: they compare exact numbers, masses, or what a search
gave back, such as `kept`. The one in the tests made `1 / c` inside a `given` and returned `True`, to have a
start for another theorem. It now shows `1 / c > 0` there. A first version of the rule also refused
`operators_on_different_particles_commute` in `foundations/matrices`, as a function that it calls has a local
function called `joined`, which was looked up as the word. Local names are no longer looked up.

## Consequences

- A theorem with no unknowns is as before, and so is one that showed something on at least one path. A path that
  ends with `return True` is still marked in the evidence, as in [taking cases](../specs/cases.md).
- A theorem that only uses another, as in `return lemma()`, reads a theorem and not an unknown, so it passes. It
  rests on what that one showed.
- A comparison such as `x - x == 0` comes out as a plain truth, but it is still shown, so it counts.
- The rule reads names. An unknown that a theorem reaches only through an attribute, as in `state.x is not
  state.y`, or through a function of a library that it uses, is not seen. Such a theorem still passes, and its
  evidence still says that it rests on nothing but its own numbers.

## Alternatives

- **Only say so in the evidence.** "shows nothing" in place of "rests on nothing but its own numbers" would be
  honest, but a theorem would still pass, and the `ok` line would count it. A reader who does not ask for the
  evidence would not see it. No honest theorem was found that the rule refuses, so the stronger rule costs nothing.
- **Watch the arithmetic of unknowns as it runs.** `x is not y` does none, so it would not be seen.
- **Refuse any theorem that shows nothing.** Most theorems compare exact numbers, and show nothing for every
  case. They are honest.
