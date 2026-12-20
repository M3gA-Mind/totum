# 69. Choices stay in their claim

- **Status:** Accepted
- **Date:** 2026-12-15

## Context

This program was accepted, and `--evidence` said that its second theorem "rests on nothing but its own numbers":

```python
h = unknown("h")
kept = []


@theorem
def first():
    with given(h > 0):
        kept.append(100 * max(0, -h))
        return show(h > 0)


@theorem
def nothing_ever_pushes():
    return show(kept[0] == 0)
```

That is false for `h = -1`, and `show(100 * max(0, -h) == 0)` alone is refused. The same was so with `global`,
and with a helper under `functools.cache` that takes no argument: it chose 0 under `given` in one theorem, and gave
the 0 back in the next. With a motion, `reaches` then followed a ball through the floor.

**Where it starts.** The answer to a comparison may rest on what is given in the theorem that asks, or on the
side of an `if` that it took ([taking cases](../specs/cases.md)). The formula that is picked carries no trace of
that: the 0 is a plain 0. What is given ends with the theorem, and the formula does not. [ADR 65](0065-ask-choices-again-where-things-move.md)
keeps each choice, but only for the claim that made it, and for the names it sets with `global`. It said that
lists and caches were left open. It was not caught before, as no test handed a formula from one theorem to
another.

## Decision

- **What a claim can reach outside itself is looked at once it makes such a choice.** That is a choice made while
  something is given, one about an unknown that is `above` something, or a side that the claim takes. The look
  starts from the names of the program, the cells, defaults and attributes of the claim's function, and what each
  program that it `use`s defines. It goes through lists, tuples, dicts, sets, the attributes of objects and
  classes, functions with their cells, defaults and attributes, and iterators and generators that were begun. An
  imported module is looked at for the names that it holds. Each place is compared by identity, or by value for a
  number or text, and never with `==`, which on unknowns asks a question. This is `src/totum/prover/outside.py`.
- **It is looked at again when the claim ends.** If something changed, each choice of the claim is asked again
  with nothing given. One that is not shown, or a side that was taken, rested on what ends with the claim. Then
  the claim is refused, with a message that names the choice, what was changed, and what to write instead:

  ```text
  theorem 'first' changed kept[0], outside it, after '- h > 0' was answered no on line 7 of list.totum.py,
  which may pick a formula. That rests on what is given in it, or on a side that it took, and another claim
  has neither. Yet what was changed may hold a formula that it picked. Make each formula in the claim that
  uses it, and change nothing outside a claim that chooses so
  ```

- **A refusal stays.** A program can catch the error and go on. The refusal is kept for the program, which then
  has a problem, cannot be used, and does not run its `@main`.
- **A choice by what is `above` is kept for the program.** It holds in every claim, but not where things move.
  If the claim changed something, its choices are kept, so that each word about a motion asks them again, as
  ADR 65 does. This takes the place of its check for `global` and `nonlocal`, which saw names only.
- **A cache forgets.** A cache of `functools` (`cache`, `lru_cache`) that worked out something new while the
  claim ran is emptied when it ends, and so is a `cached_property` that was set then. The next claim works them
  out again, with what is given there. That refuses nothing, and costs only time.
- **`certificates.py` does not change.** Which formula a program meant is not in the file of proofs.

Why this is enough: whatever the claim leaves for another claim has to be reached from the names of the program,
from its own cells, or from a program that it uses. Anything new that is reached when it ends is reached
through some place that was there before and now holds something else, so that place is seen to change. Before
the first such choice, there was no formula that it picked, and each list or object that the claim had put
outside by then is in the look, so a formula put in it later is seen.

## Consequences

- The programs of the review are refused: the list, `global`, and the cache. Their tests are in
  `tests/test_choices_stay_inside.py`.
- A theorem that takes cases, and changes something outside after the first `if`, is refused: each side rests on
  its path. [Taking cases](../specs/cases.md) had said that this was not caught.
- A theorem that changes what is outside it and makes no such choice is not looked at, and costs nothing more.
  Of the 272 programs of the library and the examples, 56 claims change something outside, nearly all a table
  that remembers numbers worked out once. Not one is refused, and their answers and proofs are as before.
- The look costs time once for each claim that makes such a choice, and twice more for each path of one that
  takes cases. In the library and the examples that is 16 times, in 4 programs, for 0.13 seconds in all, the
  most for `flicker_noise`, 0.11 seconds over 17,515 objects. The whole run took 664 seconds of processor time,
  against 663 without this change.

## What is left open

A program is Python, and can reach what it likes. These are not seen:

- What only an object of Totum holds, such as a list given to a law, or a theorem's `shown` and `evidence`,
  which a program may read. Totum changes its own objects while it works, so they are not looked into. Only the
  functions of the program that they hold are.
- An error that a claim raises and the program catches, with a formula in it, or in the frames of its traceback.
- Objects whose state Python does not show: most of `itertools` but `count`, a text buffer such as `StringIO`,
  and objects written in C. A list inside a module that the program imports, as only its names are looked at.
- A name of a module that starts with `_`, which Python and the standard library change while they work.
- A thread, a file, `gc`, `ctypes`, and the frames of the stack.
- What `with contextlib.suppress(...)` hides from a claim, as in ADR 65.

## Alternatives

- **Run the top of the program again for each theorem.** It would cost a run of the top for each theorem, it
  changes what a program means that builds on what one theorem set, and it does not reach a cache in a program
  that is `use`d, which lives on from one program to the next in one process.
- **Keep a copy of what can be reached, and put it back after each claim.** It needs no refusal, but a copy of a
  generator, a frame, or an object written in C cannot be made, and putting back what an honest theorem changed
  on purpose changes what the program does without a word.
- **Refuse every choice under `given` in a claim that can reach anything that changes.** Nearly every program can.
- **Find the change in the code, as `global` is found.** `kept.append` looks like any call, and a helper can do
  it. Only the objects can say what changed.
- **Refuse a cache too.** Honest helpers remember numbers, as in `examples/proton_thief.totum.py`. Forgetting is
  enough, as the next claim works it out again.
- **Mark the formulas.** As ADR 65 says, `max(x, -x)` gives back `x` itself, and an `if` makes no formula.
