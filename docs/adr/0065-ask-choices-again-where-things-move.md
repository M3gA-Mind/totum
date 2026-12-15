# 65. Ask choices again where things move

- **Status:** Accepted
- **Date:** 2026-12-15

## Context

A word about a motion, such as `lasts` or `reaches`, does not use what is given about something that moves, nor
what it is `above`. Both may be true only at the start. But both could still pick the formula that the motion
follows. This program was accepted, and its certificate passed the second checker:

```python
h, v = unknown("h"), unknown("v")


@theorem
def it_falls_through_the_floor():
    with given(h > 0):
        push = 100 * max(0, -h)
    return reaches([(h, v), (v, push - 10)], start=[h == 1, v == 0], goal=h == -50, within=10)
```

The floor pushes the ball up, and it never gets below -0.56. `max` asked whether `-h > 0`, and `Claim.__bool__`
answered no from `h > 0`, so the push was 0. The certificate says that `v` changes at the rate -10, which is
true of the formula, and the second checker cannot see that the formula is not the program's. A review found
eight such programs: `max` and an `if` in a helper under `given`, the same with `above=0` and no `given`, a start
outside what was given, `encloses`, `lasts`, and `sqrt(1 / x**2)`, which `_root` wrote as `1 / x` by the sign of
`x` that `_inverted` had found under the `given`.

**Where it starts.** Asking whether a comparison is true is the only way that what is given reaches the
formulas. The motion words took what is given out of their proofs, but nothing remembered the answers that had
already made the formulas. It was not caught, as each test of the motion words gave them formulas without a
choice in them.

## Decision

- **Each choice is remembered.** When `Claim.__bool__` answers from a proof, it keeps the claim it showed, with
  where it was asked. So does `_root`, for each sign by which it writes a root.
- **A word about a motion asks again.** Once a word has its rates, it knows what moves. Each choice about what
  moves is asked for its proof again, with what is given about what moves taken out, and with those unknowns in
  `_now.moving`, so that what they are `above` is not used either. For a word with `throughout`, that is given,
  as it holds at every moment. If the proof is not found, the motion is refused with a `ChemError` that names the
  choice and its line, and says what to write instead. There is no way to switch this off.
- **What is no choice.** An answer that only lets the work go on: Totum's own checks that a root or a log has a
  value, an `assert` that holds, and the range of a law that holds. Which is which is read from the code where
  the question was asked. A question asked in Totum's code is a check, but for `agrees`, which gives its answer
  back. In a program, the step of the bytecode that asked is read: an `assert` jumps to an `AssertionError` on
  one side. Anything else is a choice, and so is asking a claim whether it `holds`, or for its `proof`.
- **What stops the work is a choice.** A program can catch the error and go on in another way. For the same
  reason an `assert`, a law's range, or `show` that holds inside a `try` is a choice: the `except` is left out.
  The exception table of each frame of the program up to what runs the claim says whether there is a `try`.
  Totum's own check that holds is not a choice, even inside a `try`: the root or log that it lets be made has
  no value where the check would fail, and a motion does not go there.
- **Taking cases is left as it is.** The side of an `if` that takes cases is not asked again: it is taken, and
  not given, and [cases](../specs/cases.md) says that the `if` picks one formula, once. A choice that rests on
  such a side is asked again, as the side is given on its path.
- **Scope.** A choice in a theorem or an `assert` is kept while it runs, and each run for a path starts again.
  One at the top of a program is kept for the whole program, and a program that `use`s it takes its choices on.
  A theorem that sets a name outside itself, with `global` or `nonlocal`, may hand a chosen formula to another,
  so its choices are kept for the rest of the program too. A program starts with none, and so does each thread.
  Inside a word about a motion nothing is kept, as there it is shown from what holds at every moment.
- **`certificates.py` does not change.** It checks what a proof says about the formulas it is given. Which
  formula a program meant is not in the file.

## Consequences

- The eight programs are refused, each with the choice that made its formula.
- Words about a motion do a little more work, and only for choices that mention what moves.
- A choice is asked again even if the formula it made is not in the motion. So a theorem that chooses by what is
  given about `x`, and then follows a motion of `x` that does not use that formula, is refused. Say the choice
  in a theorem of its own.
- A choice that rests on the side of an `if` that took cases is asked again, as the side is given on that path.
  So `max(x, -x)` on the path where `x >= 0` is refused in a motion of `x`, while writing `x` there is not.

## What is left open

- A theorem that hands a chosen formula to another through a list or an object that it changes is not seen,
  and nor is a helper that remembers its result, as with `functools.cache`: what it chose under `given` in one
  theorem, it gives back in the next. Nothing links a formula to the `if` that picked it, so only the names that
  a theorem sets are. The same gap lets `show` accept something false with no motion at all: a second theorem
  that shows `push_now() == 0` of such a helper, with nothing given, passes. So it needs a fix of its own, for
  every claim and not only for motions, and this record does not make it.
- A `with` whose manager swallows errors, such as `contextlib.suppress(AssertionError)`, is taken to let them
  through, as `given` does. An `assert` that holds inside one is then taken for a check.
- A program can call what Totum keeps to itself, such as `_is_shown`. What it then asks is taken for Totum's own.

## Alternatives

- **Keep what is given, and not use it in the proof.** That is what was there. It cannot see a formula that was
  already made.
- **Refuse every comparison of unknowns that is answered under `given`.** That would refuse every program that
  checks that a root has a value, and every law of gravity under `given(r > 0)`.
- **Mark the formulas themselves.** A root can carry its sign, but `max(x, -x)` gives back `x` itself, and an
  `if` makes no formula at all. So the choice has to be kept beside the formulas.
- **A warning.** A false theorem with a warning is still false.
