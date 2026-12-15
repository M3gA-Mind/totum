---
description: The rules that say what each proof in the file must show, and the words that have no rule of their own.
---

# The rules of a proof file

This page is part of [the proof file](../certificates.md). Read it to see what a checker has to ask of each kind of
theorem. Each theorem names a `rule`, which says what has to be shown.
The checker works out the rates of change itself.

## Given facts

Something given as `!=` is used through its `square`. Something given as `==`, say `e == 0`, may be multiplied by
any monomial `m`, of either sign. That is written as a `sum` with two parts, `e (m + 1)^2 / 4` and
`(-e) (m - 1)^2 / 4`, which add up to `e m`. So neither needs a step of its own.

## The rules

| Rule | What is shown |
| --- | --- |
| `numbers` | each claim, from what is given |
| `cases` | one claim twice: once with `on` given too, and once with its other side. `on` is a comparison whose formula has a value where the rest is given |
| `lasts` | that each claim with `>=` does not fall, and that each with `>` is not lost when it is only just true. Each claim of `always` after those of `start` follows from them at each moment. For each of its `events`, that each claim of `start` is true of what the event makes of a state in which they are, with its `when` |
| `happens` | that the count is not below zero, and falls at a fixed rate above zero, until the goal is met |
| `hits` | that the rise is above zero, that the level rises at least so fast while it is below zero, and that it has a value without that. The checker makes `start` and `goal` itself from the level, the rise, and the clock |
| `settles` | that the formula is never beyond its `bound`, and that it never turns back, with `falls` for which way it goes. The `margin` has to be above 0, and it and the limit may be in nothing that is assumed |
| [`each_n`](../each-n.md) | each claim of `always` from `given`, `each`, and `large`, with no unknown of `varies` in `given` or `always`. Each claim of `large` is `grows * a + b >= 0`, with `a` and `b` of unknowns outside `varies`, and `a > 0` among `given`, or a constant above 0 |
| `repeats` | each claim for what the unknowns start at, and for what one step makes of them |
| `joined` | that each theorem speaks of this motion, and that what it needs is true at that moment |
| `reaches` | that no motion from the box can leave a tube, step by step, and that the goal is true at the end |
| `comes_back` | that a statement before it, about the same motion, says that each unknown but a clock is at a later moment what it was at the start. It reads no proof. See [going round](../rounds.md) |
| `encloses` | that from an exact start there is one motion, for the `time`, that is in each step's box, and that `goal` is true at the end and `always` throughout. See [boxes](../flows.md) |

The checker works out the other side of `on` itself: of `>` it is `<=`, of `>=` it is `<`, and `==` and `!=` are
each the other's. A number is on one side or the other, so the two are every case. The file does not say which
paths a theorem took at an `if`. It has what each path showed, with the sides of the path given.

Why each rule is enough:

- the general rules, in [proofs for every case](../every-case.md),
- `cases`, in [taking cases](../cases.md),
- `reaches`, in [following motions](../orbits.md),
- `encloses`, in [boxes](../flows.md),
- `comes_back`, in [going round](../rounds.md).

`reaches` has tubes in place of steps. `many`, `most`, and `bits` say how many places and errors there are, which
powers are kept, and that all numbers are whole multiples of 1 / 2^`bits`. Each of its `steps` has its `time`, a
tube for each atom, how much each may `grow`, and how the errors are `turned` from the step before. A tube is a list
of terms and a width. A term has a power of time, then one for each place and error. `when` is the time in the last
step at which an equality comes true.

A motion may also have `gaps`, with three lists. `each` has sums of unknowns, such as x - y, numbered after all atoms.
`rates` has how fast each atom changes, and `of` what each root is of or each one over something is over, both written
with those gaps. The tube of a gap is worked out from the tubes of its unknowns. Putting every gap back has to give
the formulas that the checker works out itself, so `gaps` says nothing new. It makes bounds narrower where two
unknowns are close. Without `gaps`, the formulas are taken as they are.

## In proportion to itself

In `lasts`, the proof of a claim `p > 0` may be `{"lasts": [">", p], "share": g, "rest": steps, "value": steps}`
instead of a list of steps. Then:

- `rest` has to show that the change of `p`, less `g p`, is not below zero, from what is true while every claim of
  `start` is.
- `value` has to give each atom of `g` a value, from what is true where they are only just true. That is the rule of
  [what never runs out](../every-case/never-runs-out.md). Without `value`, `x' = -1` would pass with the share
  `-1 / x`, and `x` reaches 0.
- Each unknown in `g` has a rate or is in `fixed`, as one that may be any number at each moment could grow without
  bound.
- The proofs of claims with `>` come in the order in which they were shown. Each may take those before it for true
  at that moment, but not those after it, so that no two lean on each other.

## Limits

`limits` has a pair for each unknown that stands for where something settles: the atom, and the formula that
settles there. Only `settles` and `joined` may have it. In `joined`, each has to come from a statement before it,
for the same formula. Such an unknown has no bound, and is not in the rates. Until the link that shows that it is
there, no proof may use what is taken for true of it.

So `w is where v settles`, as the checker prints it, is part of what is said: the theorem is not about any other
`w`. If a theorem shows several things, each is printed by itself, and `w` in one may be another number than `w` in
the next. The prover refuses such a theorem.

## One induction that rests on another

A `kept` step names, for each atom of the earlier statement, the unknown here that it is. The checker asks that each
unknown that changes there changes here, from the same start by the same step, and that what is fixed there is fixed
here. Then it works out the claim at the start, now, or next by itself.

`given` are the facts that show what the earlier one was given, and `each`, at a step, what it takes at every step.
All of those have to come before the first `kept` fact of the proof, so that none rests on what is kept. Only an
earlier statement whose steps and claims are polynomials in unknowns can be kept. See
[one induction that rests on others](../every-case/steps.md#one-induction-that-rests-on-others).

## A motion that goes round

A `comes_back` statement has `back`: the number of a statement before it, which says that something is so at a
later moment. No other rule may have that field. It has no proofs. The checker finds each of its unknowns by name
in that statement, and asks that the two have the same rates, that this one takes for true all that the other does,
and that its `goal` has nothing that the other does not show. The rest it asks of the statement itself: a clock, a
start that is one place, and a goal that is that place again. [Going round](../rounds.md) says why that is enough.

## Words with no rule of their own

- `geometric_sum` and `power_series_tail` write a `repeats`, with the steps and the claims named, and the checker
  takes it as that. [How they are built](../series.md).
- `gronwall` writes a `lasts` with the rates `E' = K E` and `W' = c E`, so the checker works out their changes, and
  prints them: `E changes at the rate E * K`. [How it is built](../growth.md).
- `lift_angle` writes a `lasts` in which the angle changes at `(x z' - z x') / (x^2 + z^2)`. Its `never_falls`
  has both sides of `cos(a - theta) - 1` and `sin(a - theta)` as formulas of the point and the waves of the angle.
  The checker works out their change itself, as 0, and asks for the circle and the square of the root. See
  [the angle of a point](../angle-lift.md).
