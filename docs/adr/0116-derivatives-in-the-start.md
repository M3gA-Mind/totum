# 116. Derivatives in the start

- **Status:** Accepted
- **Date:** 2026-12-22

## Context

How much does a pendulum's angle at time 5 change if it is let go a little higher? That is the derivative of the
state at a time in the start, along a direction d. With x' = f(x) it obeys the first variational equations,
v' = Df(x) v from v = d. These are ordinary rates, so a program could write them out with `change` and prove claims
about v with `lasts` and `joined`. But the words then said only "z changes at the rate -u * cos(q)". Nothing said
that u is a derivative, so a reader had to work the rates out again, and a mistyped rate proved a true claim about
other numbers.

## Decision

- **A word `tangent(rates, along=[(x, dx), ...], direction=[...])`.** It gives a `Motion` with the rates and, for
  each pair, the rate of `dx`: how x's rate changes when each tracked y changes at `dy`, by the chain rule. Any word
  takes it as rates.
- **`joined` gives it its meaning.** It puts `dx == d` in `start`, takes each unknown of the rates without a rate as
  fixed, and writes `tangent`, a list of `[x, dx, d]`, in its statement. Its words say, after the start:

  ```text
  so, at each moment, dx, dv are how x, v change with their start along (1, 0): the derivatives of x, v, at the same time after the start, as the start moves along (1, 0) from where it is, with all else as it was
  ```

- **The second checker differentiates the rates again** (`certificates/tangents.py`). With B the unknowns that move
  and are not tangents, X those with a pair, and O the rest of B, it asks:
  - no rate of B leans on a tangent, and each unknown in those rates moves or is fixed;
  - every rate, the tangents' too, is made of smooth atoms only (`_is_smooth`: no floor, least, integral or field),
    so a rate needs each atom in it to have a value;
  - no rate of O leans on X;
  - the rate of each dx less `_change` of x's rate along the tangents vanishes;
  - each atom that this, and the derivative of each rate of B along each unknown of B, needs (one over a root, one
    over what a log is of, the other wave, Gamma') is in the rates of B, at any depth, or has a value whatever is
    true, and so is every atom of the tangents' rates;
  - `start` has `dx - d == 0`, with d made of fixed unknowns that are not limits.

**Why it is sound.** Let U be the states where every atom of the rates of B has a value. The atoms that the
derivatives need have one there too. On U the rates of B are C^1: each atom is smooth on an open set where it and
what it needs have a value, and a root is smooth where what it is of is above zero, which one over the root having a
value says, whenever B moves what it is of. A motion of B obeys its rates only where they have a value, so it stays
in U. It is then the only one from its start, and the flow is C^1 in the start (Hartman, *Ordinary Differential
Equations*, chapter V, theorem 3.1). Its derivative along d solves w' = Df w from d. As O does not lean on X, w is 0
on O, so on X it solves the equation that the tangents obey, from the same start. That equation is linear, with a
matrix that has a value and is continuous wherever the rates of B have a value, so it has one solution, and that goes
on as long as the motion of B. So the tangents are that derivative, and the motion of B and the tangents goes on
exactly as long as the motion of B: the words are about the motion of x itself.

The cost of the last point: a rate with a root, a log, atan or Gamma of what moves has to have what its derivative
divides by in the motion's own rates. `sqrt(1 + x**2)` is refused, and `(1 + x**2) / sqrt(1 + x**2)` is taken. A rate
with `1 / sqrt(x**2 + 1)**3`, as a pull of `1/r^2` has, already has it.

Decided against:

- **Only checking the rates in the prover**, as `change` does. The second checker would then print a claim that it
  did not check.
- **A rule of its own.** The tangent motion is a motion, and `lasts` and `joined` already prove claims about it.
  Only its meaning was missing, and that is one field and one check.
- **Leaving every unknown that moves to be tracked.** A clock would need a tangent that is always 0. An unknown
  without a pair is allowed if it does not lean on one with a pair, and then it is not moved.
- **Asking that a direction has a value.** It is made of fixed numbers, and may be `1 / a`. Where it has no value,
  no state meets the start, so a `joined` or a `goes` says nothing there, and the words print the start as it is. A
  method has to stop there too: its place is shown from what is given, and takes the start only once it has a value
  ([ADR 115](0115-methods-that-follow-the-motion.md)).

## What is not done

- **Higher orders.** `tangent` takes a named `motion` or a `Tangent`, so a tangent of a tangent motion is allowed,
  and its words say only that the outer pairs are first derivatives of the bigger state. Words for second
  derivatives are not done.
- **Moments that move with the start.** At a return or a first hit, the time moves with the start, and the
  derivative of the state there adds the rate times how the moment moves. The words hold the time.
- **Other rules.** `encloses` (a derivative at one time, by boxes) would need the same check and words. `lasts`
  has no exact start. `tells` and `goes` take a tangent as `joined` does (added later): the start says where each
  tangent begins, the second checker asks `_check_tangent` when it reads the statement, as all it needs is the rates,
  `fixed` and the start, and the words say what the tangents are after the start. The joined that shows an answer
  or a way needs no tangent, as its claims are shown by its links.
- **Rates that are not smooth** (a field is taken since
  [ADR 138](0138-fields-in-the-rates-of-derivatives-in-the-start.md)), and a root, log, atan or Gamma of an unknown
  without a pair, whose derivative along it the rates do not have, even where the flow is differentiable, such as
  x' = x sqrt(t).
- **A tangent whose motion ends before x's.** It is refused, though the claim would still be true while both go on:
  `x' = 2 - sqrt(x**2)` from -1 has `dx' = -x dx / sqrt(x**2)`, which ends at x = 0, where x goes on.
- **Size.** The tangent rates of n unknowns have about n^2 terms. Nothing writes the Jacobian once.
- **Derivatives in a parameter.** Make it an unknown with rate 0, and give it a pair.
- **Whole numbers in the rates.** `_is_smooth` refuses a whole number, so a rate such as `-n**2 * x` with a whole n
  has no tangent yet. It would be sound, as a whole number of a motion is fixed (ADR 108) and has no rate, but it is
  not argued for here. A direction may be made of a whole number: it is fixed, as each whole number of a motion is.
