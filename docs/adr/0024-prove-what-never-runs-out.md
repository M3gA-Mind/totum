# 24. Prove what never runs out

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

`lasts` shows that a claim in `always`, such as `a > 0`, stays true by rule 2: where the claims are only just true,
the others make it true with room to spare. That fails for most of chemistry and biology. In A + B -> C by mass
action, `a` changes at `-k a b`. Where `a` is only just zero, its change is zero too, and not above it. So `lasts`
refused `a > 0`, and also `a >= 0` in `never_falls`, as `-k a b` is below zero. Yet `a` never reaches zero: it
shrinks more slowly as there is less of it. The same holds of every amount in a reaction network by mass action,
and of each part of the SIR model of an epidemic. Without a rule for it, a program could show that a reaction
keeps its atoms, and not that it never uses up more than there is. Nor could it show that a cup of coffee, cooling
by Newton's law, never gets colder than the room: there the claim is about a gap, `T - room > 0`.

## Decision

- A claim in `always` that one unknown is above zero, such as `a > 0` or `2 a > 0`, may also last in a second
  way. Its change is written as the unknown times a *share*, plus a *rest*: each term with the unknown in it goes
  to the share, divided by the unknown, and the others to the rest. Squares of roots are written out first.
- It lasts if (2a) the rest is at least zero while every claim in `always` is true, and (2b) the share has a value
  even where they are only just true.
- A claim `p > 0` about more than one unknown, such as `T - room > 0`, may last in the same way. No term of its
  change has `p` in it, so a share has to be found. The search for proofs finds it: its change is a polynomial
  over what is above zero, and the polynomial is to be at least `h p` plus parts that are not below zero. As `p`
  is known, `h p` is a sum of numbers times known columns, one for each monomial that `h` may have. So the exact
  linear program that the search already solves finds `h` and the parts at once. These columns, unlike the
  others, may take a number of either sign. `h` has a degree up to that of the change less that of `p`, and no
  more than 120 monomials.
- The search is still not trusted. The code that adds up the parts of a proof also adds `h p`, and compares.
- **Why that is enough.** Until the first time at which a claim in `always` is not true, `a' >= g a`, with `g` the
  share. So `a(t) >= a(0) e^G`, where `G` is the sum of `g` over the time so far. By 2b the share has a value at
  every moment up to and at that time, so it is bounded there and `G` is a number. Then `a` is still above zero at
  that time, and there is no such time. This is the argument of rule 2, with `a(0) e^G > 0` for "room to spare".
- **What is in the share has a rate, or is fixed.** "It has a value at every moment" is not enough to bound it, as
  an unknown without a rate may be another number at each moment. `v = (1 - t)^2` obeys `v' = -d v` with
  `d = 2 / (1 - t)`, and any `d` at the moment 1, where `v` is 0. So an unknown in a share that has no rate is taken
  as fixed, as one in `always` is, and `--evidence` names it. With a rate it changes without a jump, and so it is
  bounded up to any moment. The first version of this rule did not ask for that, here and in the checker, and showed
  `v > 0` for every `d >= 0`. The tries with random motions missed it. It was found while `settles` was tried.
- It is tried only when rule 2 cannot show the claim. The evidence of the theorem does not change: what has to
  be true at the start is the same.
- When `lasts` cannot show a claim in `always`, it now names all of those it cannot show, and not only the first.
  One that cannot be shown may be why another cannot, as a share may rest on another claim.

This is the rule for Darboux inequalities of differential dynamic logic. If `p' >= g p` then `p > 0` is kept,
with `g` any term that has a value (A. Platzer and Y. K. Tan, "Differential Equation Invariance Axiomatization",
J. ACM 67(1), 2020, the rule dbx). There `g` has to be a polynomial. Here it may be divided by what is shown not to
be zero, which 2b asks. Finding `g` as part of one linear program is how searches for sums of squares find
multipliers in general, as in the Positivstellensatz certificates of P. A. Parrilo, "Semidefinite programming
relaxations for semialgebraic problems", Math. Program. 96, 2003. Here the program is linear, as the search uses
no free squares.

## Consequences

- No reactant of A + B -> C runs out, and no part of the SIR model goes below zero, for every rate constant and
  every amount at the start. [`nothing_runs_out.totum.py`](../../examples/nothing_runs_out.totum.py) proves both.
- `lasts([(x, x)], always=[x > 0])` is now shown, as it should be. It was refused before.
- A rest that may be below zero is refused with a case: `x' = -x - 1`, `x' = -sqrt(x)`. So is a share that has no
  value where the unknown is zero: `x' = -x / x^2`, which is `-1 / x`. All of these empty `x` in a finite time.
- The cup of coffee never gets colder than the room, and the gap between two tanks that drain at one rate never
  closes. Where a gap can close, the claim is refused with a case at which it is 0 and falling.
- A claim that holds for another reason, such as `x + 2 > 0` for a point that goes round a circle of radius 1, is
  refused until that reason is said, here as `x^2 + y^2 <= 1` in `never_falls`. A complete method for such claims
  uses higher derivatives (Platzer and Tan, the same paper), and is not part of this.
- One more rule is trusted by the prover. It was tried against random motions of two unknowns with rates of degree
  2 at most, with claims about one unknown and claims about a gap.
  [The spec](../specs/every-case-trust.md#what-you-have-to-trust) has the numbers.
- The second checker, `certificates.py` ([ADR 22](0022-write-proofs-down.md)), checks it too. For each claim settled
  this way, the proof file has the share g, a proof that the change less g times the claim is not below zero, and a
  proof that g has a value where the claims are only just true. The checker works out the change itself. As the
  share is a formula like any other, a share with a root or one over something in it is checked in the same way.
- Each claim shown in this way may be used by those shown after it, and the checker keeps that order. Otherwise one
  share could have a value only because of another claim, whose own share needs the first.

## What we decided against

- **Only exact division.** Dividing the change by `p`, and taking the share if nothing is left, is simpler and
  finds the share of the coffee. But it misses one with a rest, such as a heater that keeps a cup warm, and
  division of polynomials in many unknowns has more than one answer. The linear program finds both.
- **Only one unknown.** That covers amounts, populations, and concentrations. But a gap, such as a temperature
  above that of a room, or a concentration above another across a membrane, is as common, and needs the same rule.
- **A word of its own, such as `stays_positive`.** It would repeat all of `lasts`, and a reader would have to know
  which word to use. A claim in `always` is the same claim either way.
- **Taking `a >= 0` in `never_falls` this way.** `a' >= g a` keeps `a >= 0` too, but a claim in `never_falls` says
  that it does not fall, and this one does. Writing `a > 0` in `always` says what is shown.
