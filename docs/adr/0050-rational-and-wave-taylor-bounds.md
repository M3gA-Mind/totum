# 50. The mean value theorem and Taylor bounds for quotients, roots, and waves

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

[ADR 38](0038-intervals-and-taylor-bounds.md) gave `increases`, `mean_value`, and `taylor_bound` for polynomials.
It left "a rational function, with a proof that its denominator is not zero on the interval" and the elementary
functions for later. The three-body leaves need exactly these:

- the chord of the sine: `sin e >= 2 e / pi` on `[0, pi / 2]`, and `|sin a - sin b| <= |a - b|` from `|cos| <= 1`;
- the Taylor remainder of `1 / |x|` along a segment, whose second derivative is `(3 (x.q)^2 - |x|^2 |q|^2) / |x|^5`,
  with `|x|` a root of a polynomial in components that is above zero on the segment;
- the mean value inequality of a function of several unknowns, along the segment between two points.

A feature that is a polynomial only was tried against these leaves and did not fit. The exact waves
([ADR 34](0034-exact-waves-at-a-symbolic-angle.md)) already have the chain rule, and `_change` in the checker already
has the rate of a root and of one over something, for flows. What was missing is the claim that such an atom has a
value, and is differentiable, at each point of the interval.

Earlier drafts of other rules accepted false statements, and only review found it. So the argument is part of the decision.

## Decision

**One step is widened, and nothing else is added to the checker.** The step `increases` ([ADR 38](0038-intervals-and-taylor-bounds.md))
may now be about a formula `P` made of unknowns, the exact `pi`, sines, cosines, roots, and one over something. The
checker asks, besides all that it asked:

1. Every atom that `P` is made of, at any depth, is of one of those kinds. A floor, a whole number, a whole turn, a
   least, and an integral are refused.
2. In the proof inside, which is for any number `t` from `start` to `end`, every atom of `P` and every atom that
   `_change` needs for the rate has a value. An atom has a value there only if a step `exists` showed it. That step
   needs the formula under a root not below zero, and the formula under a line not zero. The rate of a root has one
   over the root, so for a root the proof has to show the root is not zero, and so that what is under it is above zero.
3. The two ends of `P` are written by the checker. Each atom that is about the runner is replaced by the atom of the same
   kind and of the formula with the end put in, which has to be an atom already in the list. At a known angle a wave
   is its exact value, and one over a number is that number's inverse. Nothing is read from the file.
4. Every atom of the claim that is added has a value outside, where the ends are.

In Python, `intervals.py` changes in three ways. They are only help to find a proof, and the checker re-verifies each.

- `increases`, `mean_value`, `taylor_bound` take such a formula, and the ends may have `pi_angle`.
- A formula is written for one `u`, and the language does not let it divide by what could be zero. `taylor_bound` writes
  the formulas of each order at the runner, with `at <= runner <= end` taken for true for the writing only. The user
  writes `with given(u >= a, u <= b): f = 1 / u` for the same reason. This given is not carried into the claim: the
  proof of the rate begins with the two facts of the runner and what is given outside that says nothing of the runner,
  as before. If it is not shown there that `u` is above zero, the claim is refused.
- An item of `using` for `taylor_bound` may be a function of the runner: each order has a runner of its own. Its claim
  is called for each, shown inside, and taken for true for the writing only. At the end of the whole bound it is
  taken for the writing too, and the claim that has that end is refused, where `P(end) > 0` is not shown.
- `along_segment(f, over, start, end, by=t)` is `f` at the point `start + t (end - start)`. Then `mean_value` from 0 to 1 is
  the mean value inequality of `f` between two points. It is sugar: the claim is about a formula of one unknown.

## Why it is sound

Fix every number but the runner. Let `G(t)` be `P` with the runner `t`. Each atom of `P` is a function of `t`:

- an unknown that is not the runner is a constant, and the runner is `t`;
- a sine or a cosine of an angle that is such a formula is smooth wherever its angle is, and its derivative is the
  other wave times the derivative of the angle (`_change` gives this);
- one over `D(t)` is smooth where `D(t)` is not zero, with derivative `-D'/D^2`;
- a root is the root that is not below zero (the step `exists` adds that), and it is smooth where `D(t)` is above zero,
  with derivative `D' / (2 root)`. The rate has one over the root, so that is in the proof, which shows `root != 0`.

The proof inside is for each `t` with `start <= t <= end` and only from facts that do not change with the runner
(`import` refuses a fact about it, also inside a root, below a line, or in an integral's value, and `given` is refused
inside). So at each such `t`, each atom has a value, and `G` is a composition of polynomials and these functions, which
is continuous on the closed interval and differentiable on its inside. By the chain rule its derivative is the rate
that `_change` writes, and the proof shows the rate is not below zero there. So `G(end) >= G(start)`, the mean value
theorem. The step adds the same, written in atoms at the two ends. As the atom at an end is the atom of the same kind
and of the same formula, its value is that of the function there. The check that each has a value outside is needed:
the proof inside is for any `t`, but the atoms at the ends are other atoms of the list.

The old false claim, `u >= 0` given with `u^2` from -2 to 1, fails as before. A new one: `1 / u` from -1 to 1, with `u > 0`
given for writing `1 / u`. The proof of the rate has `-1 <= u <= 1` only, so it cannot show `exists` for one over `u`,
and the rate `1 / u^2` has no value. The checker refuses it: there is a test for the prover, and one for the checker
with the file written by hand.

`taylor_bound` needs nothing more than before: each claim is a chain of the step, and the argument of ADR 38 is the
same for the formula, as the derivatives of the remainder are the same chain rule. The facts taken for writing are not
in the file.

## Consequences

- `|sin a - sin b| <= |a - b|`, Taylor bounds for the sine and cosine, the second-order remainder of `1 / |x|` along a
  segment, and the mean value inequality for a quotient or a root of a polynomial are shown, and checked again.
- `sin e >= 2 e / pi` on `[0, pi / 2]` is shown with `3 < pi < 16/5` given. Chemlean has no rule for the value of pi:
  the exact angle `pi` has the values of its waves and nothing else. That `pi` is in that range is a fact of numbers, not
  of this rule, and it is the only thing that the theorem rests on that is not shown.
- A root is refused at a point where it is zero, though a root does not fall there. The rate has no value.
- The search does not find a bound on a quotient of roots by itself. For `g(t) = 1 / sqrt(a + 2 b t + c t^2)`, the
  Lipschitz bound `|g'| <= r / (R - s r)^2` was shown only after the steps (`Q >= R - t r`, `r Q -+ (b + c t) >= 0`,
  `r (1 / D^2 - 1 / Q^2) >= 0`) were written as claims in `using`; the search then took about three minutes. Each such step
  is shown inside, so a wrong step is refused, and a step left out makes the search fail, not the claim false.

## What we decided against

- **Taking the denominator as above zero.** The proof inside shows it, for each `t`. A claim is refused where it cannot.
- **A bound `M` for the rate that is read from the formula.** As in ADR 38, it is shown, not taken.
- **A rule for `exp` and `log`.** Not here. Each has the same shape, and needs its own atom.
- **Waves of a sum of angles at an end.** `sin(a + b)` is written by the prover as a sum of products of single waves.
  The checker does not know that law. An end whose wave is not an atom in the list is refused, as 3 says. Write the
  end as an angle that is one term, or use `pi_angle / 2`.
  The prover now refuses it too, when the formula has a wave, a root or a division: an end of more than one term is
  refused when the interval is made, so the prover and the checker agree (found in review: the prover alone accepted it).
- **Putting a given about the runner into the proof.** It would be true of the one value only.

## Left for later

- A strict form: `f' > 0` and `start < end` give `f(end) > f(start)`.
- `exp` and `log`. Done in [ADR 56](0056-one-step-for-every-function-with-a-rate.md).
- An end that is a sum of angles, with the addition law in the checker. Done for waves in
  [ADR 53](0053-a-wave-of-a-multiple-is-made-of-the-waves-of-the-angle.md).
