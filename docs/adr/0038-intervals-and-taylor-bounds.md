# 38. A polynomial that does not fall on an interval, and what follows from it

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

The three-body work in `three-body-problem` cites the mean value theorem and Taylor remainders in 35 files. The
normal-form error terms of the H leaves are Taylor remainders. The K3, K4, and K7 steps that need the mean value
theorem are read-only joins today, as the language has no rule for it.

The language has the fundamental theorem for a polynomial ([ADR 33](0033-definite-integrals-and-ftc.md)), but
it gives an integral an equality and no order. An integral has no rule that a larger integrand gives a larger
integral. And it has no way to say "for each `u` between `a` and `b`" inside a proof: a proof is about one
state, and what is given is true of the one `u` of that state.

Two earlier drafts of other rules accepted false statements, and only a review found it. So the soundness
argument below is part of the decision.

## Decision

One new step in the checker, and the rest is built on it in Python, where the checker re-verifies it.

**The step.** `increases`, with the unknown `by` that runs, the ends `start` and `end`, a polynomial `F` in
unknowns, the fact that `start <= end`, and a proof of the rate. The checker works out the rate itself: the
change of `F` by `by`, at the rate 1. The proof of the rate is a run of its own, which begins with two facts,
that `by - start >= 0` and that `end - by >= 0`. Its last fact has to be `rate >= 0`. Then the step adds
`F(end) - F(start) >= 0`.

**What the proof inside may use.** A new step `import` takes one fact of the proof around it, if the fact says
nothing of `by`: not as a name, and not through a root, a fraction, or the value of an integral. The `given`
step is not allowed inside, as a given about `by` would be about its one value. The unknown has no bound.

**Sugar, in Python only.** `intervals.py` has three words.

- `increases(F, by, start, end)` is the claim `F(end) - F(start) >= 0`.
- `mean_value(f, by, start, end, lower, upper)` is `increases` for `f - lower * by` and for `upper * by - f`.
- `taylor_bound(f, by, at, end, order, bound)` is a chain of `increases`, one for each order, whose last rate is
  `bound -+ f^(order + 1)`. That is the bound that the search has to show, for a `by` between the ends.

The search for the proof of the rate is the one of `show`, with `by - start >= 0`, `end - by >= 0`, and what is
given that says nothing of `by`, and `using`. So a bound on a derivative "proven by existing range reasoning" is
what the search proves for `by` in the interval. It is not taken for true.

## Why it is sound

Fix every number but `by`. Then `F` is a polynomial `phi(t)` in one number, and the checker's rate is its
derivative: `_change` is the formal derivative, and it is zero for every unknown that is not `by`. The proof
inside shows that `phi'(t) >= 0`, at each `t` from `start` to `end`:

- The facts at the start of the proof say that `t` is in the interval.
- Each imported fact is true where `by` is `t`, because it says nothing of `by`. The facts outside are true for
  the numbers of the theorem. A fact that has no `by` in it has the same truth where `by` is `t`. The check goes
  through roots, fractions, and integrals, as `_unknowns` does, so a root of a polynomial in `by` is never
  taken for what it was before.
- The ends do not say anything of `by`, so they are the same numbers where `by` is `t`.
- No `given` is allowed inside. Every other step is true of any numbers, from facts that are true of them.
  `above` is for an unknown other than `by`, which has the same value where `by` is `t`.

A polynomial with `phi' >= 0` on `[start, end]` has `phi(end) >= phi(start)`, if `start <= end`. That is the mean
value theorem for a polynomial, and it needs the order of the ends, which is a fact in the run that uses the
step. The conclusion has no `by` in it, as the ends have none, and `F` is of unknowns only.

A claim of the false kind, `u >= 0` given and `u^2` from -2 to 1, fails by that rule: the rate `2u >= 0` rests on
the given about `by`. There is a test for the prover, which drops what is given of `by`, and one for the checker,
which refuses a file that imports it.

`mean_value` and `taylor_bound` need nothing of their own in the checker. Each claim is a chain of the step.
For `taylor_bound` the argument is that of the integral form of the remainder without an integral: with
`g_j` the `j`-th derivative, `E_j(u)` the remainder of `g_j` after its Taylor polynomial at `a`, and
`B_j(u) = M (u - a)^(n+1-j) / (n+1-j)!`, then `(B_j - s E_j)' = B_(j+1) - s E_(j+1)` for `s = 1` or `-1`, and the
value at `a` is 0. The rate of the claim at level `j` is shown by the claim at level `j + 1`, at `u`, which is a
fact inside, and the last level has the bound. The checker does not know this argument: it checks each step.

## Consequences

- The mean value inequality and the Taylor bound are shown for a polynomial of one unknown, with other names fixed.
  The derivative bound is shown by the search. For a polynomial bound that holds only for given facts, the proof of
  the rate may have to be helped with `using`.
- The file format gets two steps. A file from before has none, and the checker accepts it as it did.
- The three-body joins that are the mean value theorem on a polynomial can be shown. Those that use `exp`,
  `sin`, `cos`, or a root of the unknown cannot, as before.

## What we decided against

- **A rule for a monotone integral.** `integral_a^b P du >= 0` for `P >= 0` between the ends needs the same
  idea, "for each `u` between the ends", and then a rule for adding integrals. The step here has the same
  force for a polynomial and no integral.
- **Taking the bound on the derivative as an argument.** The bound is the part that a reader should not trust.
  It is shown from what is given, for a `u` between the ends.
- **Letting the proof inside use what is given of `by`.** It would show `1 >= 4` from `u >= 0`, with `u^2` from
  -2 to 1. The test for it is in `tests/test_intervals.py`.
- **A point `c` for the theorem.** `f(b) - f(a) = f'(c)(b - a)` has an existence claim, and the language has no
  `exists`. The inequality is what the three-body work uses.
- **Elementary functions.** `exp`, `log`, `sin`, and `cos` are not polynomials. Their derivative is not
  `_change`, and the checker has no rule for them. They need a rule for each, and a proof that they are
  differentiable on the interval. See [ADR 25](0025-prove-that-something-settles.md) for the same limit for limits.
- **A float check of the bound.** It would be a guess, and a proof of an inequality is not one.

## Left for later

- A strict form: `f' > 0` and `start < end` give `f(end) > f(start)`.
- A rational function, with a proof that its denominator is not zero on the interval.
- `exp` and `log`, when the gap for them in `exp-log` lands. Then `taylor_bound` can take them with the same chain,
  as the derivative of each is a formula of the same kind.
- A search that picks the bound `M` itself, from a box.
