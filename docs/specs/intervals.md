---
description: How increases, mean_value, and taylor_bound show that a formula does not fall on an interval, and bound it by its slope or Taylor remainder.
---

# Intervals: the mean value theorem and Taylor bounds

`increases(F, by=u, start=a, end=b)` is the claim `F(b) - F(a) >= 0`. It is shown if the derivative of `F` by
`u` is not below zero for any `u` from `a` to `b`. `F` is a polynomial, or a formula with
[waves, roots, and division](intervals/waves-roots-quotients.md) or with [`exp` and `log`](intervals/e-and-log.md)
in it. The mean value theorem and the Taylor bounds are chains of this claim. The checker has one new step for
it, and no other rule.

Pass `strict=True` to require a strictly positive rate and `start < end`; then the claim is
`F(end) > F(start)`. The checker requires both strict premises, so equality at either can never
be mistaken for a strict increase.

```python totum
u = unknown("u")


@theorem
def a_cube_does_not_fall():
    """u^3 is no lower at 2 than at 0, as its slope 3 u^2 is not below 0."""
    return increases(u**3, by=u, start=0, end=2)
```

Here the derivative is `3 u^2`. For a `u` that is only known to be between 0 and 2, that is not below zero, so
the cube is not lower at 2 than at 0.

## What it asks

- `F` is a polynomial in unknowns. `a` and `b` are too, and are not about `u`.
- `a <= b` is shown from what is given.
- The derivative is shown not to be below zero for a `u` with `u - a >= 0` and `b - u >= 0`. The search is
  the one that `show` uses, with what is given, and `using=[...]`.
- What is given of `u` itself is not used. `u` is any number between the ends, so a fact about the
  one `u` of the theorem says nothing there. Without this rule, `u >= 0` given would show that `u^2` does
  not fall from -2 to 1, which is false.

## The mean value theorem, as an inequality

`mean_value(f, by=u, start=a, end=b, lower=m, upper=M)` gives the claims, for those that are named:

```text
m (b - a) <= f(b) - f(a)        if m <= f' on [a, b]
f(b) - f(a) <= M (b - a)        if f' <= M on [a, b]
```

The bound on `f'` is not taken. It is shown for a `u` between the ends, from what is given.

```python totum
u, a, b = unknown("u"), unknown("a"), unknown("b")


@theorem
def a_cube_changes_between_the_slopes_at_its_ends():
    """From a to b, u^3 rises by 3 a^2 to 3 b^2 for each unit of u."""
    with given(a >= 0, b >= a):
        return all(mean_value(u**3, by=u, start=a, end=b, lower=3 * a**2, upper=3 * b**2))
```

Each claim is `increases` for `f(u) - m u`, or for `M u - f(u)`. The derivative is `f'(u) - m`, or
`M - f'(u)`. A bound that is too high or too low is refused: `lower=3 * b**2` is not below `3 u^2` for
`u` below `b`.

## A Taylor bound

`taylor_bound(f, by=u, at=a, end=b, order=n, bound=M)` gives two claims. Leave out `bound` to ask
Totum to build one from the next derivative when it can. Together the claims say

```text
| f(b) - T(b) | <= M (b - a)^(n+1) / (n+1)!
```

where `T` is the Taylor polynomial of `f` at `a` of degree `n`, and `a <= b`. They need
`-M <= f^(n+1) <= M` on `[a, b]`, which is shown for a `u` between the ends. It is not taken.

```python totum
u, b = unknown("u"), unknown("b")


@theorem
def a_quartic_stays_near_its_taylor_polynomial():
    """u^4 at b is within 24 b b^3 / 3! of its Taylor polynomial at 0."""
    with given(b >= 0):
        return all(taylor_bound(u**4, by=u, at=0, end=b, order=2, bound=24 * b))
```

Here `f''' = 24 u`, which is at most `24 b` and at least `-24 b` for `u` from 0 to `b`.

How it is built: let `g_j` be the `j`-th derivative of `f`. Let `E_j(u)` be what is left of `g_j(u)` after
its Taylor polynomial at `a`, of degree `n - j`, and let `B_j(u) = M (u - a)^(n+1-j) / (n+1-j)!`. The rate of
`B_j - E_j` is `B_(j+1) - E_(j+1)`, and `B_j - E_j` is 0 at `a`. So the claim at level `j` is `increases`, and
its proof of the rate is the claim at level `j + 1`, at `u`. At level `n` the rate is `M - f^(n+1)(u)`, and that
is the bound that has to be shown. With `B_j + E_j`, the same gives the other side. The claim at level 0, at
`b`, is the bound. This is the integral form of the remainder, without an integral.

A claim in `using` may be a function of the runner, `using=[lambda w: ...]`. It is asked again of the runner of each
level, inside the proof of that level, and once of `b`, where the claim at level 0 asks that what it divides by is not
zero. Each time it is asked from what is given there, so it may show its claim with theorems, as `show(claim,
using=[...])` does, and the proof that it found is the proof of the claim there. That is kept only if it rests on what
is given where it is used, on what was shown with a reason, or on what the function showed before. A function that
shows its claim inside `with given(...)` has not shown it, and the claim is refused. A function is not asked of `a`:
say what it needs there in `given`.

## The parts

- [Waves, roots, and quotients](intervals/waves-roots-quotients.md): how a formula with a sine, a cosine, a root, or a
  division is taken, and why each has to have a value between the ends. It also has `along_segment`, for several
  unknowns.
- [E to a power and logs](intervals/e-and-log.md): how `exp` and `log` are taken, and how the laws of e and log
  follow from their rates.

## What it does not do

- **It takes only what has a rate.** That is a polynomial, waves, roots, quotients, `exp`, and `log`, with a proof
  that each has a value between the ends ([ADR 50](../adr/0050-rational-and-wave-taylor-bounds.md),
  [ADR 58](../adr/0058-one-step-for-every-function-with-a-rate.md)). A floor, a whole number, a least, and an
  integral are refused.
- **It gives no point.** The mean value theorem says that there is a `c` with `f(b) - f(a) = f'(c)(b - a)`.
  Only the inequality, from bounds on `f'`, is here. For the three-body work that is what is used.
- **The automatic bound is conservative.** It bounds each monomial of a polynomial derivative by its absolute
  coefficient times a power of `|start| + |end|`. For formulas with division, or when its proof cannot be found,
  give `bound=M` and, if needed, name what helps with `using=[...]`.
- **It takes no runner with a bound.** `unknown("w", above=0)` cannot be `by`: its bound is for the one `w`.
  Use an unknown without a bound, and give the bound on the ends.

## What the checker asks

It is the step `increases` in [the certificate file](certificates/functions.md). It reads the
runner, the two ends, the polynomial, the fact that the ends are in order, and a proof of the rate. An
[integral with a log, a division, or a root](integrals.md#a-log-a-division-or-a-root) has the same kind
of proof inside, for a point between its ends. The step asks all of these:

- The runner is an unknown without a bound. The ends say nothing of it, not even inside a root, below a line,
  or in the value of an integral.
- The formula is of unknowns, the exact pi, waves, roots, one over a polynomial of these, e to a power, and
  logs. Its rate by the runner is worked out by the checker. A floor, a whole number, a whole turn, a least, and
  an integral are refused.
- The proof of the rate begins with two facts, that the runner is not below the start and not above the end.
  It may import a fact of the proof around it, with the step `import`, only if that says nothing of the runner.
- It may not take anything for true with `given`. It may use `above` for other unknowns, `use`, and the rest.
- Its last fact is that the rate is not below zero.
- Each atom of the formula and of the rate, and each atom that those are made of, has a value in that proof.
  A root and one over something have one only after a step that shows what is under the root not below zero, or
  what is under the line not zero. For a root the rate has one over the root, so that its radicand is above zero.
  A log has a value only after a step that shows what it is the log of above zero, and its rate is over that, so
  the list of atoms has to have one over it. e to a power has a value wherever its power has.

Then the step adds that the formula at the end, less at the start, is not below zero. Where the runner was in a
wave, a root, a denominator, e to a power, or a log, the checker rebuilds it at the end itself. It does so as
the atom of the same kind and formula at the end, which has to be in the list, as the exact value of a wave at
a known angle, as the inverse of a number, as 1 for e to the power 0, or as 0 for the log of 1. It asks that
each atom of the result has a value outside, as the ends are not points that the proof inside spoke of.

For a wave, an end may also be the opposite of an angle, a multiple of one, or a sum: `-a`, `2 * a`, `3 * a / 2`,
and `a + b`. The prover writes `sin(-a)` as `-sin(a)` and `sin(2 * a)` as `2 * sin(a) * cos(a)`, and the checker
makes the wave of such an end from the waves in the list, by the laws of the opposite angle, the sum, and the
multiple ([ADR 57](../adr/0057-a-wave-of-a-multiple-is-made-of-the-waves-of-the-angle.md)). So
`mean_value(sin(u), by=u, start=-a, end=a, lower=-1, upper=1)` is taken, and so is `end=a + b`.

For a formula that divides, an end still has to be one term: one over something at a sum is refused when the
interval is made, as the checker finds it there only as it is written.

## Where it lives

`intervals.py` has `increases`, `mean_value`, and `taylor_bound`. The step and its proof are in
`certificates.py`, and `witness.py` writes it down. The decision is [ADR 38](../adr/0038-intervals-and-taylor-bounds.md).
