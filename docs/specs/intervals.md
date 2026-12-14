# Intervals: the mean value theorem and Taylor bounds

`increases(F, by=u, start=a, end=b)` is the claim `F(b) - F(a) >= 0` for a polynomial `F`, or for a formula with
waves, roots, and division in it (see [below](#waves-roots-and-quotients)), or with `exp` and `log`
(see [below](#e-to-a-power-and-logs)). It is shown
if the derivative of `F` by `u` is not below zero for any `u` from `a` to `b`. The mean value theorem
and the Taylor bounds are chains of it. There is one new step in the checker, and no other rule.

```python totum
u = unknown("u")


@theorem
def a_cube_does_not_fall():
    """u^3 is no lower at 2 than at 0, as its slope 3 u^2 is not below 0."""
    return increases(u**3, by=u, start=0, end=2)
```

Here the derivative is `3 u^2`. For a `u` that is only known to be between 0 and 2, that is not below
zero, so the cube is not lower at 2 than at 0.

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

`taylor_bound(f, by=u, at=a, end=b, order=n, bound=M)` gives two claims. Together they say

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

**How it is built.** Let `g_j` be the `j`-th derivative of `f`. Let `E_j(u)` be what is left of `g_j(u)` after
its Taylor polynomial at `a`, of degree `n - j`, and let `B_j(u) = M (u - a)^(n+1-j) / (n+1-j)!`. The rate of
`B_j - E_j` is `B_(j+1) - E_(j+1)`, and `B_j - E_j` is 0 at `a`. So the claim at level `j` is `increases`, and its
proof of the rate is the claim at level `j + 1`, at `u`. At level `n` the rate is `M - f^(n+1)(u)`. That is the bound
that has to be shown. With `B_j + E_j`, the same gives the other side. The claim at level 0, at `b`, is the
bound. This is the integral form of the remainder, without an integral.

## What it does not do

- **It takes only what has a rate.** That is a polynomial, waves, roots, quotients, `exp`, and `log`, with a proof
  that each has a value between the ends ([ADR 50](../adr/0050-rational-and-wave-taylor-bounds.md),
  [ADR 58](../adr/0058-one-step-for-every-function-with-a-rate.md)). A floor, a whole number, a least, and an
  integral are refused.
- **It gives no point.** The mean value theorem says that there is a `c` with `f(b) - f(a) = f'(c)(b - a)`.
  Only the inequality, from bounds on `f'`, is here. For the three-body work that is what is used.
- **It has no strict form.** `f' > 0` does not give `f(b) > f(a)` here. Use `increases` on a polynomial with
  the strict part shown by another step.
- **It does not search for the bound.** If `show` cannot prove `M - f^(n+1)(u) >= 0` for a `u` between the
  ends, the claim is refused. Name what helps with `using=[...]`.
- **It takes no runner with a bound.** `unknown("w", above=0)` cannot be `by`: its bound is for the one `w`.
  Use an unknown without a bound, and give the bound on the ends.

## Waves, roots, and quotients

`F` may have, besides polynomials in unknowns, the exact waves `sin(u)` and `cos(u)` of an angle, the exact `pi_angle`,
roots, and division. Their rate is worked out by the same chain rule as for a polynomial: a wave changes as the
other wave times the rate of its angle, one over `D` as `-D' / D^2`, and a root of `D` as `D' / (2 root)`.

```python totum
u, a, b = unknown("u"), unknown("a"), unknown("b")


@theorem
def the_sine_does_not_move_faster_than_its_angle():
    """The sine changes by no more than its angle, as |cos| <= 1."""
    with given(b >= a):
        return show(all(mean_value(sin(u), by=u, start=a, end=b, lower=-1, upper=1)))
```

This is `|sin b - sin a| <= b - a` (`|cos| <= 1` is shown for a `u` between the ends, from `sin^2 + cos^2 = 1`).
`taylor_bound(sin(u), by=u, at=0, end=b, order=3, bound=1)` is the Taylor bound of the sine, and `at=0` or an
end of `pi_angle / 2` is an exact angle.

A division has to be shown above zero where it is put in. A formula is written once, for one `u`, and the language
does not let it divide by what could be zero. So write it where the `u` is taken to be between the ends:

```python totum
u, a, b = unknown("u"), unknown("a"), unknown("b")


@theorem
def one_over_u_does_not_rise():
    """Above zero, 1 / u falls by at most 1 / a^2 for each unit of u."""
    with given(a > 0, b >= a):
        # Only to write 1 / u: u is between the ends, so it is not zero.
        with given(u >= a, u <= b):
            f = 1 / u
        return show(all(mean_value(f, by=u, start=a, end=b, lower=-1 / a**2, upper=0)))
```

The `given` on `u` is for writing `1 / u`, and for nothing else. It is not carried into the claim. The claim is
shown by `increases`, whose proof of the rate has only `a <= u <= b` and what is given outside that says nothing of `u`.
It has to show that `u` is above zero there, as `1 / u` and its rate `-1 / u^2` have to have a value. If the ends
were `-1` and `1`, the claim is refused, though the `given` was written. For `taylor_bound`, the writing at the runner of
each order takes `at <= runner <= end` in the same way, and the proof shows it.

A root is the same: `(u**2 + 1).square_root()` is written for `u` between the ends, and the proof of the rate has to
show that what is under it is above zero for each such `u`. A root is refused at an end where it is zero, as its
rate `D' / (2 root)` has no value there, though the root does not fall.

**Help for each order.** A claim in `using` is about the one unknown `u` of the interval. A Taylor bound has a runner of its
own for each order, so an item of `using` of `taylor_bound` may be a function: `lambda x: P(x) > 0` is called with the
runner of each order, and its claim is shown inside, for that runner, from what the runners above it are. It is also
taken for true, for the writing of the formulas at that runner only, and at the end, where it is the claim that has the end
that asks for it to be shown.

**Several unknowns.** `along_segment(f, [x, y], [a, b], [c, d], by=t)` is `f` at the point `(a, b) + t((c, d) - (a, b))`,
a formula of `t`. Then `mean_value(F, by=t, start=0, end=1, lower=-M, upper=M)` is `|f(c, d) - f(a, b)| <= M`, if
`|d/dt f| <= M` on the segment, which is shown for each `t` from 0 to 1. It is the mean value theorem for a
function of several unknowns, along the segment between two points. That the segment lies in a set where `f`
is defined and bounded is shown by the same step, for each `t`.

## e to a power and logs

`F` may have `exp` and `log` in it too. `exp(P)` changes as `exp(P)` times the rate of `P`, and `log(P)` as the rate
of `P` over `P`. So a bound that no law of e says is shown from the rate:

```python totum
u, a, b = unknown("u"), unknown("a"), unknown("b")


@theorem
def e_is_above_its_taylor_polynomial_of_the_second_degree():
    """For b at least 0, e^b is at least 1 + b + b^2 / 2."""
    with given(b >= 0):
        return show(increases(exp(u) - 1 - u - u**2 / 2, by=u, start=0, end=b))


@theorem
def a_log_is_below_its_tangent_at_b():
    """Beyond b, the log stays below the straight line that touches it at b."""
    with given(b > 0, a >= b):
        # How far the tangent is above the log, for u between the ends.
        with given(u >= b, u <= a):
            f = log(b) + u / b - 1 - log(u)
        return show(increases(f, by=u, start=b, end=a))
```

The first has the rate `exp(u) - 1 - u`, which is not below zero. It is 0 at 0, so `exp(b) >= 1 + b + b^2 / 2` for
`b >= 0`. The second has the rate `1 / b - 1 / u`, and is 0 at `b`, so `log(a) <= log(b) + a / b - 1`: a log is
below its tangent at any point `b`, and not only at 1. Both take under a second.

A log is written as a division is: where the `u` is taken to be between the ends. The proof of the rate has to show
that what it is the log of is above zero for each such `u`, and the claim is refused if it does not. `log(u**2)` has
the value 0 at -1 and at 1, and the claim from -1 to 1 is refused, as it has no value at 0.

At an end, `exp` of 0 is 1 and `log` of 1 is 0. `exp` and `log` of another number are names there, such as `exp(1)`
and `log(2)`. They are exact, and are not the numbers 2.718... and 0.693...: the claim
`increases(exp(u), by=u, start=0, end=1)` is `exp(1) - 1 >= 0`, and it does not say how large `exp(1)` is.

**The laws of e and log follow from this step.** [The page on `exp` and `log`](exp-log.md) has a step of the
checker for each law, such as `exp_add` for `e^(a + b) = e^a e^b`. Each of them is also shown from the rate alone,
and the tests hold that: the file that the checker accepts has none of those steps in it.

| Law | The formula whose rate is used |
| --- | --- |
| `exp(b) >= 1` for `b >= 0` | `exp(u)`, with the rate `exp(u) > 0`, from 0 to `b` |
| `exp(a + b) * exp(-a) == exp(b)` | `exp(u + b) * exp(-u)`, with the rate 0, from 0 to `a` |
| `exp(a) <= exp(b)` for `a <= b` | `exp(u)` from `a` to `b` |
| `log(a * b) == log(a) + log(b)` | `log(u * b) - log(u)`, with the rate 0, from 1 to `a` |
| `log(a) <= log(b)` for `0 < a <= b` | `log(u)`, with the rate `1 / u`, from `a` to `b` |
| `log(exp(a)) == a` | `log(exp(u)) - u`, with the rate 0, from 0 to `a` |
| `exp(log(a)) == a` | `exp(log(u)) / u`, with the rate 0, from 1 to `a` |

An equality is `mean_value` with `lower=0` and `upper=0`. Each row is for an end on one side of the start, as
`start <= end` has to be shown. The other side is the same claim with the ends swapped.

**What it does not do with them.**

- **`show` does not look for the formula.** You write the `increases`, and name it in `using=[...]`.
- **It does not work out `exp(1)`.** A bound with a number in it follows only from a claim that gives it:
  `increases(exp(u) - u, by=u, start=0, end=1)` is `exp(1) - 2 >= 0`.
- **A theorem with `exp` or `log` is still not put in for other names.** Only the words of this page put a point
  into them: an end, the point of a Taylor polynomial, and a segment.

## What the checker asks

It is the step `increases` in [the certificate file](certificates.md#what-is-in-the-file). It reads the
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

Then the step adds that the formula at the end, less at the start, is not below zero. Where the runner was in a wave,
a root, a denominator, e to a power, or a log, the checker rebuilds it at the end itself, as the atom of the same
kind and formula at the end, which has to be in the list, as the exact value of a wave at a known angle, as the
inverse of a number, as 1 for e to the power 0, or as 0 for the log of 1. It asks
that each atom of the result has a value outside, as the ends are not points that the proof inside spoke of.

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
