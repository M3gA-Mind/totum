# Intervals: the mean value theorem and Taylor bounds

`increases(F, by=u, start=a, end=b)` is the claim `F(b) - F(a) >= 0` for a polynomial `F`. It is shown
if the derivative of `F` by `u` is not below zero for any `u` from `a` to `b`. The mean value theorem
and the Taylor bounds are chains of it. There is one new step in the checker, and no other rule.

```python
from chemlean import *

u = unknown("u")


@theorem
def a_cube_does_not_fall():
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

```python
from chemlean import *

u = unknown("u")


@theorem
def a_given_of_the_runner_is_not_used():
    with given(u >= 0):
        # It does not follow, as u^2 falls from -2 to 0. So this is not shown.
        return not increases(u**2, by=u, start=-2, end=1)
```

## The mean value theorem, as an inequality

`mean_value(f, by=u, start=a, end=b, lower=m, upper=M)` gives the claims, for those that are named:

```text
m (b - a) <= f(b) - f(a)        if m <= f' on [a, b]
f(b) - f(a) <= M (b - a)        if f' <= M on [a, b]
```

The bound on `f'` is not taken. It is shown for a `u` between the ends, from what is given.

```python
from chemlean import *

u, a, b = unknown("u"), unknown("a"), unknown("b")


@theorem
def a_cube_changes_between_the_slopes_at_its_ends():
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

```python
from chemlean import *

u, b = unknown("u"), unknown("b")


@theorem
def a_quartic_stays_near_its_taylor_polynomial():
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

- **It is for polynomials.** An elementary function needs a proof that it is differentiable on the
  interval, and the language has none. `exp` and `log` are not in the checker yet ([ADR 38](../adr/0038-intervals-and-taylor-bounds.md)).
- **It gives no point.** The mean value theorem says that there is a `c` with `f(b) - f(a) = f'(c)(b - a)`.
  Only the inequality, from bounds on `f'`, is here. For the three-body work that is what is used.
- **It has no strict form.** `f' > 0` does not give `f(b) > f(a)` here. Use `increases` on a polynomial with
  the strict part shown by another step.
- **It does not search for the bound.** If `show` cannot prove `M - f^(n+1)(u) >= 0` for a `u` between the
  ends, the claim is refused. Name what helps with `using=[...]`.
- **It takes no runner with a bound.** `unknown("w", above=0)` cannot be `by`: its bound is for the one `w`.
  Use an unknown without a bound, and give the bound on the ends.

## What the checker asks

It is the step `increases` in [the certificate file](certificates.md#what-is-in-the-file). It reads the
runner, the two ends, the polynomial, the fact that the ends are in order, and a proof of the rate. It
asks all of these:

- The runner is an unknown without a bound. The ends say nothing of it, not even inside a root, below a line,
  or in the value of an integral.
- The polynomial is of unknowns only, and its rate by the runner is worked out by the checker.
- The proof of the rate begins with two facts, that the runner is not below the start and not above the end.
  It may import a fact of the proof around it, with the step `import`, only if that says nothing of the runner.
- It may not take anything for true with `given`. It may use `above` for other unknowns, `use`, and the rest.
- Its last fact is that the rate is not below zero.

Then the step adds that the polynomial at the end, less at the start, is not below zero.

## Where it lives

`intervals.py` has `increases`, `mean_value`, and `taylor_bound`. The step and its proof are in
`certificates.py`, and `witness.py` writes it down. The decision is [ADR 38](../adr/0038-intervals-and-taylor-bounds.md).
