---
description: Show that a formula has exactly one root between two ends, with a sign change and a rise, and what the checker checks.
---

# One root between two ends

A claim about numbers says what is so for every number. `root_between` says that a number exists, and that it
is the only one: a formula `f` of an unknown `u` is zero at one number `r` between two ends.

```python totum
u, r = unknown("u"), unknown("r")


@theorem
def a_rising_cubic_has_one_root():
    """u^3 + u - 2 has one root from 0 to 2, and none other."""
    return root_between(u**3 + u - 2, by=u, start=0, end=2, rising_by=1, at=r)
```

The checker says:

```text
so, there is exactly one number r with: r >= 0 and -r + 2 >= 0 and r + r**3 - 2 == 0
```

## The words

`root_between(f, by=u, start=a, end=b, rising_by=c, at=r)`

- `f` is a formula of `by`, as in [`increases`](intervals.md): a polynomial, or with division, roots, waves, `exp`,
  and `log` where each has a value between the ends. A formula that divides by `u` is written for a `u` that is
  given between the ends, as [there](intervals/waves-roots-quotients.md#division).
- `by` is an unknown without a bound. `a` and `b` are polynomials that are not about `by`, and for a formula that
  divides each is one term. `c` is a number or a formula that is not about `by`.
- `at` is a new unknown without a bound, which stands for the root. Nothing else may say a word of it, and what
  is given may not be about `by`.

## What it shows

From what is given, and `using`:

1. `a <= b`.
2. `f(a) <= 0`, and 3. `f(b) >= 0`.
4. `c > 0`.
5. `f - c u` does not fall from `a` to `b`, by [`increases`](intervals.md). So `f` has a value and a rate at each
   number between, and the rate is at least `c`.

Then, for every number that meets what is given, there is one `r` with `a <= r <= b` and `f(r) == 0`, and no other
number between the ends has `f` at zero. Existence is the intermediate value theorem, as `f` is continuous and goes
from not above zero to not below zero. Uniqueness is the mean value theorem: `f(y) - f(x) >= c (y - x)`, which is
above zero for `x < y`.

A bound that fails is refused with its reason: a formula above zero at the start, below zero at the end, a rise of
zero, or one that is not kept (`rising_by=2` for `u^3 + u - 2`, whose slope is 1 at `u = 0`).

```python totum
u, r = unknown("u"), unknown("r")
a, b = unknown("a", above=0), unknown("b")


@theorem
def one_over_u_crosses_one_root():
    """u - 1/u - 1 has one root between a <= 1 and b >= 2 (it is the golden ratio, 1.618...)."""
    with given(a <= 1, b >= 2, b > a):
        with given(u >= a, u <= b):
            f = u - 1 / u - 1
        return root_between(f, by=u, start=a, end=b, rising_by=1, at=r)
```

## What the checker checks

The rule is `root` in [the certificate file](certificates.md), and `_check_root` is the part of `certificates.py` that
trusts nothing of the prover. It makes the statement again from the formula, the ends, and the rise, and refuses any
other. Each of the five things has a proof of its own, and the fifth has to contain an `increases` step of
`f - c u` between those ends. The tests change the rise, the ends, the goal, the root, and the proofs of a file,
and each is refused. [ADR 80](../adr/0080-one-root-between-two-ends.md) says why.

## What it does not do

- It does not say which number `r` is. It says nothing of a root outside the ends, or of another root of a formula
  that does not rise there.
- `r` is not any number: nothing builds on `f(r) == 0`. No other rule takes a `root` statement.
- What is given has to be met by some numbers, or the claim is about nothing. This is so for every claim about
  numbers, and is not asked here.

The first law that uses it is [`collinear_orbits`](../../src/lib/motion/collinear_orbits.totum.py): three masses
on a line keep their shape for exactly one ratio of the gaps, for any three masses above zero.
