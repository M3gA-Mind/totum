---
description: How increases takes exp and log, and how the laws of e and log follow from their rates alone, with what it does not do.
---

# E to a power and logs

This page is part of [intervals](../intervals.md). Read it when the formula in `increases`, `mean_value`, or
`taylor_bound` has `exp` or `log` in it, or when you want a bound on e or a log that no fact of the prover gives.

`F` may have `exp` and `log` in it too. `exp(P)` changes as `exp(P)` times the rate of `P`, and `log(P)` as the
rate of `P` over `P`. So a bound that no law of e says is shown from the rate:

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

The first has the rate `exp(u) - 1 - u`, which is not below zero. It is 0 at 0, so `exp(b) >= 1 + b + b^2 / 2`
for `b >= 0`. The second has the rate `1 / b - 1 / u`, and is 0 at `b`, so `log(a) <= log(b) + a / b - 1`: a log
is below its tangent at any point `b`, and not only at 1. Both take under a second.

A log is written as a division is: where the `u` is taken to be between the ends. The proof of the rate has to
show that what it is the log of is above zero for each such `u`, and the claim is refused if it does not.
`log(u**2)` has the value 0 at -1 and at 1, and the claim from -1 to 1 is refused, as it has no value at 0.

At an end, `exp` of 0 is 1 and `log` of 1 is 0. `exp` and `log` of another number are names there, such as
`exp(1)` and `log(2)`. They are exact, and are not the numbers 2.718... and 0.693...: the claim
`increases(exp(u), by=u, start=0, end=1)` is `exp(1) - 1 >= 0`, and it does not say how large `exp(1)` is.

## The laws follow from the rate

[The page on `exp` and `log`](../exp-log.md) has a step of the checker for each law, such as `exp_add` for
`e^(a + b) = e^a e^b`. Each of them is also shown from the rate alone, and the tests hold that: the file that
the checker accepts has none of those steps in it.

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

## What it does not do

- `show` does not look for the formula. You write the `increases`, and name it in `using=[...]`.
- It does not work out `exp(1)`. A bound with a number in it follows only from a claim that gives it:
  `increases(exp(u) - u, by=u, start=0, end=1)` is `exp(1) - 2 >= 0`.
- A theorem with `exp` or `log` is put in for other names by `where` and `joined`, and not by `repeats` or an
  event ([ADR 72](../../adr/0072-put-e-and-log-in-for-other-formulas.md)). The words of this page put a point into
  them too: an end, the point of a Taylor polynomial, and a segment.
