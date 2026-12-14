---
description: How exp and log change in a motion, how increases proves bounds from their rates, and how integral takes them.
---

# Rates, bounds, and integrals

This page is part of [e to a power and the log of an unknown](../exp-log.md). Read it when you want to prove a bound on e or a log
from how fast it changes, or to take an integral of one.

`exp` and `log` each have a rate, so everything that works from a rate works with them: `change`, the
interval claims, and `integral`.

## How fast they change

In a motion, `change(exp(u), rates)` is `exp(u)` times the change of `u`, and `change(log(u), rates)` is the
change of `u` divided by `u`. The second needs `u > 0`, as the division does.

```python totum
p = unknown("p")


@theorem
def a_growing_p_has_a_growing_log_and_e():
    """As p grows from above zero, log p and e^(-1/p) never fall."""
    with given(p > 0):
        return lasts(
            [(p, 1)], always=[], never_falls=[log(p) >= 0, exp(-1 / p) >= 0], throughout=[p > 0]
        )
```

## Bounds from the rate

[`increases`, `mean_value`, and `taylor_bound`](../intervals/e-and-log.md) take `exp` and `log`. A formula
whose rate is not below zero between two ends is not lower at the far end. That shows what the facts on
[the parent page](../exp-log.md#what-it-knows) do not say:

```python totum
u, x, y = unknown("u"), unknown("x"), unknown("y")


@theorem
def a_log_is_above_one_less_one_over_the_number():
    """For x at least 1, log x is at least 1 - 1 / x."""
    with given(x >= 1):
        with given(u >= 1, u <= x):
            # Only to write 1 / u, where u is between the ends.
            f = log(u) - 1 + 1 / u
        return show(increases(f, by=u, start=1, end=x))


@theorem
def e_is_convex():
    """e at the middle of x and y is at most the mean of e^x and e^y."""
    with given(y >= x):
        # How far the mean of e^x and e^u is above e at their middle.
        # It is 0 where u = x.
        f = (exp(x) + exp(u)) / 2 - exp((x + u) / 2)
        return show(increases(f, by=u, start=x, end=y))
```

Both pass. The first formula is 0 at 1, and its rate is `1 / u - 1 / u^2`, which is not below zero from 1 on.
The second is 0 at `x`, and its rate is half of `exp(u) - exp((x + u) / 2)`. For `x` below 1, the first is the
same claim for `-f` from `x` to 1.

Each law in the table of facts follows from the rate in the same way, and so does the tangent of a log at any
point. [The page on intervals](../intervals/e-and-log.md) lists them, and says what the step does not do.

## Integrals

[`integral`](../integrals.md) takes an antiderivative with `exp` and `log`. You show the antiderivative, and
the integral of its rate is what it comes to at the end, less what it comes to at the start:

```python
from totum import *

x, a, b, k = unknown("x"), unknown("a"), unknown("b"), unknown("k")


@theorem
def what_has_decayed_by_a_time():
    return show(integral(-exp(-k * x), [(x, 1)], by=x, start=0, end=b) == 1 - exp(-k * b))


@theorem
def the_integral_of_a_log():
    with given(b >= 1):
        with given(x >= 1, x <= b):
            F = x * log(x) - x
        return show(integral(F, [(x, 1)], by=x, start=1, end=b) == b * log(b) - b + 1)


@theorem
def the_integral_of_one_over_a_square():
    with given(a > 0, b >= a):
        with given(x >= a, x <= b):
            F = -1 / x
        return show(integral(F, [(x, 1)], by=x, start=a, end=b) == 1 / a - 1 / b)
```

All three pass, and the second checker accepts each. The first asks for nothing: e to a power has a value and a
rate at every number, so the integral is its value between any two ends. The other two have a log or a division,
which have no value everywhere. So the order of the ends is given, and each part is shown to have a value at
every point between them. `log(x)` is made where `x` is between the ends, as for [`increases`](#bounds-from-the-rate).
[The page on integrals](../integrals.md#a-log-a-division-or-a-root) says what is asked, and what is refused:
ends on both sides of zero, an integral from 0, a parameter with a bound.
