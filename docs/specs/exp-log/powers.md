---
description: How p ** y works when the power is not a whole number, which bases it takes, what needs a hint, and what is refused.
---

# A power that is not a whole number

This page is part of [e to a power and the log of an unknown](../exp-log.md). Read it when you write `p ** y` with an
unknown or a fraction as the power, such as `2 ** n` or `p ** exact("1/3")`.

`p ** 3` is `p * p * p`, for any `p`. A power that is not a whole number is no such product. So `p ** y` is e
to `y` times the log of `p`, `exp(y * log(p))`, and it is made where the proof shows that `p` is above zero.

```python
from totum import *

p, y, z = unknown("p", above=0), unknown("y"), unknown("z")
n = integer("n")


@theorem
def a_power_of_a_sum_is_a_product_of_powers():
    return show(p ** (y + z) == p**y * p**z) and show(p**y > 0)


@theorem
def two_to_one_more_is_twice_as_much():
    return show(2 ** (n + 1) == 2 * 2**n)


@theorem
def a_half_is_the_root_and_a_third_cubed_is_the_number():
    return show(p ** exact("1/2") == sqrt(p)) and show((p ** exact("1/3")) ** 3 == p)


@theorem
def a_larger_power_of_a_base_above_one_is_larger():
    with given(p > 1, y > z):
        return show(p**y > p**z, using=[log(p) > 0])
```

All four pass. Before [ADR 61](../../adr/0061-a-power-that-is-not-a-whole-number.md), `p ** y` was refused, and
`2 ** n` was an error of Python. What `**` makes depends on the power:

| The power | What `p ** power` is | The base |
| --- | --- | --- |
| a whole number, however it is written: `3`, `-2`, `exact("2")`, `4 / 2`, `y - y + 2` | the product, as before | any, with any unit |
| a half: `exact("1/2")`, `exact("-3/2")` | `sqrt(p) ** k`, with the root that `sqrt` gives | shown not to be below zero; its unit is halved |
| anything else: `y`, `integer("n")`, `exact("1/3")` | `exp(power * log(p))` | shown to be above zero; no unit |

## What it does

- A number as the base is the same. `2 ** n` is `exp(n * exact_log(2))`, with
  [the exact log of 2](exact-log.md). `1 ** y` is 1.
- It is the formula that it is made of. `p ** y` and `exp(y * log(p))` are one formula, which prints as
  `exp(y log(p))`. `p ** exact("1/2")` and `sqrt(p)` are one formula too.
- A whole power is never e to a log. `p ** 2` is `p * p`, also for a `p` that may be zero or below. Where
  both are in a claim they meet: `p**2 == exp(2 * log(p))` and `p**2 * p**y == p ** (y + 2)` are shown.
- Shown with no hint, in 0.2 s or less: the claims above, `p ** (-y) == 1 / p**y`, `p**y < 1` for
  `p < 1` and `y > 0`, and `change(p**y, [(y, 1)]) == p**y * log(p)`.
- Shown with a hint. The gap of two powers is then a product, such as `(y - z) * log(p)`, and the
  search for the order of two powers finds only sums. Without the hint each is "cannot show", after 3 to 22 s.

  | Law | Given | What helps |
  | --- | --- | --- |
  | `(p**y) ** z == p ** (y * z)` | | `log(p**y) == y * log(p)` |
  | `(p * q) ** y == p**y * q**y` | | `log(p * q) == log(p) + log(q)` |
  | `(p / q) ** y == p**y / q**y` | | `log(p / q) == log(p) - log(q)` |
  | `p**y > p**z` | `p > 1, y > z` | `log(p) > 0` |
  | `p**y >= 1` | `p >= 1, y >= 0` | `log(p) >= 0`, `y * log(p) >= 0` |
  | `p**y > q**y` | `p > q, y > 0` | `log(p) > log(q)`, `y * log(p) > y * log(q)` |

## What is refused

- A base that is not shown to be above zero, for a power that is not whole or a half: "cannot raise x to the
  power y: x is not shown to be above zero, and only a whole number as the power takes a base that may be
  zero or below; say when it is, as in `with given(x > 0):`". `x >= 0` and `x != 0` are not enough. So are
  `0 ** y` and `(-2) ** n` refused. `(-1) ** n` has a value for a whole `n`, and no name here is that value.
- A half power of what could be below zero, a base with a unit for a power that is not whole or a half, a
  power with a unit, and a number with a bound on its error as the base or the power.
- A power that is made inside `with given(p > 0):` and used where that is no longer given, as a log is.
- A false claim, with a case: `p**y >= 1` fails for `y = 3, p = 1/5`, `2**n >= n + 2` fails for `n = 0`,
  and `(x**2) ** exact("1/2") == x` fails for an `x` below zero, as the left side is `abs(x)`.

## Where it stops

- It has the limits of `exp` and `log` that are [listed on the parent page](../exp-log.md#what-it-does-not-do):
  `repeats`, `for_each_n`, an event, and `reaches` refuse it. `where` and `joined` take it, with the log of
  a base shown above zero where it is put in.
- A half and a third are two rules. `sqrt(p) == exp(log(p) / 2)` is shown, but takes over a minute, which
  is why a half is the root. A quarter does not meet a root of a root: `sqrt(sqrt(p)) == p ** exact("1/4")`
  was not shown in 95 s.
- `2 ** n >= n + 1` for a whole `n >= 0` is not shown, and neither is Bernoulli's inequality,
  `(1 + x) ** y >= 1 + y * x`, without five hints. ADR 61 has what each needs.
- A number to a number is as it was. `2 ** (1 / 2)` is [an error that names `sqrt`](../command.md#python-in-a-program).
  A quantity takes a power that comes to a whole number, `quantity("3 m") ** exact("2")`, and no other.

The second checker has nothing new for it. The file has e to a power and a log, as atoms, and a power in the
file is still a whole number above zero, of an atom.
