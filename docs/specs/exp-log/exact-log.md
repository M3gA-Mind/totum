---
description: exact_log(n) is the natural log of an exact number with checked rational bounds, for proofs about half-lives, pH and other rates.
---

# The log of a number

This page is part of [e to a power and the log of an unknown](../exp-log.md). Read it when a proof needs a half-life, a pH, or any
rate that has `log(2)` or `log(10)` in it.

`log(2)` is a number with digits and a bound on its error, and nothing is shown for every case with such a
number. `exact_log(2)` is the log itself, as a name that a proof can use.

```python totum
k, n, x = unknown("k"), unknown("n"), unknown("x")


@theorem
def half_is_left_after_a_half_life_whatever_the_rate():
    """At any rate of decay k, half of n is left after log(2) / k."""
    with given(k > 0):
        # The time in which e^(-k t) halves.
        half_life = exact_log(2) / k
        return show(half_life > 0) and show(n * exp(-k * half_life) == n / 2)


@theorem
def an_eighth_is_left_after_three_half_lives():
    """After three half-lives, an eighth is left."""
    with given(k > 0):
        half_life = exact_log(2) / k
        return show(n * exp(-k * 3 * half_life) == n / 8)


@theorem
def ten_times_less_acid_is_one_more_on_the_scale_of_pH():
    """pH is -log10 of the acid, so a tenth as much adds one."""
    with given(x > 0):
        return show(-log(x / 10) / exact_log(10) == -log(x) / exact_log(10) + 1)


@theorem
def the_log_of_two_is_between_two_rationals():
    """Log 2 is between 69/100 and 7/10."""
    return show(exact_log(2) > 69 / 100) and show(exact_log(2) < 7 / 10)
```

All four pass.

## What it takes and what it knows

- `exact_log(n)` takes a whole number, a fraction, or an exact number without a unit, above zero.
  `exact_log(1)` is 0. It prints as `log(2)`.
- All the usual log identities apply: `exp(exact_log(2)) == 2`,
  `exact_log(6) == exact_log(2) + exact_log(3)`, `exact_log(3) > exact_log(2)`, and `exact_log(2) <= 1`.
  It is above zero for a number above 1, and below zero for a number below 1, also where it is only in
  what is given: from `x > exact_log(2)` follows `x > 0`.
- A log to the base ten is a log over `exact_log(10)`: `exact_log(100) / exact_log(10) == 2`.
## What it does not do

- Comparisons closer than the checked series endpoints can remain open. For a bounded
  numeric quantity at the current working precision, use `log(2)`.
- A time is not given as a half-life. What is given has to hold in a case with a fraction for each
  unknown, and no fraction is `log(2) / k`. So `with given(t == exact_log(2) / k):` is refused with "no case
  was found", and the half-life is written as a formula, as above. `t > exact_log(2) / k` can be given:
  with the hint `exp(-exact_log(2)) == 1 / 2`, less than half is left then.
- It is refused for zero and below, for a number with a bound on its error (use `log`), for a number with a
  unit, and for an unknown (use `log`). There is no such word for e to a number: `exp(1)` has digits.

## How it is checked

The atom is `{"log": [["2", []]]}`, just as for `log(x - x + 2)`. Its argument
must be above zero. For a rational argument the second checker splits it into
`2**k * m` with `1 <= m < 2`. It bounds `log(m)` and `log(2)` separately
using 48 terms of the series `2 * (z + z**3 / 3 + z**5 / 5 + ...)` with
`z = (m - 1) / (m + 1)`. The omitted terms are bounded by a geometric series
because `z <= 1/3`. The checker includes rounding error, then verifies the proposed
endpoint against its own enclosure. The endpoints proposed for `log(2)` are
less than `10**-37` apart.
