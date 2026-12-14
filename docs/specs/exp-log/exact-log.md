---
description: exact_log(n) is the natural log of an exact number with no digits, so a proof can use half-lives and pH scales for every rate.
---

# The log of a number

This page is part of [e to a power and the log of an unknown](../exp-log.md). Read it when a proof needs a half-life, a pH, or any
rate that has `log(2)` or `log(10)` in it.

`log(2)` is a number with digits and a bound on its error, and nothing is shown for every case with such a
number. `exact_log(2)` is the log itself, with no digits, as a name that a proof can use.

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
def the_log_of_two_is_between_a_half_and_five_sixths():
    """log 2 is between 1/2 and 5/6, shown by hand, as it has no digits."""
    # log 2 is log 4/3 + log 3/2, and each log is at most its number less one.
    split = exact_log(2) == exact_log(4 / 3) + exact_log(3 / 2)
    # e^(-log 2), which is 1/2, is at least 1 - log 2.
    low = exp(-exact_log(2)) >= 1 - exact_log(2)
    return show(exact_log(2) <= 5 / 6, using=[split]) and show(exact_log(2) >= 1 / 2, using=[low])
```

All four pass.

## What it takes and what it knows

- `exact_log(n)` takes a whole number, a fraction, or an exact number without a unit, above zero.
  `exact_log(1)` is 0. It prints as `log(2)`.
- All that is known of it is what is known of any log: `exp(exact_log(2)) == 2`,
  `exact_log(6) == exact_log(2) + exact_log(3)`, `exact_log(3) > exact_log(2)`, and `exact_log(2) <= 1`.
  It is above zero for a number above 1, and below zero for a number below 1, also where it is only in
  what is given: from `x > exact_log(2)` follows `x > 0`.
- A log to the base ten is a log over `exact_log(10)`: `exact_log(100) / exact_log(10) == 2`.
## What it does not do

- It has no digits. A bound on it is shown by hand, as the last theorem does: `log(2)` is
  `log(4/3) + log(3/2)`, and each log is at most its number less one. `exact_log(2) < 1` alone is not shown,
  and neither is `exact_log(3) > 1`: nothing here has digits of e. To compare with a decimal, use `log(2)`.
- A time is not given as a half-life. What is given has to hold in a case with a fraction for each
  unknown, and no fraction is `log(2) / k`. So `with given(t == exact_log(2) / k):` is refused with "no case
  was found", and the half-life is written as a formula, as above. `t > exact_log(2) / k` can be given:
  with the hint `exp(-exact_log(2)) == 1 / 2`, less than half is left then.
- It is refused for zero and below, for a number with a bound on its error (use `log`), for a number with a
  unit, and for an unknown (use `log`). There is no such word for e to a number: `exp(1)` has digits.

## How it is checked

The second checker has nothing new for it. The file has the atom `{"log": [["2", []]]}`, the log of the
polynomial 2, and the step `exists` with the step that 2 is above zero. It is the name that `log` already
made of a formula that comes to a number, such as `log(x - x + 2)`. See
[ADR 56](../../adr/0056-a-word-for-the-exact-log-of-a-number.md).
