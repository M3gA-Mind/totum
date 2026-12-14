---
description: How the prover makes the names that the laws of e and log need, so that facts like e^x times e^(-x) equal to 1 are shown.
---

# Names that the claim does not have

This page is part of [e to a power and the log of an unknown](../exp-log.md). Read it when a fact about e or a log is true but the
prover does not find it, or when you want to know why a proof has atoms that the claim does not.

A law of e and log relates several names, and a claim may mention only one of them. The prover makes the
others. This page says which, and gives the laws that need none by hand. The facts themselves are in the
[table on the parent page](../exp-log.md#what-it-knows).

```python totum
x, y, k, t = unknown("x"), unknown("y"), unknown("k"), unknown("t")


@theorem
def what_decays_is_never_more_than_there_was():
    """What decays as e^(-k t) never grows past where it started."""
    with given(k > 0, t >= 0):
        return show(exp(-k * t) <= 1)


@theorem
def a_power_that_is_larger_by_what_follows_gives_a_larger_e():
    """If y is at least x + 1, e^y is larger than e^x."""
    with given(x + 1 <= y):
        return show(exp(x) < exp(y))


@theorem
def the_log_of_a_product_is_the_sum_of_the_logs():
    """log(x y) is log x + log y, and log(x^2) is 2 log x."""
    with given(x > 0, y > 0):
        return show(log(x * y) == log(x) + log(y)) and show(log(x**2) == 2 * log(x))
```

All three pass. None was shown before [ADR 55](../../adr/0055-names-that-the-laws-of-e-and-log-need.md).

## Which names are made

`exp(-k * t) <= 1` has one name, and the law that a larger power gives a larger e needs two. So when a search
finds nothing for a goal with e or a log in it, the prover makes a few names and looks once more:

- e to the power 0, which is 1;
- e to each log, which is what the log is of;
- e to each side of a goal that has a log alone in a term, and the log of that. For the product above the
  sides are `log(x y)` and `log(x) + log(y)`. e to each is `x y`, so the logs of the two are equal, and the
  log of e to a side is that side;
- e to the sum of the powers, for a product of e to some powers. So `exp(x) * exp(y) * exp(-x - y) == 1` and
  `exp(3 * x) == exp(x) ** 3` are shown;
- e to the opposite power, beside e to a power in which a log alone has a number below zero. So
  `exp(-2 * log(x)) == 1 / x ** 2` is shown;
- the log of e to the power 0, which is 0, beside the log of a number.

The order of two powers does not have to be given word for word. `y - x > 0` follows from `x + 1 <= y`, and
the prover shows that with a short search: a sum of what is known, each times a product of names. The file
has it as a step of its own, which `exp_mono` names. Before it searches, it works the gap out in 12 cases
that meet what is given, and looks no further if it is below zero in one.

The second checker has no new step for any of this. The file has the names as atoms, such as `{"exp": []}`
for e to the power 0, and the steps `exp_zero`, `exp_add`, `exp_log`, `log_exp`, `exp_mono`, and `log_mono`.

Laws of chemistry that are one of these are shown with no hint. A reaction with the same barrier is faster
where it is hotter: `k * exp(-a / (b * z)) > k * exp(-a / (b * t))` for `z > t`. The acid constant in logs
follows from `k * y == x * a`: `log(k) == log(x) + log(a) - log(y)`.

## Opposite powers

```python totum
x = unknown("x")


@theorem
def e_to_a_power_times_e_to_the_opposite_power_is_one():
    """e^x times e^(-x) is 1."""
    return show(exp(x) * exp(-x) == 1)


@theorem
def e_to_the_opposite_power_is_one_over_it():
    """e^(-x) is 1 / e^x."""
    return show(exp(-x) == 1 / exp(x))
```

Both pass. The two powers add up to 0, so the product is e to the power 0, which is 1. No formula has
e to the power 0, as `exp` of 0 is written as the number 1. So the prover names it for the proof, and the
file has it as the atom `{"exp": []}`. The checker takes two steps with it: `exp_add`, that it is the product,
and `exp_zero`, that it is 1. It works for any two powers that add up to 0, such as `x - y` and `y - x`.
