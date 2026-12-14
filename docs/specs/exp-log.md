# E to a power and the log of an unknown

`exp(x)` and `log(x)` work on an unknown, as they do on a number. `exp(x)` is e to the power `x`, for any
`x`. `log(x)` is the natural log, and it is made only where the proof shows that `x` is above zero.

```python
from chemlean import *

x, y = unknown("x"), unknown("y")


@theorem
def e_to_a_power_is_above_zero_and_above_one_more_than_the_power():
    return show(exp(x) > 0) and show(exp(x) >= 1 + x)


@theorem
def e_to_a_sum_is_a_product():
    return show(exp(x + y) == exp(x) * exp(y))


@theorem
def a_log_is_below_the_number_less_one():
    with given(x > 0):
        return show(log(x) <= x - 1)


@theorem
def a_power_that_is_larger_gives_a_larger_e():
    with given(x > y):
        return show(exp(x) > exp(y))
```

All four pass, and each is written to a file that [the second checker](certificates.md) goes through.

## What it knows

These facts are the whole of it. The prover finds them, and the checker has a step for each, so that it
does not take them from the prover.

| Fact | When |
| --- | --- |
| `exp(x) > 0` | always |
| `exp(x) >= 1 + x` | always |
| `exp(a + b) == exp(a) * exp(b)` | the three are all in the claim |
| `exp(a) * exp(-a) == 1` | the two are in the claim |
| `exp(log(x)) == x` | `log(x)` is in the claim, so `x > 0` is shown |
| `log(exp(x)) == x` | always |
| `exp(a) > exp(b)`, and `>=` | `a - b > 0` (or `>=`) is given, or shown, as a fact of its own |
| `log(a) > log(b)`, and `>=` | the same for `a - b`, and both logs are in the claim |
| `log(x) <= x - 1` | `log(x)` is in the claim |
| `exp(0)` is 1, and `log(1)` is 0 | always. These are written as the numbers before the checker sees them |

The facts about two names are only used where both names are in the claim or in what is given. A claim
`exp(x + y) >= exp(x)` needs `exp(x)`, `exp(y)`, and `exp(x + y)` to be named, and `y >= 0` to be given. The
search makes one name to fit a law, and no other: e to the power 0.

## Opposite powers

```python
from chemlean import *

x = unknown("x")


@theorem
def e_to_a_power_times_e_to_the_opposite_power_is_one():
    return show(exp(x) * exp(-x) == 1)


@theorem
def e_to_the_opposite_power_is_one_over_it():
    return show(exp(-x) == 1 / exp(x))
```

Both pass. The two powers add up to 0, so the product is e to the power 0, which is 1. No formula has
e to the power 0, as `exp` of 0 is written as the number 1. So the prover names it for the proof, and the
file has it as the atom `{"exp": []}`. The checker takes two steps with it: `exp_add`, that it is the product,
and `exp_zero`, that it is 1. It works for any two powers that add up to 0, such as `x - y` and `y - x`.

## How fast they change

In a motion, `change(exp(u), rates)` is `exp(u)` times the change of `u`, and `change(log(u), rates)` is the
change of `u` divided by `u`. The second needs `u > 0`, as the division does.

```python
from chemlean import *

p = unknown("p")


@theorem
def a_growing_p_has_a_growing_log_and_e():
    with given(p > 0):
        return lasts(
            [(p, 1)], always=[], never_falls=[log(p) >= 0, exp(-1 / p) >= 0], throughout=[p > 0]
        )
```

## What is refused

- `log(x)` where `x > 0` is not shown. `x >= 0` and `x != 0` are not enough, and the refusal says so. There is
  no log of zero or of a number that may be below it. A log made inside `with given(x > 0):` and used
  where `x > 0` is no longer given has no value there, and a claim about it is refused.
- `exp` or `log` of something with a unit. Divide by a unit first.
- A claim that is false: `exp(x) >= 1`, `exp(x) > 1 + x`, `exp(x + y) == exp(x) + exp(y)`, `exp(x) > exp(y)` from
  `x >= y`. The prover finds a case in which it fails, or finds no proof.
- A proof in which a step is changed. The checker works out each step again. A log that is moved to
  another number than the one that was shown above zero, or whose proof is cut, is refused.

## What it does not do

- **It does not put `exp(u)` or `log(u)` in for another name.** A theorem with an `exp` in it is not used with
  other formulas for its unknowns, an event whose step has one in it, and `repeats` and `for_each_n` with one
  in them are refused. The checker refuses an `exp` or `log` atom that `use` would put in.
- **It does not follow them in tubes.** `reaches` has tubes for roots and one over something. An `exp` or a `log` in
  it is refused.
- **It does not find a law that needs a name that is not there,** but for e to the power 0.
  `exp(x) * exp(y) >= exp(x)` for `y >= 0` needs `exp(x + y)` in the claim, as the search does not make it.
  So three powers that add up to 0 are not found: `exp(x) * exp(y) * exp(-x - y) == 1` needs `exp(x + y)`
  to be named. Nor is `exp(-x) <= 1` for `x >= 0`, which needs `exp(x)` in the claim.
- **It is not a bound on the error of the number.** `exp(1)` as a number keeps its [guaranteed bound](language.md).
  An `exp` of an unknown has no number until the unknown has one.
- **`log` of a number is still for a positive number.** `log(0)` is an error, as before.

## How it is checked

An `exp` atom is `{"exp": P}`, e to the power of the polynomial `P` of earlier atoms. A `log` atom is `{"log": P}`.
The checker keeps both as names that it does not look inside: two formulas with them are the same only if they
are the same with each as a name. So `exp(x + y)` and `exp(x) * exp(y)` are different until the step
`exp_add` says that they are the same. All steps are in [the certificate file](certificates.md#what-is-in-the-file).
The reason that each step is sound, and what was decided against, is [ADR 36](../adr/0036-exp-and-log-of-an-unknown.md).
