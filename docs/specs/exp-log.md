# E to a power and the log of an unknown

`exp(x)` and `log(x)` work on an unknown, as they do on a number. `exp(x)` is e to the power `x`, for any
`x`. `log(x)` is the natural log, and it is made only where the proof shows that `x` is above zero.

```python totum
x, y = unknown("x"), unknown("y")


@theorem
def e_to_a_power_is_above_zero_and_above_one_more_than_the_power():
    """e^x is above zero, and at least 1 + x, for every x."""
    return show(exp(x) > 0) and show(exp(x) >= 1 + x)


@theorem
def e_to_a_sum_is_a_product():
    """e^(x + y) is e^x times e^y."""
    return show(exp(x + y) == exp(x) * exp(y))


@theorem
def a_log_is_below_the_number_less_one():
    """For x above zero, log x is at most x - 1."""
    with given(x > 0):
        return show(log(x) <= x - 1)


@theorem
def a_power_that_is_larger_gives_a_larger_e():
    """A larger power of e is a larger number."""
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
| `exp(a + b) == exp(a) * exp(b)` | always, for products of any number of them |
| `exp(a) * exp(-a) == 1` | the two are in the claim |
| `exp(a) <= 1`, and `<` | `a <= 0` (or `<`) follows from what is given |
| `exp(log(x)) == x` | `log(x)` is in the claim, so `x > 0` is shown |
| `log(exp(x)) == x` | always |
| `exp(a) > exp(b)`, and `>=` | `a - b > 0` (or `>=`) is given, or a short search shows it from what is given |
| `log(a) > log(b)`, and `>=` | the same for `a - b` |
| `log(x * y) == log(x) + log(y)` | both logs have a value. Also for a quotient, a whole power, and a root |
| `log(x) >= 0`, and `>` | `x >= 1` (or `>`) follows from what is given |
| `log(x) <= x - 1` | `log(x)` is in the claim |
| `exp(0)` is 1, and `log(1)` is 0 | always. These are written as the numbers before the checker sees them |

A law is a fact between names: e to a sum is a product, of three of them, and a larger power gives a larger
e, of two. Where a claim does not have all of them, the prover makes the ones that are missing, as the next
section says.

## Names that the claim does not have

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

All three pass. None was shown before [ADR 55](../adr/0055-names-that-the-laws-of-e-and-log-need.md).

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

Laws of chemistry that are one of these are shown with no hint: a reaction with the same barrier is faster
where it is hotter, `k * exp(-a / (b * z)) > k * exp(-a / (b * t))` for `z > t`, and the acid constant in
logs, `log(k) == log(x) + log(a) - log(y)` from `k * y == x * a`.

## The log of a number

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

- `exact_log(n)` takes a whole number, a fraction, or an exact number without a unit, above zero.
  `exact_log(1)` is 0. It prints as `log(2)`.
- All that is known of it is what is known of any log: `exp(exact_log(2)) == 2`,
  `exact_log(6) == exact_log(2) + exact_log(3)`, `exact_log(3) > exact_log(2)`, and `exact_log(2) <= 1`.
  It is above zero for a number above 1, and below zero for a number below 1, also where it is only in
  what is given: from `x > exact_log(2)` follows `x > 0`.
- A log to the base ten is a log over `exact_log(10)`: `exact_log(100) / exact_log(10) == 2`.
- **It has no digits.** A bound on it is shown by hand, as the last theorem does: `log(2)` is
  `log(4/3) + log(3/2)`, and each log is at most its number less one. `exact_log(2) < 1` alone is not shown,
  and neither is `exact_log(3) > 1`: nothing here has digits of e. To compare with a decimal, use `log(2)`.
- **A time is not given as a half-life.** What is given has to hold in a case with a fraction for each
  unknown, and no fraction is `log(2) / k`. So `with given(t == exact_log(2) / k):` is refused with "no case
  was found", and the half-life is written as a formula, as above. `t > exact_log(2) / k` can be given:
  with the hint `exp(-exact_log(2)) == 1 / 2`, less than half is left then.
- It is refused for zero and below, for a number with a bound on its error (use `log`), for a number with a
  unit, and for an unknown (use `log`). There is no such word for e to a number: `exp(1)` has digits.

The second checker has nothing new for it. The file has the atom `{"log": [["2", []]]}`, the log of the
polynomial 2, and the step `exists` with the step that 2 is above zero. It is the name that `log` already
made of a formula that comes to a number, such as `log(x - x + 2)`. See
[ADR 56](../adr/0056-a-word-for-the-exact-log-of-a-number.md).

## A power that is not a whole number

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

All four pass. Before [ADR 61](../adr/0061-a-power-that-is-not-a-whole-number.md), `p ** y` was refused, and
`2 ** n` was an error of Python. What `**` makes depends on the power:

| The power | What `p ** power` is | The base |
| --- | --- | --- |
| a whole number, however it is written: `3`, `-2`, `exact("2")`, `4 / 2`, `y - y + 2` | the product, as before | any, with any unit |
| a half: `exact("1/2")`, `exact("-3/2")` | `sqrt(p) ** k`, with the root that `sqrt` gives | shown not to be below zero; its unit is halved |
| anything else: `y`, `integer("n")`, `exact("1/3")` | `exp(power * log(p))` | shown to be above zero; no unit |

- **A number as the base is the same.** `2 ** n` is `exp(n * exact_log(2))`, with
  [the exact log of 2](#the-log-of-a-number). `1 ** y` is 1.
- **It is the formula that it is made of.** `p ** y` and `exp(y * log(p))` are one formula, which prints as
  `exp(y log(p))`. `p ** exact("1/2")` and `sqrt(p)` are one formula too.
- **A whole power is never e to a log.** `p ** 2` is `p * p`, also for a `p` that may be zero or below. Where
  both are in a claim they meet: `p**2 == exp(2 * log(p))` and `p**2 * p**y == p ** (y + 2)` are shown.
- **Shown with no hint,** in 0.2 s or less: the claims above, `p ** (-y) == 1 / p**y`, `p**y < 1` for
  `p < 1` and `y > 0`, and `change(p**y, [(y, 1)]) == p**y * log(p)`.
- **Shown with a hint.** The gap of two powers is then a product, such as `(y - z) * log(p)`, and the
  search for the order of two powers finds only sums. Without the hint each is "cannot show", after 3 to 22 s.

  | Law | Given | What helps |
  | --- | --- | --- |
  | `(p**y) ** z == p ** (y * z)` | | `log(p**y) == y * log(p)` |
  | `(p * q) ** y == p**y * q**y` | | `log(p * q) == log(p) + log(q)` |
  | `(p / q) ** y == p**y / q**y` | | `log(p / q) == log(p) - log(q)` |
  | `p**y > p**z` | `p > 1, y > z` | `log(p) > 0` |
  | `p**y >= 1` | `p >= 1, y >= 0` | `log(p) >= 0`, `y * log(p) >= 0` |
  | `p**y > q**y` | `p > q, y > 0` | `log(p) > log(q)`, `y * log(p) > y * log(q)` |

**What is refused:**

- A base that is not shown to be above zero, for a power that is not whole or a half: "cannot raise x to the
  power y: x is not shown to be above zero, and only a whole number as the power takes a base that may be
  zero or below; say when it is, as in `with given(x > 0):`". `x >= 0` and `x != 0` are not enough. So are
  `0 ** y` and `(-2) ** n` refused. `(-1) ** n` has a value for a whole `n`, and no name here is that value.
- A half power of what could be below zero, a base with a unit for a power that is not whole or a half, a
  power with a unit, and a number with a bound on its error as the base or the power.
- A power that is made inside `with given(p > 0):` and used where that is no longer given, as a log is.
- A false claim, with a case: `p**y >= 1` fails for `y = 3, p = 1/5`, `2**n >= n + 2` fails for `n = 0`,
  and `(x**2) ** exact("1/2") == x` fails for an `x` below zero, as the left side is `abs(x)`.

**Where it stops:**

- **It has the limits of `exp` and `log`** that are [listed below](#what-it-does-not-do): a formula with such
  a power is not put in for another name, and `repeats`, `for_each_n`, an event, and `reaches` refuse it.
- **A half and a third are two rules.** `sqrt(p) == exp(log(p) / 2)` is shown, but takes over a minute, which
  is why a half is the root. A quarter does not meet a root of a root: `sqrt(sqrt(p)) == p ** exact("1/4")`
  was not shown in 95 s.
- **`2 ** n >= n + 1` for a whole `n >= 0` is not shown,** and neither is Bernoulli's inequality,
  `(1 + x) ** y >= 1 + y * x`, without five hints. ADR 61 has what each needs.
- **A number to a number is as it was.** `2 ** (1 / 2)` is [an error that names `sqrt`](command.md#python-in-a-program).
  A quantity takes a power that comes to a whole number, `quantity("3 m") ** exact("2")`, and no other.

The second checker has nothing new for it. The file has e to a power and a log, as atoms, and a power in the
file is still a whole number above zero, of an atom.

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

`exp` and `log` each have a rate, so [`increases`, `mean_value`, and `taylor_bound`](intervals.md#e-to-a-power-and-logs)
take them. A formula whose rate is not below zero between two ends is not lower at the far end. That shows
what the facts above do not say:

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

Both pass. The first formula is 0 at 1, and its rate is `1 / u - 1 / u^2`, which is not below zero from 1 on. The
second is 0 at `x`, and its rate is half of `exp(u) - exp((x + u) / 2)`. For `x` below 1, the first is the same
claim for `-f` from `x` to 1.

Each law in the table under [What it knows](#what-it-knows) follows from the rate in the same way, and so does the tangent of a log at any
point. [The page on intervals](intervals.md#e-to-a-power-and-logs) lists them, and says what the step does not do.

## Integrals

`exp` and `log` have a rate, so [`integral`](integrals.md) takes an antiderivative with them. You show the
antiderivative, and the integral of its rate is what it comes to at the end, less what it comes to at the start:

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
every point between them. `log(x)` is made where `x` is between the ends, as for
[`increases`](#bounds-from-the-rate). [The page on integrals](integrals.md#a-log-a-division-or-a-root) says what
is asked, and what is refused: ends on both sides of zero, an integral from 0, a parameter with a bound.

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
- **It makes e to the opposite power only for a sum of logs.** `exp(x) * (1 - x) <= 1` for `x < 1` needs
  `exp(-x) >= 1 - x`, and `show` finds it only with `exp(-x)` in the claim. It does not find
  `log(x) >= 1 - 1 / x` either.
- **`show` knows no more of e than the facts above.** `exp(x) >= 1 + x + x ** 2 / 2` for `x >= 0` is true, and so
  is `(exp(x) + exp(y)) / 2 >= exp((x + y) / 2)`. `show` finds neither alone. Each is shown by
  [the mean value step](#bounds-from-the-rate), where you write the formula whose rate gives it.
- **The names are few.** At most 12 are made for one search, and a goal with more than 6 logs on its two sides,
  counted with their numbers, gets no sides. An order of two powers is found only if a sum of known facts,
  each times a product of names, shows it, and only if a case that meets what is given is found in 400 tries.
- **A claim that is not shown takes a little longer to give up.** The four claims above took 0.9, 3.2, 30.3
  and over 40 seconds before the names were made, and take 0.9, 4.0, 33.4 and over 40 with them.
- **It is not a bound on the error of the number.** `exp(1)` as a number keeps its [guaranteed bound](language.md).
  An `exp` of an unknown has no number until the unknown has one.
- **`log` of a number is still for a positive number,** and still has digits and a bound. `log(0)` is an
  error, as before. The log of a number with no digits is [`exact_log`](#the-log-of-a-number).

## How it is checked

An `exp` atom is `{"exp": P}`, e to the power of the polynomial `P` of earlier atoms. A `log` atom is `{"log": P}`.
The checker keeps both as names that it does not look inside: two formulas with them are the same only if they
are the same with each as a name. So `exp(x + y)` and `exp(x) * exp(y)` are different until the step
`exp_add` says that they are the same. All steps are in [the certificate file](certificates.md#what-is-in-the-file).
The reason that each step is sound, and what was decided against, is [ADR 36](../adr/0036-exp-and-log-of-an-unknown.md).
The names that a proof may have beside those of its claim are in
[ADR 59](../adr/0059-a-name-for-e-to-the-power-zero.md) and
[ADR 55](../adr/0055-names-that-the-laws-of-e-and-log-need.md). That the mean value step takes both is
[ADR 58](../adr/0058-one-step-for-every-function-with-a-rate.md). That an integral takes them is
[ADR 60](../adr/0060-integrals-of-e-logs-division-and-roots.md).
