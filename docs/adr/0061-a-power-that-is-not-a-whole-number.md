# 61. A power that is not a whole number

- **Status:** Accepted. [ADR 72](0072-put-e-and-log-in-for-other-formulas.md) changes "It has the limits of
  `exp` and `log`": `where` and `joined` put such a power in for another name now, and the checker no longer
  refuses it with "is not put in for another value yet". `repeats`, `for_each_n`, an event, and `reaches` still
  refuse it in the prover.
- **Date:** 2026-12-14

## Context

`p ** y` was refused for every power that is not a Python `int`: "the power of an unknown has to be a whole
number". The refusal did not say what to write. And `2 ** n` was not refused at all. It was an error of
Python, `TypeError: unsupported operand type(s) for ** or pow(): 'int' and 'Unknown'`, which breaks the
rule that unreadable input is a `ChemError` that says what to change. The same error came from
`exact("1/3") ** y`, from `quantity("4") ** y`, and, with no unknown at all, from
`quantity("4 m^2") ** exact("1/2")` and `2 ** quantity("3")`.

The cause is in three places. `Unknown.__pow__` took an `int` and nothing else, and `Unknown` had no
`__rpow__`, so Python found nobody to ask for `2 ** n`. `Quantity.__pow__` gave the question back to Python
for every power that is not an `int`. And no test raised a number to an unknown, or anything to a fraction.

There was a reason for whole powers. A formula is a polynomial of names, and a polynomial has whole powers.
The second checker reads no other: "a power is not a whole number above zero". When
[ADR 6](0006-keep-division-exact.md) made `2 ** (1 / 2)` an error, its message already said what such a
power is: "use sqrt(x), or exp(y * log(x)) for x ** y". But `exp` and `log` did not take an unknown then.
They do since [ADR 36](0036-exp-and-log-of-an-unknown.md), and a number has an exact log since
[ADR 56](0056-a-word-for-the-exact-log-of-a-number.md). So everything that a power is made of was in the
language, and `**` did not use it.

## Decision

**`**` on an unknown takes a whole number, another exact number, or a formula as the power.** What it makes
depends on the power, and nothing else:

| The power | What `p ** power` is | The base |
| --- | --- | --- |
| a whole number, however it is written: `3`, `-2`, `exact("2")`, `4 / 2`, `y - y + 2` | the product, as before | any, with any unit |
| a half: `exact("1/2")`, `exact("-3/2")` | `sqrt(p) ** k`, with the root that `sqrt` gives | shown not to be below zero; its unit is halved |
| anything else: `y`, `integer("n")`, `exact("1/3")` | `exp(power * log(p))` | shown to be above zero; no unit |

- **A number as the base is the same.** `2 ** n` is `exp(n * exact_log(2))`: the base is made a formula, and
  its log is the name that `exact_log` gives. `1 ** y` is 1. `Unknown.__rpow__` does this.
- **It is the formula that it is made of.** `p ** y` and `exp(y * log(p))` are one formula, and so are
  `p ** exact("1/2")` and `sqrt(p)`. It prints as `exp(y log(p))`.
- **A whole power never becomes e to a log.** `p ** 2` is `p * p`, as it was, for a `p` that may be zero or
  below. Where both are in a claim they are joined by the steps that were there: `p**2 == exp(2 * log(p))`
  is shown in 0.1 s.
- **The base is asked once, as `log` asks.** `Unknown.logarithm` is split in two, so that `**` gets the log
  or learns that the base is not shown above zero, and gives a refusal that speaks of the power.

**What is refused,** each with what to change:

- A base that is not shown to be above zero, for a power that is not whole or a half: "cannot raise x to
  the power y: x is not shown to be above zero, and only a whole number as the power takes a base that may
  be zero or below; say when it is, as in `with given(x > 0):`". `x >= 0` and `x != 0` are not enough, and
  neither is `0 ** y` or `(-2) ** n`.
- A half power of what could be below zero, a unit on the base of a power that is not whole or a half, a
  unit on the power, a number with a bound on its error, a float, and what is not a number.

**`**` of an exact number no longer ends in an error of Python.** `exactness.power`, which every `**` of a program goes through, hands a
fraction as the base to the power itself: Python 3.11 makes the fraction a float first, and a float must
not reach a proof. `Quantity.__pow__` takes a power that comes to a whole number, however it is written,
and `Quantity.__rpow__` takes a quantity as the power. Any other power of a number is the error of ADR 6,
with its message, where it was a `TypeError`.

`certificates.py` and `witness.py` are not changed.

## Why it is sound

For a real number `p` above zero and any real `y`, `p` to the power `y` is `e^(y log p)`. That is the
definition, and for a whole `y` it is the product. For `p >= 0`, `p` to the power `k/2` is the root of `p`,
`k` times, which is the same number where `p > 0` and is also there at zero. So each formula that `**`
makes is the power, where the formula has a value.

Nothing is added to what a proof may use. The file has `{"exp": P}` and `{"log": P}`, and the steps of ADR 36
for them. The checker asks of each log that what it is of is shown above zero, by the step `exists` with a
fact `>`. A power in the file is still a whole number above zero, of an atom, and the checker refuses any
other. So the checker cannot be told that `p ** (1 / 2)` is anything: it is told about a root, or about e
to a log.

The base has to be above zero for every power but a whole one and a half. A whole unknown does not change
that. `(-1) ** n` has a value for each whole `n`, and it is not e to anything, so it is refused.

In the tests, the file of `p ** (y + z) == p**y * p**z` is changed in four ways, and that of
`2 ** (n + 1) == 2 * 2**n` in one. Each is refused: the log moved to an unknown that is not shown above
zero, the step that the log has a value cut out, a power doubled so that the sum does not add up, the log
of 2 made the log of -2, and a term given the power `"1/2"`, 0, -1, or a float.

## Consequences

Shown with no hint, each written to a file that `certificates.check` accepts. Times are on one core:

| Claim | Before | Now |
| --- | --- | --- |
| `p ** (y + z) == p**y * p**z` | refused: whole numbers only | shown, 0.1 s |
| `p**y > 0`, `2**y > 0` | refused; `TypeError` | shown, 0.01 s |
| `p ** (-y) == 1 / p**y` | refused | shown, 0.1 s |
| `2 ** (n + 1) == 2 * 2**n` | `TypeError` | shown, 0.2 s |
| `(p ** exact("1/3")) ** 3 == p` | refused | shown, 0.2 s |
| `p**2 * p**y == p ** (y + 2)` | refused | shown, 0.2 s |
| `p**y < 1`, given `p < 1` and `y > 0` | refused | shown, 0.01 s |
| `change(p**y, [(y, 1)]) == p**y * log(p)` | refused | shown, 0.01 s |

False claims are refused with a case, in under 0.1 s: `p**y >= 1` fails for `y = 3, p = 1/5`,
`2**n >= n + 2` fails for `n = 0`, and `(x**2) ** exact("1/2") == x` fails for an `x` below zero.

**Where it stops:**

- **Six laws need a hint.** Each is shown with it, and the checker accepts the file, so no step is missing.
  The search is what does not find them: the gap of the two powers is a product, such as
  `(y - z) * log(p)`, and the order of two powers is looked for only as a sum of known facts.

  | Law | Given | What helps | With it | Without |
  | --- | --- | --- | --- | --- |
  | `(p**y) ** z == p ** (y * z)` | | `log(p**y) == y * log(p)` | 0.3 s | not shown, 13 s |
  | `(p * q) ** y == p**y * q**y` | | `log(p * q) == log(p) + log(q)` | 1.2 s | not shown, 22 s |
  | `(p / q) ** y == p**y / q**y` | | `log(p / q) == log(p) - log(q)` | 2.1 s | not shown, 3 s |
  | `p**y > p**z` | `p > 1, y > z` | `log(p) > 0` | 0.1 s | not shown, 9 s |
  | `p**y >= 1` | `p >= 1, y >= 0` | `log(p) >= 0`, `y * log(p) >= 0` | 0.1 s | not shown, 5 s |
  | `p**y > q**y` | `p > q, y > 0` | `log(p) > log(q)`, `y * log(p) > y * log(q)` | 0.1 s | not shown, 6 s |

- **It has the limits of `exp` and `log`.** A formula with such a power is not put in for another name, so
  `.where`, `repeats`, `for_each_n`, an event, and `reaches` refuse it.
- **A half and a third are two rules.** `sqrt(p) == exp(log(p) / 2)` is shown, and takes 68 to 82 s. That is
  why a half is the root. A quarter does not meet a root of a root: `sqrt(sqrt(p)) == p ** exact("1/4")` was
  not shown in 95 s, and `sqrt(p) ** 3 == exp(3 * log(p) / 2)` not in 120 s.
- **`2 ** n >= n + 1` for a whole `n >= 0` is not shown.** Induction is closed, as `repeats` refuses a formula
  with `exp` in it. It does not need induction: for a real `y >= 1`, `2**y` is `2 * 2 ** (y - 1)`, which is at
  least `2 * (1 + (y - 1) * log 2)`, and `log 2 >= 1/2`. With those as hints, `2**y >= y + 1` is shown in 50 s.
  For a whole `n` the prover would also have to show `n >= 1` from `n > 0`. The checker has that step, and
  the prover does not write it.
- **Bernoulli's inequality for any power, `(1 + x) ** y >= 1 + y * x`, needs five hints.** Where
  `1 + y * x > 0`, the tangent of the log gives `log(1 + y * x) <= y * log(1 + x)`. With
  `log(w / u) <= w / u - 1`, `log(w / u) == log(w) - log(u)`, `log(1 / u) <= 1 / u - 1`,
  `log(1 / u) == -log(u)` and `log(w) <= y * log(u)` for `u = 1 + x` and `w = 1 + y * x`, it is shown in 53 s.
  Where `1 + y * x <= 0` it is shown at once.
- **A number to a number is as it was.** `2 ** (1 / 2)` is the error of ADR 6. This gives no digits.

## What we decided against

- **A new atom for a power, `{"pow": [P, Q]}`.** Each law of it would need a step in the checker, and
  `exp_add`, `exp_log` and `exp_mono` are those steps already. It is a rule in the checker for nothing new.
- **A word `power(p, y)`, with `**` left as it was.** Two ways to write one thing. `**` would still need a
  refusal that names the word, and ADR 6 has said since the start that `x ** y` is `exp(y * log(x))`.
- **Every fraction as e to a log.** One rule in place of two. But a half would then take over a minute to
  meet `sqrt`, would not be there at zero, and would take no unit.
- **Writing `(p**y) ** z` as `p ** (y * z)` when it is made,** or `log(exp(u))` as `u`. The file would state
  another formula than the program has. ADR 36 decided against that for `exp(a) * exp(b)`.
- **A cube root as an atom,** as the square root is. It is a new kind of atom in the checker.
- **`(-1) ** n` for a whole `n`.** No name in the language is its value, and a name for it is a new kind of
  atom in the checker.
- **Digits for `2 ** (1 / 2)`,** as `sqrt(2)` has. ADR 6 stands: a program says which function it means.
- **Catching every `TypeError` of `**` in one place.** It would also hide a mistake inside a power. Each
  kind of value answers for itself, and what is not a number at all stays an error of Python.

## Left for later

- A search for the order of two powers whose gap is a product: a factor times a log with a sign, or times
  what a law says is zero. It would show the six laws above with no hint.
- The step of the checker that a whole number above zero is at least 1, written by the prover.
- Bernoulli's inequality and `2 ** y >= y + 1` as theorems of the library, once they are fast.
- A proof that the prover writes and the checker refuses, which was there before this: Bernoulli as one
  theorem with `if 1 + y * x > 0:` and the five hints. The checker says "e to a power, or a log, is not put
  in for another value yet". As two theorems, both are accepted.
- `(-1) ** n`, and roots other than the square root.
- `%`, `//`, `divmod` and `round` of an unknown or a quantity are still an error of Python, as `**` was. They
  have no meaning here, so each needs a refusal that says what to write.
