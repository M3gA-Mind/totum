---
description: How geometric_sum and power_series_tail bound a sum of any number of terms, and the tail of a power series, as a repeats claim.
---

# Sums of any number of terms, with a bound

Three words show bounds on series. All three use
[`repeats`](every-case/steps.md), with the steps and what each step keeps written out for
you. The indexed prefix proofs below also use `repeats`, and
[the second checker](certificates.md) takes it as that.

```python totum
ratio, first = unknown("ratio"), unknown("first")


@theorem
def a_geometric_sum_is_at_most_the_first_term_over_one_less_the_ratio():
    """first (1 + r + r^2 + ...), for 0 <= r < 1, is at most first / (1 - r)."""
    with given(ratio >= 0, ratio < 1, first >= 0):
        return geometric_sum(ratio, first)
```

## `geometric_sum(ratio, first=1)`

The sum so far `S` starts at 0 and the next term `T` at `first`. A step makes `S` into `S + T` and `T`
into `ratio * T`. After n steps `S` is `first * (1 + ratio + ... + ratio^(n-1))` and `T` is
`first * ratio^n`. After any number of steps:

```text
T >= 0,   S >= 0,   (1 - ratio) S + T == first,   (1 - ratio) S <= first.
```

The last is `S <= first / (1 - ratio)`, with no division in it. The proof needs `ratio >= 0` and `first >= 0`
to be given. The word also asks for `ratio < 1`, and refuses without it. With a ratio of 1 or more the
claim is true but says nothing, so it is not made.

## `counted_geometric_sum(ratio, first=1)`

The sum of `first (k + 1) ratio^k`: a count that grows by one with each step, weighed by a ratio. It is what
a sum over the walls of each length of a lattice model, or over a chance that has run for k steps, turns into.
The sum so far `S` starts at 0, the next term `T = first (n + 1) ratio^n` and `G = first ratio^n` both at
`first`. A step makes `S` into `S + T`, `T` into `ratio T + ratio G`, and `G` into `ratio G`. After any number of
steps:

```text
T >= 0,  G >= 0,  S >= 0,  (1 - ratio)^2 S + (1 - ratio) T + ratio G == first,  (1 - ratio)^2 S <= first.
```

The last is `S <= first / (1 - ratio)^2`. It asks for `ratio >= 0` and `first >= 0` to be given, and for
`ratio < 1`, as `geometric_sum` does. `S` is a sum from k = 0, so `r S` is a sum of `k r^k` from k = 1. The
library program `peierls_order` uses it for the walls round a spin of an Ising sheet.

```python totum
ratio, first = unknown("ratio"), unknown("first")


@theorem
def a_counted_sum_is_at_most_the_first_term_over_one_less_the_ratio_squared():
    """first (1 + 2 r + 3 r^2 + ...), for 0 <= r < 1, is at most first / (1 - r)^2."""
    with given(ratio >= 0, ratio < 1, first >= 0):
        return counted_geometric_sum(ratio, first)
```

## `power_series_tail(point, size, shrink, majorant, coefficient, power=1, power_size=1)`

A tail of the series `sum a_k x^k`, from a bound on the coefficients. Take `x` as `point`, with
`-size <= point <= size`. The bound on the row is `|a_k| <= C rho^(-k)`. Write `q` for `1 / rho`, which is
`shrink`. Start the tail at term `n`. Then:

| Argument | What it is |
| --- | --- |
| `point`, `size` | `x`, and `s` with `-s <= x <= s` |
| `shrink` | `q = 1 / rho` |
| `majorant` | `m = C q^n`, the bound on `\|a_n\|`, the first coefficient of the tail. For n = 0 it is `C` |
| `power`, `power_size` | `x^n`, and `p` with `-p <= x^n <= p`. For n = 0 these are 1 and 1, which is the default |
| `coefficient` | an unknown that stands for `a_k`, another number at each step |

Each step assumes `-g <= a <= g`, with `g` starting at `m` and made `q g` by each step. That is the
hypothesis `|a_k| <= C rho^(-k)`. It is the one thing that is not shown.

After any number of terms of the tail, `D` is the sum of `a_(n+j) x^(n+j)` for those terms, and `W` is a
bound that grows with them. The word shows:

```text
-W <= D <= W,    (1 - q s) W + T == m p,    so    (1 - q s) W <= m p.
```

`T` is the bound on the next term. So `|D| <= C (q s)^n / (1 - q s)`, for any number of terms of the tail:
a certified bound on what is left of the series after n terms. The word asks for `q s < 1` to be given, and
refuses without it.

```python
x, s, q, m, a = unknown("x"), unknown("s"), unknown("q"), unknown("m"), unknown("a")


@theorem
def what_is_left_after_any_number_of_terms_is_at_most_c_over_one_less_q_s():
    with given(s >= 0, q >= 0, q * s < 1, -s <= x, x <= s, m >= 0):
        return power_series_tail(x, s, q, m, a, example=[x == 0, s == 0, q == 0, m == 0, a == 0])
```

## Closed forms for indexed prefixes

`sum_prefix` proves a formula for adding the first `n` terms of a sequence whose term depends on
its index. The index starts at zero. For example, the first `n` odd numbers add to `n**2`.

```python totum
n = unknown("n")


@theorem
def odd_numbers_add_to_a_square():
    return sum_prefix(2 * n + 1, by=n, closed=n**2)
```

`product_prefix` multiplies instead, with an empty product of one and dimensionless factors.
Both use `repeats` to show the formula for the empty prefix and after one more term. The
certificate checker verifies those ordinary induction steps. They establish one formula for
every nonnegative integer length. The proof supplies a closed form to check, and the result
is a theorem about the prefix rather than a sum value to put inside another expression.

## Indexed families, sums and products

Use `indexed(n, invariant)` to prove comparisons involving several prefixes of the same
symbolic length. Each family can have an arbitrary value at each index.

```python totum
n = unknown("n")


@theorem
def sum_of_two_families():
    def invariant(i):
        x = i.family("x", "m")
        y = i.family("y", "m")
        return i.sum(x + y) == i.sum(x) + i.sum(y)

    return indexed(n, invariant)
```

The length is one unbounded, dimensionless `unknown`. Totum starts it at zero and adds one at
each step. In the invariant, `i.position` is `n`. A term using that position is evaluated at
each member's index as it enters the prefix. A call to `i.family("x")` supplies the current
member of `x`. Repeating the call with the same name and dimension selects that same member.
Different families and different indices can have independent values. An optional unit gives
the dimension of the member, which also determines the unit of a sum of those members.

| Write | Meaning |
| --- | --- |
| `i.sum(term)` | add the values of `term` at indices `0` through `n - 1` |
| `i.product(factor)` | multiply the values of `factor` at indices `0` through `n - 1` |
| `i.sum(term, through=True)` | split the prefix through `n` into the prefix below `n` plus the term at `n` |
| `i.product(factor, through=True)` | split the prefix through `n` into the prefix below `n` times the factor at `n` |

The empty sum is zero in the term's unit. The empty product is one and all factors are
dimensionless. Terms are polynomials in ordinary unknowns, including family members and the
position. Comparisons can combine any of the resulting prefixes with arithmetic. Return a
comparison or a list or tuple of comparisons from the invariant. Fixed parameters can be
constrained by an enclosing `given`. `using` and `example` follow `repeats`; a supplied example
gives the fixed parameters at the start.

One simultaneous induction establishes linearity and other identities. For the example above,
adding the next `x + y` to one accumulator has the same effect as adding the next `x` and `y` to
their respective accumulators. Every accumulator reads the same family member at a step.
The certificate verifies the index increment, family advances, empty values and fold updates
before checking each invariant at the start and after the step.

The range covers prefixes starting at zero and splitting off the last term. Arbitrary interval
splits, nested folds, division by unknowns in a term, and indexing a family at a different
position are outside this word. The arithmetic expressions produced by the index belong to its
invariant. The result of `indexed` is a `repeats` theorem about every finite prefix.

## What the words ask for

- The theorem is given what the bound needs. `repeats` refuses it if a fact is missing: the signs of `shrink`,
  `m`, the bounds of `point` and `power`. The two words ask for `ratio < 1` and `q s < 1` themselves.
- `coefficient` is one unknown, and no other number is about it.
- `using` is as in `repeats`.
- `example` has a number for each unknown that the theorem has, `coefficient` among them. The start state of the
  unknowns that the word makes is worked out from them. The word makes `geometric_sum_so_far`,
  `geometric_next_term`, and for the tail `series_tail`, `series_tail_bound`, `series_term_bound`,
  `series_majorant`, `series_power`, and `series_power_size`. They cannot be named, so they are not in `example`.

## What it does not do

- **The starting index of a power series tail.** `power`, `majorant`, and `power_size` are inputs standing for `x^n`,
  `C q^n`, and `s^n`. The [`power_series_tail` constructor](../../src/totum/prover/series.py#L167) puts recurrences
  in the certificate: the checker checks that each step
  updates `series_power` by multiplying by `point`, `series_power_size` by `size`, and `series_majorant` by
  `shrink`, and checks the tail and bound claims from those values. It does not check that the three starting
  inputs equal the corresponding powers for one index `n`. The word has no numeric `n` or whole-number exponent
  proof to join them. For `n = 0` the defaults are `1`, `C`, and `1`; this is the zero-index case, not a proof
  for an arbitrary index. Whole-number unknowns and powers with an unknown exponent exist in the language, but
  this series rule does not currently write that proof. Formula construction replay checks
  comparisons within the recurrence proof. The shared starting index would need a separate
  equality linking all three inputs to one `n`.
- **The result is a claim about steps.** `show` and `joined` can use the bound with the starting inputs
  substituted and zero further steps taken. To reuse the bound through further steps, use a
  [same-step induction](every-case/steps.md#what-an-earlier-induction-has-to-be).
- **There is no limit.** The tail is bounded for each number of terms. That `D` has a limit, that the series
  converges, and that the remainder goes to 0 with n are not shown. [`for_each_n`](each-n.md) shows a claim
  from what holds for each n, but it has not been joined to these words.
- **Absolute values are bounded by cases.** Use `abs(x)` in a claim; the prover takes the cases `x >= 0` and `x < 0`.
- **No series with a changing point, or a point that is a complex number.**

The decision is in [ADR 44](../adr/0044-bounds-for-sums-of-any-length.md).
