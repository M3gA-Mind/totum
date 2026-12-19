# 56. A word for the exact log of a number

- **Status:** Accepted
- **Date:** 2026-12-14

This record describes the original implementation. Checked [logarithm bounds](../specs/exp-log/exact-log.md) and symbolic products with
[`pi`](../specs/language/numbers.md#exact-amplitudes) now cover the two extensions
listed at the end of this record.

## Context

A half-life is `log(2) / k`, and a pH is a log over `log(10)`. Neither could be stated in a proof for every
case. `log(2)` goes to `functions.log`, which gives a number with digits and a bound on its error, and the
prover refuses such a number: "0.6931471806 ± 4.1e-11 is not exact, so nothing can be proved for every case
with it". That is right, as no digits of `log(2)` make `exp(-log(2))` equal to a half.

The exact log was there already. [ADR 36](0036-exp-and-log-of-an-unknown.md) makes a name for the log of any
formula that is shown to be above zero, and `x - x + 2` is such a formula. So `log(x - x + 2)` is the exact
log of 2: e to it is 2, and the second checker asks only that 2 is above zero. The language had no word
for it. `pi` had the same gap, and [ADR 34](0034-exact-waves-at-a-symbolic-angle.md) closed it with `pi_angle`.

Trying the word on a half-life showed three more things, each from before this change:

- `exp(-3 * log(2)) == 1 / 8` was not shown. It needs e to the opposite power, `e^(3 log 2)`, which is 8.
  [ADR 55](0055-names-that-the-laws-of-e-and-log-need.md) does not make that name.
- From `x > log(2)`, `x > 0` was not shown. The log of 2 is above zero as 2 is above 1, and ADR 55 holds a
  log against 0 only where the goal has a log.
- A false claim with a true equality of logs as a hint was searched for minutes, and then called open. A
  hint is shown, and then given. A case that refutes a claim has to meet what is given beyond doubt, and
  `log(6) - log(2) - log(3)` comes to zero with a bound on its error, so no case ever met it. One such
  claim took 163 seconds to refuse. Before ADR 55 such an equality could not be shown, so it could not be
  a hint.

## Decision

**`exact_log(n)` is the natural log of an exact number above zero, as a name.** It is in `prover.py` beside
`pi_angle`, and `from totum import *` gives it. It makes the formula of the number and takes its log, as
`log` does of an unknown, so it is the same name as `log(x - x + n)`.

- It takes a whole number, a fraction, or an exact number without a unit. `exact_log(1)` is 0.
- It refuses zero and below, a number with a bound on its error, a number with a unit, an unknown, and
  what is not a number. Each refusal says what to write: for a number with a bound, and for an unknown,
  that is `log`.

**Two more names are made when a search finds nothing** (`_names_that_help`, as in ADR 55):

- e to the opposite power, beside e to a power in which a log alone has a number below zero. `e^(-2 log x)`
  is then one over `e^(2 log x)`, which `_e_to_logs` says is `x^2`.
- the log of e to the power 0, which is 0, where the log of a number is among the names. `log_mono` then
  puts that log and 0 in the order of the number and 1.

**A claim that was shown is met in a case unless it fails there beyond doubt** (`_is_met`). A shown claim
follows from the claims before it, so it holds wherever they do. Where its value cannot be told from zero,
it counts as met. A claim that is only given still has to hold beyond doubt. A shown claim that fails in
the case, with digits that say so, or that has no value there, is not met.

**A false claim with no unknown says so.** A case is a number for each unknown. With none there was nothing
to list, and the refusal ended in "it fails for" and nothing more. It now reads "does not hold: there is
no unknown in it, and it is false". Such claims were rare before, and are what a wrong claim about
`exact_log(2)` is.

`certificates.py` is not changed. The atom is `{"log": [["2", []]]}`, with the step `exists` and the step that
2 is above zero.

## Why it is sound

The log of a number above zero is a real number, and the checker asks for the proof that the number is above
zero, as it does of every log. The word adds no step and no fact: what is shown of `exact_log(2)` comes from
`exp_log`, `log_mono`, `log_bound`, and the other steps of ADR 36, each worked out by the checker from the
atoms. The two new names are names of numbers that there are, as in ADR 55.

The change to `_is_met` decides only which cases are taken to meet what is given. A case is used to refuse
a claim, to say where a search is made, and to ask that what is given can be true. No proof is made of one,
and a proof that is found goes to the checker as before.

In the tests, a file is changed in four ways and each is refused: the log of 2 made the log of 3, the log
made that of a number below zero, the step that the log has a value cut out, and a half-life made to leave
a third.

## Consequences

Shown now, each written to a file that `certificates.check` accepts:

| Claim | Before, with `log(x - x + 2)` for the word | Now |
| --- | --- | --- |
| `n * exp(-k * (exact_log(2) / k)) == n / 2`, given `k > 0` | shown | shown, 0.1 s |
| `n * exp(-k * (3 * exact_log(2) / k)) == n / 8` | refused, 1.3 s | shown, 0.1 s |
| `exp(-2 * log(x)) == 1 / x ** 2`, given `x > 0` | not in 40 s | shown, 0.2 s |
| `exp(-log(x) - log(y)) == 1 / (x * y)` | not in 40 s | shown, 0.5 s |
| `x > 0`, given `x > exact_log(2)` | refused, 0.3 s | shown, 0.2 s |
| `-log(x / 10) / exact_log(10) == -log(x) / exact_log(10) + 1` | shown | shown, 1.4 s |
| `exact_log(6) == exact_log(2) + exact_log(3)` | shown | shown, 0.4 s |
| `exact_log(2) <= 5 / 6`, with the split into `4/3` and `3/2` as a hint | shown | shown, 0.4 s |

The 61 claims of ADR 55 give the same answers as before: 43 of 47 true ones shown, and all 14 false ones
refused. Random products and orders of logs of numbers are in the tests, each with a false one beside it.

A false claim with a shown equality of logs as a hint is refused with its case in under a second, where it
took 163.

**Where it stops:**

- **No digits.** `exact_log(2) < 1` is not shown without a hint, nor `exact_log(2) >= 1 / 2`, nor
  `exact_log(3) > 1`. A bound is shown by hand from the logs of factors, each below its number less one.
- **Not given as an equality.** `with given(t == exact_log(2) / k):` is refused with "no case was found",
  as no fraction for `t` meets it. The half-life is written as a formula. This holds of any equality that
  is given with e or a log in it, but for the few that a fraction meets, such as `t == exp(x)` at `x = 0`.
- **After more than a half-life, less than half is left** needs the hint `exp(-exact_log(2)) == 1 / 2`.
- **No word for e to a number.** `exp(1)` has digits.

## What we decided against

- **Making `log(2)` itself exact.** `log` of a number gives digits with a guaranteed bound, and the library
  and the experiments compute with them. `pi` and `pi_angle` are two words for the same reason.
- **A word `exact(2)` that makes any number a formula,** so that `log`, `exp`, and `sqrt` of it are all names.
  It is more than the log needs, `exact` is already the word for an exact number from text, and each of those
  would need its own look at what a proof can then say.
- **Letting `exact_log` take an unknown.** `log` does that, and two words for one thing help nobody.
- **Digits for the name,** so that `exact_log(2) > 0.69` is shown. The checker would need a bound on the error
  of a series, which ADR 36 decided against. It is a rule in the checker, and so a change of its own.
- **A case with `log(2)` in it as a value,** so that a time can be given as a half-life. A case is a
  fraction for each unknown, and what is given is worked out there with digits. An equality with a log
  would have to be met by form, not by digits. That is a change to how cases are found, and is left.
- **Dropping shown claims from a case altogether.** The names of all claims are drawn in one order, and a
  case that a refusal names would change. Only how a shown claim is judged is changed.
- **e to the opposite power beside every e.** ADR 55 measured that it crowds the search. Here it is made
  only where the opposite is e to a sum of logs, for which there is a fact with its proof.

## Left for later

- Digits for the log of a number, with a rule in the checker.
- A case that meets an equality with a log in it.
- A word for e to a number, if a law needs one.
- `pi` with an unknown, as in `pi * r ** 2 > 0`: a decision about `pi_angle`.
- The library's `kinetics` and `decay` written with these, so that their half-lives are theorems for every rate.
