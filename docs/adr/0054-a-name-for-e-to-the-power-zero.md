# 54. A name for e to the power zero

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

`show(exp(x) * exp(-x) == 1)` was refused. The prover looked for 38 seconds and said that it may still be true.

[ADR 36](0036-exp-and-log-of-an-unknown.md) gave the prover the law `e^(a + b) = e^a e^b` as a fact between three
names, and only where all three are in the claim. Here the two powers add up to 0, and the third name would be
e to the power 0. No claim can have it: `exp` of 0 is written as the number 1 when the formula is made. So the
law had nothing to be about, and the step `exp_zero` of the checker, which says that e to the power 0 is 1,
was never written by the prover. Only hand-written proofs in the tests used it.

ADR 36 left "laws that the search does not make names for" for later. This is the smallest of them.

## Decision

**The prover names e to the power 0, for a proof to go through, and nothing else.**

- `_e_to_zero` in `prover.py` makes the name. It is an e to a power like any other, with the formula 0 as its
  power. `exp(0)` in a program is still the number 1, so no formula of a program has the name.
- Where two names `e^a` and `e^b` are in the claim or in what is given, and `a + b` is the formula 0,
  `_opposite_powers` offers `e^a e^b - 1 >= 0` and `1 - e^a e^b >= 0` to the search. Each is the sum of two
  steps: `e^0 = e^a e^b`, by the law of sums, and `e^0 = 1`. The name cancels in the sum, so the search works
  with the two names that it had, and has two more facts about them.
- The witness writes the atom `{"exp": []}` and the steps `exp_add` and `exp_zero`. Both steps were in
  `certificates.py` already. That file does not change.
- The prover adds the two steps up itself before it offers the fact, and offers nothing if they do not give it.

## Why it is sound

`e^a e^(-a) = e^0 = 1` for every real `a`. The checker does not take it from the prover: `exp_add` asks that the
power of the first atom is the sum of the other two, and `exp_zero` asks that the power is the formula 0. A proof
in which `e^(-x)` is changed to `e^(-2 x)` is refused with "the powers do not add up", and one in which e to
the power 0 is changed to `e^x` is refused too. Both are tests.

## Consequences

Measured on this change and on `main` before it, each claim with a limit of 25 seconds:

| Claim | Before | Now |
| --- | --- | --- |
| `exp(x) * exp(-x) == 1` | refused after 38 s | shown, 0.02 s |
| `exp(x - y) * exp(y - x) == 1` | not shown in 25 s | shown, 0.04 s |
| `exp(x) ** 2 * exp(-x) ** 2 == 1` | not shown in 25 s | shown, 0.03 s |
| `((exp(x) + exp(-x)) / 2) ** 2 - ((exp(x) - exp(-x)) / 2) ** 2 == 1` | not shown in 25 s | shown, 0.03 s |
| `exp(-x) == 1 / exp(x)` | refused after 42 s | shown |
| `exp(-x) < 1 / 2`, given `exp(x) > 2` | refused after 13 s | shown |

Forty random powers in `x` and `y` are in the tests: e to each times e to its opposite is shown and checked a
second time, and with something more in the second power the claim is refused with a case in which it fails.

Still not found, as each needs another name that the search does not make:

- `exp(x) * exp(y) * exp(-x - y) == 1`, `exp(2 * x) * exp(-x) * exp(-x) == 1`, and
  `exp(x + y) * exp(-x) * exp(-y) == 1`. None was shown in 25 seconds, before or now. Each needs e to a sum of
  two of the powers.
- `exp(-x) <= 1` for `x >= 0`. It is refused in 0.3 seconds. With `exp(x)` in the claim, as in
  `exp(-x) <= exp(x) * exp(-x)`, it is shown.

## What we decided against

- **Writing `exp(a) * exp(-a)` as 1 when the formula is made.** ADR 36 decided against joining e's in the
  formula, as the prover would then write another formula than the program has. That still holds.
- **Making a name for e to every sum of two powers.** It would find the products of three, and it is what the
  rest of this work needs. It adds a name and a law for each pair, so the search grows with the square of the
  number of e's. That needs a limit and a measurement of its own, and is left for the next change.
- **A new step in the checker for `e^a e^(-a) = 1`.** The two steps that are there show it.

## Left for later

Both are done in [ADR 55](0055-names-that-the-laws-of-e-and-log-need.md).

- Names for e to a sum of powers, for products of three and more.
- `exp(-k * t) <= 1` for `k >= 0` and `t >= 0`, which needs e to the power 0 beside one e, and the order
  of the two powers from what is given, where it is not itself given.
