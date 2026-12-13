# 31. Bigger term by term, and no rule is new

- **Status:** Accepted
- **Date:** 2026-12-12

## Context

Lean's `gcongr` shows `a * c <= b * c` from `a <= b` and `c >= 0`, `a^2 <= b^2` from `0 <= a <= b`, and so on
through sums, products, powers, roots and quotients: this side is larger part by part, so the whole is larger.
The three-body proofs carry long `using=[...]` lists that do this by hand, one step at a time.

A proof of a claim for every case is a sum of parts, each a number above zero times facts that are given times
squares ([ADR 18](0018-prove-every-case-in-python.md)). The search multiplies a fact by a product of names, and
since [ADR 32](0032-multiply-the-given-facts.md) up to four given facts by each other, as a last try. A product
of sums that is larger part by part, but with degree six, is out of reach of both: the `(b + d)**3 * (f + d)**3 -
(a + c)**3 * (e + c)**3` of `a`, `c`, `e` not below zero and each below `b`, `d`, `f` has a proof of two parts per
step only if the steps are named, as `using=[...]` names them by hand.

## Decision

The search gets one more step, after the search that was there and only if that refused the claim. No rule of
proof is new, and `certificates.py` is as it was.

- **A formula keeps how it was written.** An `Unknown` has a `shape`: `+`, `neg`, `*`, `^`, `inv` or `sqrt`,
  with the formulas it was made of. A `Claim` made by `<`, `<=`, `>` or `>=` keeps its two sides. Neither is
  looked at by the proof. The meaning of a formula is its top and what it is divided by, as before.
- **Smaller claims.** `monotone.py` reads the two sides of a refused claim. Where both are sums it pairs their
  terms (a term with a minus sign turns its pair round). Where both are products, powers or quotients it cancels
  what is on both sides, pairs the rest, and goes one factor at a time: from `P <= Q` and `x <= y` it asks for
  `P x <= Q y`, with `x >= 0` and `Q >= 0`, or with `y >= 0` and `P >= 0`. `1 / a <= 1 / b` asks for `b <= a`
  and `b > 0`, and `sqrt(a) <= sqrt(b)` for `a <= b`. A sign is shown from the parts of what it is about.
  It goes into each pair in the same way.
- **Each one is a claim.** Every part is shown by the search, as any claim is, and then given, as `using`
  gives a claim that it shows first. The proof of the large claim is the ordinary one, and lists the parts
  among what is given, each with the proof it was shown by. The written proof has no new kind of step.
- **Only a few facts are given to each part.** A part is shown with just the claims that it follows from, such
  as `P <= Q`, `x <= y` and two signs. A proof from some of what is given is a proof from all of it, and the
  written proof says which. This makes the second round of the search, which multiplies two facts, short. With
  all that is given it took 25 seconds for a part of degree four, and fails for degree five.
- **It comes last.** What the search showed before it is shown as it was, in the same time, with the same
  proof. The step runs only for a claim that was refused, and a claim that is false is refused by a case first.
- **Budget.** At most 80 parts are tried for one claim, and shapes inside shapes are followed 12 deep.

## Consequences

- Refused by main (with ADR 32), shown now, with `a`, `c`, `e` not below zero and each below `b`, `d`, `f`:
  `(a + c)**3 * (e + c)**3 <= (b + d)**3 * (f + d)**3` (main refuses in 7 s, now shown in 24 s),
  `(a + c)**2 * (c + e)**2 * (e + a)**2 <= (b + d)**2 * (d + f)**2 * (f + b)**2` (13 s, now 15 s) and
  `(a + c + e)**6 <= (b + d + f)**6` (10 s, now 18 s). Still refused by both: a quotient of three products of sums
  with squares (more than 150 s on each). Shown by both in the same time: products of two or three sums, the fifth
  power of a sum of three, a sum of cubes, square roots of products.
- **The three-body files: nothing.** The 104 entries of the `using` lists in `fact_zero_one_leaves`,
  `fact_zero_all_part` and `fact_a_motion_exists` were taken out one at a time, and then as many together as
  the checker still took. On main with ADR 32, 21, 40 and 38 one at a time (99 of 104) and 17, 38 and 38 together
  (93 of 104). With this step: the same numbers, the same entries that stay, and the same time for the file with
  the entries that stay (12.5 s and 12.3 s, 2.7 s and 2.7 s, 3.6 s and 3.2 s). The 11 that stay are not part by
  part steps: helper theorems (`_triangle`, `_no_margin`), a step from `a^2 <= b^2` back to `a <= b`, `1 / (R - r)
  <= 2 / R` that needs `16 r <= R` and is no pair of parts, and facts that the file only assumes.
- **A refused claim pays.** A claim that stays out of reach is searched as before, and then the parts are
  shown. A fourth of a minute more is typical, and the quotient above takes the whole budget.
- **An attack.** See the pull request: false claims that look part by part, and random ones that were checked
  on 28,561 exact cases each. Five ways of breaking a written proof are refused by `certificates.py`.

## What we decided against

- **A new rule in the checker for "larger part by part".** It is the honest name, and a rule that `gcongr`
  has. But then `certificates.py` grows with a rule about shape, and a wrong shape would need a wrong proof to
  be trusted. As claims that are shown first, the shape is no more than a way to guess the claims.
- **Giving all that is given to each part.** It is simpler, and it took 25 seconds a part where this takes 0.1,
  and failed for a fifth power.
- **Running it first.** A claim that was shown before could then be shown later, or with a different proof, as
  more facts make the long search wider. We keep every proof that was found as it was.
- **`gcongr` with the side goals as errors.** A side goal that cannot be shown here only means that the claim is
  refused as before.

## Left for later

- Steps that are not part by part, such as `1 / (R - r) <= 2 / R` from `16 r <= R`. They need a bound on a part
  that is not one of the parts.
- Steps back from squares: `a <= b` from `a^2 <= b^2` and `b >= 0`.
- `if x > 0:` and `assert` ask `Claim.__bool__` and do not use this step, as they run it often. Only `show` does.
- Unlike terms in a sum are paired in order, after those of the same shape. A claim that needs another pairing
  is refused.
