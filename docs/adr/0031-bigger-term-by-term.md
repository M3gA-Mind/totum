# 31. Bigger term by term, and no rule is new

- **Status:** Accepted
- **Date:** 2026-12-12

## Context

Lean's `gcongr` shows `a * c <= b * c` from `a <= b` and `c >= 0`, `a^2 <= b^2` from `0 <= a <= b`, and so on
through sums, products, powers, roots and quotients: this side is larger part by part, so the whole is larger.
The three-body proofs carry long `using=[...]` lists that do this by hand, one step at a time.

A proof of a claim for every case is a sum of parts, each a number above zero times facts that are given times
squares ([ADR 18](0018-prove-every-case-in-python.md)). It multiplies two given facts, and a fact by a product
of names. `(b + d) * (d + f) * (f + b) - (a + c) * (c + e) * (e + a)` is neither, so
`show((a + c) * (c + e) * (e + a) <= (b + d) * (d + f) * (f + b))` was refused with `a`, `c`, `e` not below
zero and each below `b`, `d`, `f`. Nor is a power of a sum of three, `(a + c + e)**4 <= (b + d + f)**4`.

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

- Refused before, shown now: `(a + c) * (c + e) * (e + a) <= (b + d) * (d + f) * (f + b)` in 2.4 s,
  `(a + c)**2 * (c + e) <= (b + d)**2 * (d + f)` in 2.1 s, `(a + c)**3 * (e + c)**2 <= (b + d)**3 * (f + d)**2`
  in 3.0 s, `(a + c + e)**5 <= (b + d + f)**5` in 14 s, and `(x - y)**3 >= 0` from `x >= y`. Each has
  `a`, `c`, `e` not below zero, and each below `b`, `d`, `f`. A refusal of the first took 1.2 s before.
- **The three-body files.** The 104 entries of the `using` lists in `fact_zero_one_leaves`, `fact_zero_all_part`
  and `fact_a_motion_exists` were taken out one at a time, and then as many together as the checker still took,
  before and after. Before: 20 of 21, 40 of 40 and 38 of 43 one at a time, and 14, 38 and 38 together, so 90
  of 104. After: the same numbers, and the same time (6.8 s and 7.0 s, 2.6 s and 2.7 s, 3.3 s and 3.1 s for the
  whole file with the entries that stay). The search of ADR 26 had already made most of the hand steps
  unnecessary, and what stays is not of this kind: a helper theorem such as `_triangle`, a step from
  `1 / (R - r)` to `2 / R` that is no part-by-part step, a step from `a^2 <= b^2` back to `a <= b` for `b >= 0`,
  and `alpha / r <= W` that is given by the file as it is.
- **A refused claim pays.** A true claim that stays out of reach is searched as before, and then the parts
  are shown, and then it is searched once more. `(a + c + e)**5 <= (b + d + f)**5` was refused in 2.4 s and
  is shown in 14 s. See the pull request for the times of the claims that were drawn at random.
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
