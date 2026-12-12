# 32. Multiply the given facts, and add no rule

- **Status:** Accepted
- **Date:** 2026-12-12

## Context

Lean has two tactics that prove most small inequalities: `positivity`, which reads from the shape of a formula that
it is not below 0, and `nlinarith`, which multiplies pairs of hypotheses (and a hypothesis with the negation of the
goal) and gives the products to a linear search as hints. The proofs of the three-body research have long
`using=[...]` lists, and many entries are such a product or such a sign.

Before changing anything we counted. The three files `fact_zero_push`, `fact_zero_one_leaves` and
`fact_steady_pairs` have 31 calls of `show` with `using`, with 90 entries in all. We ran each call again with one
entry left out at a time, from the first to the last, and left it out if `show` still succeeded
([`measure.py`](../research/positivity/measure.py), with copies of the three files beside it). With the search of
[ADR 26](0026-search-further-for-proofs.md), as it was, **82 of the 90 entries were already not needed**. The
search had grown since the lists were written. The 8 that were needed are in four calls:

| What was needed | How many | Why the search stops |
| --- | --- | --- |
| a step in a chain, such as `p2 <= G2` from `p2 * w2 <= G2` and `w2 >= 1` | 6 | A real lemma. Another fact has to be shown first, and this is not about signs |
| `(D - 3 q^2 N)^2 >= 0`, the square of the goal itself | 2 | With the lemmas of the same call left out, the search runs for 28 seconds and fails |

Then we asked the search for what a reader would expect it to do, in 26 small claims. Most were shown already:
`a * b * c > 0` from three signs, `sqrt(X) * sqrt(Y) > 0`, `(X + 1) / (Y**2 + X) > 0`, `a / d >= b / c` from
`a >= b > 0` and `c >= d > 0`. The ones refused were all products of three given facts, or a fact times the square of another: `(a - b)**3 >= 0` from `a >= b`,
`(a - b)**2 * (c - d) >= 0`, and `(a - b) * (c - d) * (e - f) >= 0` from three given facts.

## Decision

The search changes, and what a proof is does not. `_adds_up`, the written proof and `certificates.py` are as
they were. There is no new rule, no new step, and no new word.

When every other try has failed, one more is made, `_found_by_products`:

- **Products as facts.** The given facts that say more than the sign of a name are taken, those about the names of
  the goal first, and at most 10. Their products of two, of three, and of four (a product of two products) are made,
  with at most 160 in all, none of a degree above the goal's or the highest fact's. A product of strict facts is
  strict. Each is a fact with a proof of its own: one part, which is the facts that it is the product of. So it
  is as sure as they are, and whoever writes the proof down writes that part, a step `sum` that the checker has.
- **Squares as hints.** The goal, and each of those facts, is offered as a square, which the search multiplies by
  names as it does for a hint in `using`.
- **The negation.** The same is done once more with the negation of the goal as a fact, which is nlinarith's
  product with the negated goal. The search is then for `0 > 0`.
- **Only a quick search.** Each fact once, times a product of names. Not each pair of facts: the products are the
  pairs.

## Why it is sound

A fact is added without proof only if it is not used. So the question is whether a fact that is used was ever
added without a proof, and it was not:

- The search offers facts and squares, and an exact linear program picks the shares. Then `_adds_up` adds the parts
  and compares the sum with the goal, using only the facts that are in the list. That check is the same as before.
- Each product fact has a proof, which is a `Sum` with one part. `Book` writes it as a step `sum` of the facts that
  it is made of, and `certificates.py` checks that a step `sum` is the sum of its parts, each a number above zero
  times facts times squares, with a fact being strict only if all that it is the product of are. No product
  stands without that step.
- A broken proof is refused by the checker as any other is. [The tests](../../tests/test_products_of_facts.py)
  broke 356 steps, in six ways (a number doubled, a term turned, a number added, a fact dropped, a fact put for
  another, a square put in), in the written proofs of eight claims. All were refused.

## Consequences

- Each of the claims above is shown with nothing in `using`. Of the 8 entries of the three-body files that were
  needed, none was in the way of this: all 8 are steps of a chain, which a product of facts does not make
  ([the numbers](../research/positivity/README.md)).
- **What it costs.** It costs only where all else failed, so a claim that is shown, or refuted by a case, pays
  nothing. A claim that fails pays for one more
  search, of 10 facts and 160 products at most: 8.35 to 8.85 seconds for a long chain of given facts (+6 percent), and
  0.18 to 0.67 for a short one ([`cost.py`](../research/positivity/cost.py)). The three three-body files take the
  same time as before (11.8, 1.7 and 0.3 seconds).
- Of 14 claims that must be refused, none is shown. Of 840 claims of a grid, 107 are shown, and none of them fails
  in a case of the grid, which has 15,625 ([the tests](../../tests/test_products_of_facts.py)).

## What we decided against

- **A rule that a product of facts is a fact.** It is what `nlinarith` does, as a step of the proof. But
  the sum with one part says the same, so nothing that is trusted grows.
- **All products of all pairs, in the first round.** It grows with the square of the facts, and the searches that
  succeed already pay nothing for it. So it is the last try, and it has caps.
- **`positivity` as a pass of its own.** Signs of names, squares, sums and products of what is not below 0, roots,
  and quotients of what is above 0 are already found, as the sum of parts times names (26 claims were tried). A
  pass that read the shape would find nothing more, and would be one more thing to keep true.
- **`exp` and `log` of an unknown.** Lean's `positivity` knows `exp x > 0`. Here `exp` takes a number only, and
  a fact that `exp x > 0` for an unknown `x` would need a new rule in the checker, as ADR 26 said.

## Left for later

- Products of five facts or more, and products in which a fact is used with a power above 2, such as `(a - b)**5`.
- Chains such as `p2 <= G2` from `p2 * w2 <= G2` and `w2 >= 1` are shown when each fact is given, and not when
  `w2 >= 1` has to be shown first from facts that are about other things. That is a lemma, and a lemma is a
  `using` entry, and it should stay one.
