# Products of given facts: what was measured

[ADR 32](../../adr/0032-multiply-the-given-facts.md) says what changed. These are the numbers.

## How many `using` entries can go

`measure.py` runs each `show(claim, using=[...])` of three files of the three-body research again, with one
entry left out at a time, from the first to the last, and keeps it out if `show` still succeeds. The files are
copies, in `threebody/`, and were not edited. Theorems in `using` are never left out. `happens`, `lasts` and
`settles` also take `using`, and those are not counted.

| | calls | entries | still needed |
| --- | --- | --- | --- |
| `fact_zero_push` | 6 | 16 | 0 |
| `fact_zero_one_leaves` | 12 | 35 | 2 |
| `fact_steady_pairs` | 13 | 39 | 6 |
| all | 31 | 90 | 8 |

The count is the same before and after this change: **82 of 90 were already not needed** with the search of
[ADR 26](../../adr/0026-search-further-for-proofs.md), and the products did not change that. The 8 left are in four
calls, and none is a product of facts that are given. Each is a step of a chain, which the research gives as a
lemma, as `p2 <= G2` (from `p2 * w2 <= G2` and `w2 >= 1`, and `w2 >= 1` has to be shown first from facts about
other names), or `R * f * R'^2 >= rho * u^2 / 4`. A lemma is what `using` is for. The search with the lemma left
out of the call that needs it runs for 28 seconds and fails.

Running the three files takes the same time before and after: 11.8, 1.7 and 0.3 seconds of processor time. All of
their `show` calls end before the last try is reached.

## What the products do show

`tests/test_products_of_facts.py` has 10 claims that were refused and are shown now, such as `(a - b)**3 >= 0` from
`a >= b`, `(a - b)**2 * (c - d) >= 0` from `a >= b` and `c >= d`, and a product of four given gaps. Their proofs
are written down and checked by `certificates.py`.

## What it costs

`cost.py`, in seconds of processor time, for one `show`, without and with the last try. The last try is made
only when all else has failed.

| Claim | Without | With |
| --- | --- | --- |
| `(a - b)**3 >= 0` from `a >= b` | refused, 0.03 | shown, 0.02 |
| `(a - b) * (c - d) * (e - f) >= 0`, three given | refused, 0.08 | shown, 0.07 |
| product of four given gaps | refused, 0.44 | shown, 0.44 |
| `(a - b)**2 * (c - d) >= 0` | refused, 0.07 | shown, 0.05 |
| `a * c * e >= b * d * f` from six facts | refused, 0.08 | shown, 0.07 |
| product of five gaps (not tried) | no answer, 0.18 | no answer, 0.67 |
| true, long chain of 7 given facts | no answer, 8.35 | no answer, 8.85 |
| three claims that were shown before | shown, 0.05 to 0.17 | the same |

A claim that is shown or refuted before the last try pays nothing. A claim that fails pays for one more search:
**+6 percent** for a long chain, **3.7 times** for a short one (0.5 seconds more). The last try is capped at 10
facts and 160 products.
