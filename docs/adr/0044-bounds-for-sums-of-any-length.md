# 44. Bound a sum of any length, and the tail of a power series

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

The normal-form charts in the three-body work need convergent power series with explicit bounds, and fifteen
files cite the gap. The language has no limits but the one-way ones of `settles`, no sums with an index, and
no power series. Two questions were open: what the smallest sound piece is, and whether it needs a new rule of
proof.

**It does not.** `repeats` ([ADR 19](0019-prove-any-number-of-steps.md)) already shows claims after any number
of steps, and the checker already takes it. A sum of any length is a state with a total and a next term that
one step updates. Its bound is an invariant. The geometric bound has been in
[`bounces_add_up`](../../examples/bounces_add_up.totum.py) since [ADR 28](0028-let-one-induction-rest-on-another.md),
by hand, in three inductions. The invariants of a tail of a power series were found by hand, shown with
`repeats` as one induction, and written out as a proof file that the checker took. So what is missing is
the invariants as a word, and not a rule.

Two drafts of other rules in this repository accepted false statements, and only an independent review caught
them. A new rule of proof for series would have to add integers, powers with an unknown exponent, and a sum
with an index. Each needs its own argument. We did not add one.

## Decision

Two words in `totum.prover.series`, with no rule of their own:

- `geometric_sum(ratio, first=1)` shows, after any number of steps, `T >= 0`, `S >= 0`,
  `(1 - ratio) S + T == first`, and `(1 - ratio) S <= first`, for the sum `S` of `first * ratio^k` and the
  next term `T`.
- `power_series_tail(point, size, shrink, majorant, coefficient, power=1, power_size=1)` shows, for a tail
  that begins at term n, that `-W <= D <= W` and `(1 - q s) W <= m p`, from `-s <= x <= s`, a bound
  `|a_k| <= C q^k` taken as `each`, and the start numbers. [The spec](../specs/series.md) has the words.

Each calls `repeats` and nothing else. `repeats` is cut into `repeats` and `_repeats(caller, ...)`, as
`gronwall` calls `_lasts`, so that the theorem that used the word is the caller that its evidence is kept for.
Nothing in `repeats` changes.

The words ask for `ratio < 1`, and `shrink * size < 1`, themselves. `repeats` does not need them: the
products are true without them. But `(1 - r) S <= first` with `r = 1` reads `0 <= first`, and a reader would
divide by `1 - r`. A word that is true and says nothing is worse than a refusal. This is a choice of the
word, and does not make `repeats` stricter or laxer.

## Why it is sound

It is `repeats`. Each claim is shown at the start, and for what one step makes of numbers that meet all of
them and `each`. The second checker re-checks that, and it did, in a proof of each word. Nothing is new in the
checker, so no part of `certificates.py` is added. A mistake in `series.py` can make a word refuse what is
true, or say something other than its docstring says. It cannot make a claim that `repeats` does not show.

The one assumption is `each`: `-g <= a <= g`, with `g` starting at `m` and made `q g` by a step. It is the
hypothesis of the majorant, and the checker prints it as `at every step`.

**What the claim means is by reading.** The word is about any state that the steps reach. That the state after
j steps is `sum a_(n+j) x^(n+j)`, and that `m = C q^n`, `power = x^n`, `power_size = s^n`, is not checked: n is not a
number. For n = 0 the start is `m = C`, 1, 1, and the join is empty. For other n the reader joins.

## What we tried to break

- Facts that are not given are refused: 5 sets of what is given for the geometric sum and 6 for the tail,
  and a ratio, or a `q s`, that may be 1 or more (3 more for the tail, 4 more for the sum).
- A proof with a coefficient changed is refused by the checker: the term of the geometric sum, its start, and each
  step of the tail.
- Exact rows at random meet each claim at each step: 200 for the sum, 60 steps each, and the tail for as many
  of 300 draws as have `q s < 1`, 40 steps each. That is a run, and no proof.

## What it does not do, and what a full version would take

- **A sum with an index, `sum_(k<n) f(k)`, as a value** that a claim about numbers could use. The language has no
  whole numbers. It would need an integer sort with induction, `f(k)` as a term of a row, and a rule that
  turns a `repeats` claim into a claim about the n-th state. That rule is where an unsound draft would hide:
  the state after n steps has to be tied to n, and a tie by reading is what we have.
- **A remainder that goes to 0.** `C (q s)^n / (1 - q s)` goes to 0 as n grows, as `(q s)^n` does. It needs
  `(q s)^n` as a number for each n, which is [`for_each_n`](0029-show-a-claim-for-each-n.md) with a `count`
  of `1 / (q s)^n`, and a join to the tail above. Neither is done here.
- **A limit that is a number.** The sum of the series, its value, and that partial sums converge to it. This
  needs the Cauchy property, with the bound above, and completeness of the numbers. The language has no
  completeness. `settles` has one-way limits only, and shows that a bounded monotone thing settles.
- **A radius of convergence, and series in more than one variable.** The normal-form charts need both. The
  second follows from the first by a product of bounds, but is not written.
- **Absolute values in a bound.** `abs(x)` is available for unknowns and the prover handles its sign cases.

## What we decided against

- **A rule that takes a series, a sum with an index, as a term.** It is the large part above, and the part where
  two earlier drafts of other rules went wrong.
- **A word that divides:** `S <= first / (1 - ratio)`. `1 - ratio` would need to be shown not to be 0, and the
  product form says the same thing.
- **Making `show` use what these words keep.** [ADR 28](0028-let-one-induction-rest-on-another.md) says why not:
  it holds of the states that the steps reach, not of every number.
