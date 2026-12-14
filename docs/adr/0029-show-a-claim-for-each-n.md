# 29. Show a claim for each n

- **Status:** Accepted
- **Date:** 2026-12-12

## Context

The research on three bodies has files that list the steps that were "joined by reading". Four shapes came up.
Two were looked at here against the code.

1. "A holds from some moment on, and B holds from some moment on, so both hold from some moment on." `joined`
   already does this. After a `settles`, the moment is the one at which its goal is true, and what it said of
   every later moment is kept. A second `settles` goes on from there, and what is true of both is then a `once`
   claim. A test of this was written first and it passed:
   `tests/test_each_n.py::test_two_things_that_settle_are_joined_at_a_later_moment`. No word is needed.
2. "There is an n with `2^n |G| >= 2 c`, unless G = 0", used as "if `G 2^n <= c` for each n, then `G <= 0`".
   This is the Archimedean property, and it was only in words. In `fact_a_motion_exists` it is used in three
   theorems with their own n, and the claim "that n exists" is nowhere. The prover had no "for each n".
3. "For each margin e above 0 it holds, and nothing depends on e, so it holds with no margin."

## Decision

- **`for_each_n(count, claim, each=[...], large=[...], varying=[...])`** shows a claim from what is true for each
  n and from one n that is large enough. Its rule is `each_n`, and `certificates.py` has its part.
  [The spec](../specs/each-n.md) has the words and the argument.
- **The statement is about numbers that are other for each n.** What is shown is: if for each n there are numbers
  for the unknowns in `varying`, with `count` as large as you like, that meet `each`, then `claim`. We took "as
  large as you like", and not "`count` is `2^n`", as it is weaker as a premise, so the statement is stronger, and
  it is all the argument uses.
- **`large` is of the first degree in `count`, with a sign given.** The checker reads `count * a + b >= 0`, and
  asks for `a > 0` among what is given, or for a constant above 0. That is enough for `count >= -b / a`. No
  division by `a` is written, so nothing needs a value. `a` and `b` have to be sums and products of unknowns
  that do not change with n.
- **The case `a <= 0` is left to an `if`.** There may be no n then, and the claim is then not what follows from
  `each`. `if G > 0:` takes the cases that already exist ([ADR 27](0027-take-cases-at-an-if.md)).
- **Nothing is about a number that changes with n** outside `each` and `large`: not the claim, not what is
  given. The checker works out which unknowns are in each, also inside a root or below a line.
- **The statement is not used by others.** `_use` takes statements with rules `numbers` and `cases` only.

## Consequences

- `what_is_below_each_margin_is_not_above_zero` needs no reading for "there is such an n". In the example
  [`the_limit_of_a_row`](../../examples/the_limit_of_a_row.totum.py), the step of `the_limit_starts_right`, "if `one - other <= 2 p(n)` for each n, then `one <= other`", is shown the same way, with `p` in `varying`.
- One more rule has to be trusted, `_check_each_n`, 40 lines. Its argument is in its docstring.
- **We tried to fool it.** 120 random theorems with one or two claims of the form
  `(a G + b c + d) N + (e G + f c + g)` against `<= 0` or `>= 0`, with `G > 0` given or not, were run, and each
  claim that was shown was tried against every `G` and `c` on a grid of 289 pairs, with n from 0 to 69. The
  prover showed 11 and refused 109, and none of the 11 failed for a row. The test keeps the first 40 of them,
  as the others take half a minute each when the machine is busy. We also wrote 13 programs by hand that the
  prover has to refuse (a claim that does not follow, no sign for `a`, a `large` that is not of the first degree,
  and so on), and broke the written proof in 15 ways, and the checker refused all 15.

## What it does not do, and what that would take

- **A margin that goes to 0.** `x <= y + e` for each `e > 0` gives `x <= y`. The motion words keep `e` in what
  they are given at some moment, such as `x + 2 p < w + e` from `settles`, so what holds for each `e` is a claim
  about a motion, and a claim about a motion cannot be used for numbers. A rule on a motion that takes "there
  is a motion for each e" needs that the motion exists, which is what `fact_a_motion_exists` sets out to show.
  A rule for numbers alone (a polynomial claim in `e`, shown for each `e > 0`, holds at 0) is true and
  small, and nothing in the three-body files has such a claim without a motion in it. We did not build it.
- **Use by other theorems.** A statement that holds for each n can be used by a theorem that has the same `each`
  and its own `count`. That would be a second rule, and none of the readings needs it yet.
- **A row that is shown to exist.** `example` is one case, not a row.
- **"Some moment on" as a word.** Not needed, see 1 above. A claim that is given "from some moment on", as a
  premise and not as the result of a `settles` or `happens`, has no such word.

## What we decided against

- **`eventually(claim)` as a claim.** It would be true by `joined` already, and a second route would have two
  places to be wrong.
- **A count that is a whole number `n`, with `2^n >= n + 1`.** The prover has no integers. The weaker premise "as large as you like" is
  what is used.
- **Taking cases on `a` in the rule.** `if` does that, and the proofs keep the sides.
- **Putting `a > 0` in as a proved claim.** It has to be given as written. A proof of it would be a second
  place to check that it is the same formula.
