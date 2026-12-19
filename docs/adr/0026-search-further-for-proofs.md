# 26. Search further for proofs, and no rule is new

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

A proof of a claim for every case is a list of parts that add up to it: each part is a number above zero, times
facts that are known, times squares ([ADR 18](0018-prove-every-case-in-python.md)). The search offers such parts
as the columns of an exact linear program, which picks how much of each to take. Work on other things wrote down
where it fell short. Each was reproduced, and each has a cause in the search, and none in the rules:

| What was refused or slow | Where it started |
| --- | --- |
| `x * y >= 0` from `x <= 0` and `y < 0` | Only a name above zero was multiplied into a product. And the search gave up after a round with each fact once, before the round that multiplies two facts. So `(a - b) * (c - d) >= 0` from `a >= b` and `c >= d` was refused as well |
| `x**2 > 0` from `x != 0` | Something given as not zero gave the search no fact at all |
| `x**2 == y**2` from `x == y` | `x - y == 0` was two facts, `x - y >= 0` and `y - x >= 0`, and a fact was multiplied only by what is not below zero. So `(x - y) * x` was never offered |
| `(x + y + z)**2 >= 0` | Only squares of two terms were offered, and this is no sum of those. With one more, `(x + y + z)**2 + 1 > 0`, the search ran for over a minute |
| a slow proof after `given(x / y <= 2)` | The form with a name for `1 / y` was searched first and in full, though the goal divides by nothing. One failing linear program of 600 columns took 4.0 of 4.5 seconds |
| Schur's inequality, 6 seconds | One linear program of 600 columns took 6.2 of them. Each step worked out the gain of every column again, in fractions |
| no case found in a narrow gap | Single cases were drawn from 13 sizes, whatever was given. None is between 29 and 30 |
| "no case was found" for three gas-law equalities | The same: numbers drawn at random do not meet `P1 * V1 == n * R * T` |

## Decision

The search changes, and what a proof is does not. `_adds_up` in the prover and `certificates.py` are as they were.

- **Signs of either kind.** A name that is known to be below zero is multiplied into products as one above zero
  is, through the fact that says so. A name's sign is also looked for where it is below zero.
- **Two facts.** The round that multiplies two given facts is always reached.
- **Not zero.** Something given as `p != 0` gives the fact `p^2 > 0`. In a written proof that is the step `square`,
  which the checker already had.
- **Equal.** A fact `e >= 0` that comes with `-e >= 0` may be multiplied by any monomial `m`. The column is `e m`,
  made of two parts that are both of the usual kind: `e (m + 1)^2 / 4` and `(-e) (m - 1)^2 / 4`. A column may now
  be several parts that only help together.
- **Squares of sums.** When the quick search fails, the goal is read as a table over the roots of its squares, and
  the square is completed row by row. The squares are taken out, and the search looks for the rest. A number in
  the goal may belong in a square, as in `(x + 1)^2`, or beside it, as in `x^2 + 1`. So it goes into all of the
  squares at first, and into one fewer at each try. The parts are checked by `_adds_up` like any others, so the
  table is not trusted.
- **A case before a long search.** 400 cases are tried before any long search, where 20 were. A longer search
  reaches further, and so does a failing one, which is the slowest kind.
- **Cases read from what is given.** If no case drawn at random fits, up to 20 more are made. A name that single
  claims hold between two numbers is taken from there: its ends where it may be there, the middle, and a third of
  the way. A name that an equality has to the first power is worked out from the others, an equality about fewer
  names first. Each case is judged by the same exact check as before, and against what each name is `above`.
- **The cleared form first.** A goal that divides by nothing is searched as it is before it is searched with
  names for one over what is given.
- **The linear programs.** `solve_nonnegative` keeps each row in whole numbers, as the row of the textbook times a
  number above zero, and keeps the gain of each column up to date as one more row. It still follows the rule
  of Bland, so it takes the same steps and gives the same shares.

## Consequences

- Each of the eight is now shown, or refused with a case. [The benchmark](../research/proof-search/README.md) has
  the times before and after, and [the spec](../specs/every-case.md#what-the-search-finds) says what is found.
- **Written proofs.** The checker has no new rule and no rule is laxer. On 122 linear programs recorded from the
  tests and the gaps, the new solver gave the shares of the old one, each one equal, in 1.3 seconds for 11.7. Of
  the 24 statements about every case in the library and the examples, 20 have the proof that they had, step for
  step. Four have another one, two of them longer by 2 and by 4 steps, as the search now has other columns.
- **`e (m + 1)^2`** adds a number to something that may have a unit. That is safe: a proof is about numbers in
  base units, and the identity holds for numbers. The file has no units, and says so.
- A true claim that was refused may now be shown without help. One test expected such a refusal, for a claim
  that needs two given facts multiplied. It now uses one that needs three.
- **More is tried, so some answers come later.** A claim that is neither shown nor refuted pays for the longer
  search. Of 300 random claims, the one that lost most went from 5.3 to 5.9 seconds, while 37 that got no answer
  in 20 seconds now get one.
- It was tried against 900 random claims, true and false. 255 were shown, and none failed on 240,349 exact
  cases. Two versions that we broke on purpose were caught.
  [The benchmark](../research/proof-search/README.md#random-claims) has the rest.

## What we decided against

- **A rule that an equality may be multiplied by anything.** It is the honest name for the fourth point, and a
  part of a new kind in `_adds_up` and in the checker. The two squares say the same with what is there, so nothing
  that is trusted grows. The price is two parts where one would do.
- **Hints for every search.** Giving the completed squares to the search as hints, like those of `using`, made one
  false claim take over 45 seconds to refuse, where it took 10. Taking them out of the goal first costs nothing
  when it does not help.
- **Another rule for choosing columns.** Taking the column with the largest gain needs 193 steps where Bland
  needs 1,435 for Schur's inequality, and 8,505 where Bland needs 955 for the triangle inequality with a division
  given. Bland also keeps the shares, and so the proofs, as they were.
- **A semidefinite program,** which finds every sum of squares. It is not exact, and it would be the first
  dependency.
- **Solving what is given in general,** to find a case. Only an equality that has a name to the first power is
  solved. A case for `x**2 + y**2 == 25` and `x * y == 12` still has to be named with `example`.

## Left for later

This list records the limits on 2026-12-11. Whole-number unknowns and powers of unknowns were added later; the series page describes the current limit for symbolic-length sums. The first item below remains an open limit of the general search.

- A product of three or more given things that are not single names, such as `(x - y)**3 >= 0` from `x >= y`.
  A name for each given thing would bring it within reach, and would change the form of every goal.
- Squares that need a choice between two ways to split a term. Completing the square makes none.
- A gap between two names, such as `x - y` between 29 and 30, for a single case.
- Exponentials and logarithms of an unknown. They need a new kind of fact, and a rule in the checker.
