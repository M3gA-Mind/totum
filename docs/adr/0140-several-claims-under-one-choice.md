# 140. Several claims under one choice

- **Status:** Accepted
- **Date:** 2026-12-27

## Context

`same_for_all` ([ADR 110](0110-numbers-the-same-for-all.md), [ADR 121](0121-fields-known-to-exist.md)) says that
there are numbers and fields, made of their lists alone, with which one claim is so. Many texts choose once and
claim twice: "there is a fixed point Z of the one-period map, and every motion that starts near Z stays near it", or
"there is one bound C for the place, and k C for the speed, of every motion of a spring". Two `same_for_all` say
less: each may choose its own Z. A product of two copies of the motion in one claim says the same only where both
copies go on, and needs a clock they share.

## Decision

**`show` may give a list of two or more claims, at most 32.**

```python
@theorem
def one_bound_for_the_place_and_the_speed():
    return same_for_all(
        [(C, 1 + 1 / k)],
        of=[k],
        show=lambda: [
            joined(
                [it_keeps_its_energy],
                spring,
                start=[x == x0, v == v0],
                always=[C * (x0**2 + v0**2) - x**2 >= 0],
            ),
            joined(
                [it_keeps_its_energy],
                spring,
                start=[x == x0, v == v0],
                always=[C * k * (x0**2 + v0**2) - v**2 >= 0],
            ),
        ],
    )
```

```text
k never changes
given: k > 0
there is a number C, made of k alone, with which each of these 2 claims is so
claim 1 of 2:
x changes at the rate v
v changes at the rate -x * k
x0, v0 never change
at first: x - x0 == 0 and v - v0 == 0
so, from then on: -x**2 + x0**2 * C + v0**2 * C >= 0
claim 2 of 2:
...
so, from then on: -v**2 + k * x0**2 * C + k * v0**2 * C >= 0
```

- **Once, above the claims:** the whole numbers, the motions that define numbers, what the lists hold and what is
  given of them, the line of what is chosen with all that is claimed of it (each claim of it printed once, by its
  words), and the declaration of each field that is not chosen.
- **In each claim,** after "claim j of n:", the rest of what it says, as one claim says it after its "there is" line.
- **`claimed_everywhere` around the list** puts its premise in every claim, and it prints once. Around one claim of
  the list, it is in that claim alone, and still prints in the line of what is chosen.
- **Inside `stated`** the same, with the numbers and fields alone. The open goal and every proof print one text.
- **The claims** are of one rule, all with `exact` or none, and all about a motion or none: the words above them read
  these, so they must be one for all.
- **One claim** (`show` gives True) is written, checked and printed as before, unless a `let` names something `claim`,
  `claims`, `polynomial` or `coefficients`: the first two are words of the new lines, and the other two of the line of
  a field said to be a polynomial ([ADR 139](0139-a-chosen-field-said-to-be-a-polynomial.md)), which came with them.
  No name may be a word of a line, in any statement (`lets._LINE_WORDS`), so such a program is refused until the name
  is changed.

**The file.** `inner` is a list of two or more records, each `{"inner": ..., "choice", "defined", "claimed",
"field_choice", "field_claimed"}`: what one claim holds beside `chosen` and `chosen_fields`, with no proof around
them. An open one has `{"inner": ...}` alone. All read the one table of atoms. The motions that define numbers are
written once, in the first claim, and a later claim with `follows` of its own is refused.

## How the second checker checks it

1. **Reading.** Each claim is read as the statement inside one claim is, into the one table. The motions that define
   numbers are read once, from the first claim, which renames and keys the numbers they define in the whole table;
   each later claim is given the same list, and is asked of it as a statement with definitions is (each unknown of a
   motion is in no other part of that claim), but its keys are not worked out again. Each claim is then a statement
   of `same_for_all` of its own, a *view*: that claim inside, the shared `chosen`, fields and marks
   ([ADR 139](0139-a-chosen-field-said-to-be-a-polynomial.md)), and its own `witnessed` lists. The statement around
   has `inner` None and the views in `under_one_choice`, so a reader that reads only `inner` reads nothing and
   refuses; every walk of what is inside goes through `statements._inside`. Each claim is a walk of the whole table,
   which is charged, and there are at most 32, which is what bounds the work (below).
2. **Each claim, as one claim.** `_check_one_claim` is the check of one claim, unchanged, run on each view with its
   record: its formulas, witnesses, the proofs that they have values, what is claimed of them, its premises, its own
   rule, and its exact witness. The open path runs `_check_open_claim` on each view.
3. **One choice.** Every claim gives each number the same formula, and each field the same witness, as polynomials
   in the one table, term for term. Two files that write `1/k` with two distinct atoms are refused: it fails closed,
   and the prover writes one table.
4. **One list of what is given of the lists**, as a set of claims, shown or stated. So is the rule, `exact`, and
   whether there is a motion, which the reader asks.
5. **Named by some claim.** Each number is named by more than its formula, and each field by more than its
   witness, in some claim: not in each, as for one claim. This is the one check that is looser (below).
6. **Points apart.** A point of what is claimed at every point in one claim is in no other claim's lines: it binds
   in the line of what is chosen, above all of them.

## Why it cannot let a false claim through

Take values of what the lists hold that meet what is given of them, which is one list for all the claims (4). By 2,
and ADR 110 and 121 run on each view, each claim's formulas and witnesses have values there, are made of their lists
alone, and with them the claim is so. By 3 they are the same formulas and witnesses for every claim. So there are
numbers and fields, made of their lists alone, with which each claim is so: what the words say. What is claimed of
them is printed once, in the line of what is chosen; each piece was shown in its claim from what is given of the
lists alone, the same list, so each is true of the one choice.

Each claim's other unknowns are bound in its own lines. What a claim takes for true belongs to it alone, and is
printed there. Two claims may name one unknown x: each says something for every x that meets its own givens, so the
two together say what each says. The words above the claims read only what 4 asks to be one for all: so no claim
checked only for fractions is printed as if for every number.

**The looser check, marked.** One claim must name every chosen number; several must name each in some claim (5). A
claim that does not name C is true whatever C is, so it is true of the C chosen. Each claim still holds the formula
given `C == f` at its own place, checks the proofs that it has a value with that formula, and puts the formula into
its own exact witness, where all of its givens must hold. The prover asks the same.

A claim about a motion that does not speak of a number, or of what one is made of, still lists it among what its
motion fixes, as 2 asks of each claim. In a proof the formula given in each claim speaks of the number and of each
unknown of its list that the formula uses, so the motion fixes them. The prover adds the rest: inside `stated`, where
there is no formula, the numbers and their lists; in a proof, an unknown of a list that neither the formula nor the
claim speaks of. So such an unknown is taken with several claims, which is true: the claims say nothing of it. With one
claim it is still refused, so far. The words print only what a claim names, so they do not change. A number that a
claim uses as what an integral runs over, or as the axis of a field, is refused by the prover in the words of the
checker, with one claim or several.

**Why the motions are read once.** Reading a motion renames and keys every number it defines in the table. Were each
claim to hold its own, a later claim's motion would make the numbers of an earlier one another motion's, while the
earlier block still printed the first: "x changes at the rate -x + fall.s(k, 1)" under "motion top of ...". That is
refused (`test_refuses_a_later_claim_that_defines_numbers_of_its_own`).

**Work (ADR 129).** Each claim walks the whole table. Claims and atoms both grow with the bytes and the allowance
with the bytes alone, so without a bound the work would grow as their product: a file of 1,000 claims over 20,000
atoms (about 4 MB) took 29 s and was accepted. **The cap of 32 claims is what bounds this work.** Each claim's walk
is charged too (`_TERM` for each atom of the table, as it is read and as it is checked), but that is a floor: it
counts one pass where the reader and the check make several, and with the cap lifted the charges alone refuse
nothing at these sizes. With the cap, the walks are at most 32 times one statement's: 32 claims over 20,000 atoms
are checked in about 1 s, and over 200,000 atoms (4.1 MB) in about twice the time of one claim.

## No statement reads it

As ADR 110: no rule names `same_for_all` among those it reads, with one claim or several.

## Sites

A site that pins the checker's lines pins these lines. A site reader that walks what a statement holds must walk the
claims before it takes one, and must not read `inner` alone, which is None here. On the reader of Problems of Life
(`cli/pol.py` and `verifier/batch_judge.py` at 35039d7) that is:

- `printed_goal`: the `inside` ask (lines 497-499) refuses an `inner` that is a list, so such a goal is not posted
  until it reads each claim's `inner` there, and the `parts` list (line 504), from which the names of the motions that
  define numbers (line 510) and of the ways (line 515) are asked, must hold each claim;
- `other_names` (lines 551-563): the `follows` of the first claim, which holds them;
- `concludes` (line 586): every claim concludes, so `all` of them.

Until then such a goal cannot be posted, which fails closed. No change is needed for the words themselves.

## Decided against

- **The choice given once, at the top**, with places per claim. Less proof is written twice, but the check of one
  claim would be split in two: more trusted code than checking each claim as it is and comparing.
- **A key `also` beside `inner`.** A reader that reads only `inner` would read the first claim and miss the rest.
- **A rule "all of these" as the statement inside.** Every reader would need it.
- **Claims of two rules,** or with two lists of what is given of the lists: the words said once would not fit both.
- **A product of copies of the motion as the only way:** it needs a clock that both copies share, and a copy that
  ends empties what is said of the other.

## What is not done

- Claims of different rules under one choice; more than 32.
- A site's reader for them.

## Consequences

- `same_for_all` and `claimed_everywhere` take a list from `show`, in `language/choices.py`, which holds the words of `same_for_all` since this change.
- `statement_reader.py` reads the claims, `same_for_all.py` checks each and compares them, and `words.py` prints them.
- `tests/test_claims_under_one_choice.py` shows the words and each refusal, in files changed by hand.
