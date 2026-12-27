# 142. Events that choose

- **Status:** Accepted
- **Date:** 2026-12-27

## Context

An event of `lasts` (ADR 66, ADR 117) makes one formula of the state for each unknown that it changes. Some rules
that a text writes choose: "take the pair with the least distance", "turn left if the wall is on the right, else
right". One formula cannot say that, as the step is a different polynomial on each side of a comparison. A mode that a
Lagrange polynomial turns can stand for a choice only where the choice does not depend on the state.

## Decided

**The word.** `choose(cases, otherwise=f)` is the step of one unknown in an event:

```python
tick = event(
    [(x, 0), (k, k + 1), (s, choose([(p >= 0, 1)], otherwise=0))],
    first=x - 1 >= 0,
)
```

The event makes the formula of the first pair whose guard is true just before it, or `otherwise` if none is. A
guard is one comparison with `>=`, `<=`, `>` or `<`, as `first` is one with `>=` or `<=`; the file writes it as
`G >= 0` or `G > 0`, as every claim is. Every `choose` of one event has the same guards in the same order, so the event
has one choice of cases, and at most eight guards.

**The words.** An event that does not choose prints as before. One that chooses prints its shared steps, then one
line for each case:

```text
at the first moment after the start at which x - 1 >= 0, and at the first after each event, an event happens, and at no other: x becomes 0, k becomes k + 1, and what else it makes, as each case below says
the event's case 1, if p >= 0 just before it: s becomes 1
the event's case 2, if no case before it is so: s becomes 0
```

A case between the first and the last reads "if no case before it is so, and G > 0 just before it".

**The file.** An event keeps `"steps"`, its shared steps, so that an old file reads the same. One that chooses also
has `"choose": {"guards": [claim, ...], "steps": [[atom, [f_1, ..., f_n, f_otherwise]], ...]}` and
`"cases": [{"proofs": [...], "leaves": [...]}, ...]`, one entry for each case, and no proofs outside them.

**The statement.** Each event of a statement is a `Jump` (`certificates/statements.py`): the whole step of each case,
the shared steps copied into each, the guards, and `when`. A reader that still takes an event for a pair of steps and
`when` fails at once, and one that asks what an event makes of an unknown finds it in each case. These read events:

| Reader | What it reads |
| --- | --- |
| `statement_reader._read_jump` | the steps, `choose` and `when`, and refuses fields and defined numbers in any of them |
| `statement_reader._ask_events_move_what_has_a_rate` | each unknown that some case steps |
| `statement_reader._read_fields` | the fields of each case entry, and of each proof in it |
| `rules_motion._check_event`, `_check_first` | each case, with its proofs, its `leaves` and its facts |
| `premises._check_premises` | each guard and each chosen formula, as a point of a premise is none of them |
| `same_for_all` | each guard names something that moves, as `when` does |
| `words._said`, the event lines, `moves` | every formula of every case, the shared steps, the case lines |
| `rounds`, `rules_methods` (a step of a method) | only whether a statement has events, which they refuse |

A test counts the places in `certificates/` that name events, so that a new one is looked at for this.

**The checker** (`_check_event`):

1. Each guard is a polynomial of atoms that have a value whatever is true, as a plain unknown does, and each unknown in
   it has a rate or is fixed (`_check_fixed`). An unknown that may be any number at each moment need not have a limit
   at the end of a flight, and "just before it" would mean nothing.
2. Case i takes for true what every proof about an event takes (what is given, what holds in a flight, `start`,
   `when`), the guard of case i, and the other side of each guard before it (`Jump.facts`). The last case takes the
   other side of every guard. Its proofs are held to its own steps.
3. Wholes that move, fields and defined numbers are refused in every case's formulas and in the guards.
4. The facts of each case are charged before they are taken (ADR 129). They grow with the square of the guards,
   which is why there are at most eight.

## Why it is sound

Just before an event the state is the limit of the flight, a point x. Each guard is a polynomial of unknowns that have
a rate or are fixed, so it has a value at x. By the excluded middle on each guard, in turn, exactly one case is so at
x: the first whose guard holds, or the last if none does, and its facts (2) are true at x. The step is that case's
formulas. Its proofs show each claim of `start` of what those make of x, from facts true at x, and for an event that
has to happen that its level is left (ADR 117 rule 4). So the event keeps `start`, and leaves its level, whichever case
is so, which is all that the argument of ADR 66 and ADR 117 asks of an event. The step is a function of the state, so
a motion with the event is as determined as before. A case that never applies has a proof from facts that are never
all true, which says nothing.

| Attack | What stops it |
| --- | --- |
| a case without its proofs, or proofs outside the cases | `_case_entries` |
| the proofs of case 1 given for case 2 | they take a guard that case 2 may not take |
| a case's proofs for other steps than its own | `placed.by` is the case's formula |
| a guard turned round in the file | the proofs take what they may not |
| a guard with `==`, or of an unknown that may be any number | refused: no other side, no limit |
| a chosen unknown with too few formulas, or also shared | refused as it is read |
| a choice that makes one state in every case | refused: it chooses nothing |
| nine guards | refused before any case is made |
| a guard of numbers the same for all alone | `_ask_moves`, as for `when` |
| a reader that skips a chosen unknown | an event is a `Jump`; the readers are counted |

Each has a test in `tests/test_events_that_choose.py`, on a file that the prover wrote and that was changed by hand.

## The prover

`choose` is in `prover/events.py`, beside `event`. `lasts` shows each case as it shows an event, with the case's facts
added once the event is known to be able to happen, and writes one entry of proofs for each case. It refuses a guard
with `==` or `!=`, with a root or a division in it, different guards in two `choose` of one event, an unknown both
shared and chosen, and more than eight guards, in its own words.

## Decided against

- **Guards of their own for each `choose`.** The cases would multiply with each unknown. One list is one split.
- **A guard with a root or a division,** with a proof that it has a value. No text needs one yet.
- **Several events, the first whose level is reached.** One event whose level is the product of the levels, with
  guards for which one was reached, says that, and ADR 117's one-event argument stands.

## What is not done

- A guard that is not a polynomial of plain unknowns.
- A `choose` inside a `choose`: a list of guards is enough for any finite choice.
- Events in `goes` ([ADR 143](0143-one-event-in-goes.md)).
