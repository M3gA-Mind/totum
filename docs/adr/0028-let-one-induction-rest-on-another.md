# 28. Let one induction rest on another

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

`repeats` ([ADR 19](0019-prove-any-number-of-steps.md)) proves claims after any number of steps, and the second
checker ([ADR 22](0022-write-proofs-down.md)) checks it. But what it showed could not be used again. `show` refused
it as "about a motion", and `joined` left it out. So each invariant that a claim needed had to be listed again in
the same `keeps`, and proved again, and a long proof had to be one theorem. Lean and Coq let one induction use a lemma
that another proved. Chemlean could not.

## Decision

- `repeats(..., using=[earlier])` may name a theorem that `repeats` showed. Its claims are given at the start,
  before each step, and after it, as facts about the states that both pass through.
- It fits if each unknown that changes there changes here, from the same start by the same step, and what is fixed
  there is fixed here. It is used with the same unknowns, and not with `where`.
- What it was given is shown here. At each step, so is its `each`, from what is true before that step, and from
  nothing that it keeps. That is what makes it sound: its `each` holds at every step, so what it keeps holds at
  every state, and nothing leans on itself.
- For now the earlier induction has to be plain: its steps and its claims are polynomials, without roots and
  without dividing by an unknown. Then the checker can match the steps by renaming atoms, with no facts about roots.
- The proof file gets one step, `kept`, with what the checker needs, and its check in `certificates.py`. The checker
  matches the steps itself and refuses the facts that what is needed rests on, if they come after the first `kept`.

## Consequences

- A claim about every step can be split into invariants, each a theorem with its own name and page.
  [`bounces_add_up.chem.py`](../../examples/bounces_add_up.chem.py) shows that a ball that bounces for ever travels
  at most `top (1 + r) / (1 - r)`: the sum of a geometric series, for every number of bounces.
- One more rule has to be trusted, in both the prover and the checker.
- It was not tried against random steps, as the other rules were. Its argument is short, above and in `repeats`.

## What we decided against

- **Letting `show` use it.** What `repeats` keeps is not true of every number, only of the states that the steps
  reach. Taking it as true of all numbers would prove anything that follows from it, such as `h >= 0` for every `h`.
- **A word for "the state after n steps"**, so that a claim about step n could be used anywhere. That needs sums
  and sequences in the language, which [ADR 19](0019-prove-any-number-of-steps.md) left out. This does not need them.
- **Inductions with roots or division.** They would need the checker to carry roots of one statement into another
  across a step. That can come later, if a proof needs it.
