# 18. Prove every case in Python

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

[ADR 2](0002-embed-the-language-in-python.md) decided against a proof kernel, so a theorem covered only the cases
that it computed. Work on three bodies needed more: a body that is far and fast enough leaves *for ever*, whatever
it weighs. We first proved such steps in [Lean](https://lean-lang.org/). That worked, but the proofs were about
formulas copied by hand from Totum, and took a second language and a library of several gigabytes.

Most of those proofs used little: signs, sums and products of inequalities, rates of change, and the argument
that nothing can be the first to fail.

## Decision

- `unknown` is a number that nobody has chosen. It goes through laws as they are, so a proof is about the law of
  the library and not about a copy.
- A comparison of unknowns asks for a proof. As with bounds that overlap, what is not settled is an error.
- A search in exact fractions looks for facts and squares that add up to the claim. It is not trusted. A short
  function adds them up again, as for `solve` and `graphs.match`. ([ADR 26](0026-search-further-for-proofs.md)
  made the search reach further, with no new rule.)
- There is one rule for motion, `lasts`. (Since [ADR 20](0020-prove-that-something-happens.md) there are two,
  [ADR 23](0023-join-motion-with-events.md) added events to `lasts`, and
  [ADR 24](0078-prove-what-never-runs-out.md) a second way for it to show that an amount stays above zero.
  [ADR 25](0025-prove-that-something-settles.md) is a third rule.)

## Consequences

- Claims about every mass or distance need no dependency, and run in the browser.
- **This trusts more than Lean does.** Its kernel is small and many people have attacked it. Ours has rules for
  roots, change, and motion, that only tests and a reader have checked.
- It can do far less than Lean: no limits, no proof that a motion exists, and no induction. ([ADR 19](0019-prove-any-number-of-steps.md)
  later added induction over steps, and [ADR 25](0025-prove-that-something-settles.md) the limit of what goes one way.)

## What we decided against

- **Keeping to Lean.** It stays useful as a second opinion, outside the library.
- **An existing solver, such as Z3.** It is a dependency, it knows no units, and its answers would have to be
  trusted or checked by code as long as this.
- **Trying many cases and calling it a proof.** Random cases only look for a counterexample here.
