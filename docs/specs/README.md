# Specifications

Specifications define what the system must do before implementation details
take over. Create one for behavior that changes a public API, crosses module
boundaries, introduces a durable data format, or has meaningful operational
constraints.

Use a short kebab-case filename such as `retry-policy.md`. Each specification
should contain:

1. **Status and owner** — Draft, Accepted, Implemented, or Superseded.
2. **Problem** — the user or system need, without prescribing a solution.
3. **Goals and non-goals** — the exact boundary of the work.
4. **Proposed behavior** — public API, inputs, outputs, errors, and examples.
5. **Invariants and constraints** — properties every implementation must keep.
6. **Acceptance criteria** — externally observable pass/fail conditions.
7. **Open questions** — unresolved decisions that block acceptance.

See [`language.md`](language.md) for the specification of the language, and
[`values.md`](values.md) for the kinds of value that its words give back. [`command.md`](command.md) says what the
`chemlean` command does, with its options, and how the Python in a program differs from Python elsewhere. See
[`world.md`](world.md) for the map of what its library covers. [`ranges.md`](ranges.md) lists the ranges that
its laws check, and the shortcuts that were compared with raw physics.
[`records.md`](records.md) says how a search keeps its guesses, and [`sorry.md`](sorry.md) how to leave a
step of a proof open. [`every-case.md`](every-case.md) says how to prove something for every number at once, and
[`every-case-trust.md`](every-case-trust.md) what such a proof assumes and what to trust in it.
[`worlds.md`](worlds.md) says how a world moves in time, with its rules.
[`cases.md`](cases.md) says how such a proof takes cases at an `if`, and [`each-n.md`](each-n.md) how it uses what holds for each n.
[`mechanisms.md`](mechanisms.md) says how to describe a kind of reaction.
[`sequences.md`](sequences.md) says how to write DNA, RNA, and proteins, and how a genome file is read.
[`growth.md`](growth.md) says how to bound how far two nearby motions drift apart.
[`integrals.md`](integrals.md) says how a definite integral is taken from the fundamental theorem.
[`angle-lift.md`](angle-lift.md) says how a point that goes round the origin has an angle that moves with it.
[`exp-log.md`](exp-log.md) says how `exp` and `log` of an unknown are proved, and when a log is refused.
[`finite-sets.md`](finite-sets.md) says how the least and the greatest of finitely many numbers are shown.
[`intervals.md`](intervals.md) says how the mean value theorem and Taylor bounds are shown for a polynomial.
[`series.md`](series.md) says how to bound a sum of any length, and the tail of a power series, with `repeats`.
[`flows.md`](flows.md) says how one motion from an exact start is held in boxes, with its existence and uniqueness checked.
[`first-hits.md`](first-hits.md) says how to show that something first comes to zero, and by when.
[`vectors.md`](vectors.md) says how a vector or a small matrix is written out as scalar formulas, so that every claim about one is an ordinary claim.

