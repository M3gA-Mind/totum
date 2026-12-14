# 22. Write proofs down for another program to check

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

A claim for every case was as good as `prover.py` and `joins.py`. They are about 2,400 lines, and most of those
search for proofs. The last step of a search was multiplied out by other code, but the rules for roots, division,
change, motion, and joins were not checked by anything else. Reviews had found eight ways to a false theorem.

Other provers solve this by keeping proofs apart from how they were found: a small *kernel* checks each one. We took
Lean out in [ADR 18](0018-prove-every-case-in-python.md), as writing each theorem twice was too slow, and do not want
it back.

## Decision

- Each rule of the prover keeps its proof: which facts were multiplied by what, and where each is from.
- `witness.py` writes these as plain data. It is not trusted, and neither is the prover.
- `certificates.py` checks the data. It imports nothing but the standard library, does not search, and works out by
  itself what can be worked out, such as rates of change. A test keeps it apart.
- `totum --proofs FILE` does both, and fails if a proof cannot be written. CI runs it on the library and examples.
- The [format](../specs/certificates.md) is polynomials with fractions, so that a program in any language can read it.

## Consequences

- What has to be trusted is now one file, and that the formulas in it are those that were meant. It prints those.
- A new rule needs a proof in the file, and a check for it. That is more work, and is meant to be.
- It caught a false theorem before it was finished. See [why there are two](../specs/certificates.md#why-there-are-two).
- What the prover simplifies before it starts is not covered, as it keeps formulas in their simplest form.

## What we decided against

- **Writing proofs for Lean or Coq.** It would tie us to one of them, with its library and its versions. A file that is
  only data can still be turned into either, by a program that nobody here has to run.
- **A checker that calls the prover for small steps.** It would be shorter, and share its mistakes.
- **Keeping each step of arithmetic.** Then simplifying would be covered too. It would make every formula slower and
  larger, for the part that is simplest and best tested.
- **Dropping proofs that cannot be written, with a warning.** A proof that nothing can check is what this is against.
