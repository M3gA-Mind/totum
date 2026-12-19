# 23. Look for what lasts

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

`lasts` needs to be told why something lasts: which energy is kept, or which distance only grows. A person, or an
agent, had to guess that. Both make mistakes in such formulas, and `lasts` then only says which claim failed.
[ADR 19](0019-prove-any-number-of-steps.md) left the search for later.

## Decision

- `kept`, `rising`, and `reasons` search. They give back formulas and claims, which are data. `lasts` proves.
- The search is for sums of products of parts. For those the question is linear, and fractions are enough. The
  arithmetic is exact, but completeness is bounded: for what is kept, it covers the sums of the products it looks
  at, and not those that need two roots to be related, such as `sqrt(x) sqrt(y)`. For what rises, it is not
  complete: it looks only at some sums, and at proofs of one form. So an empty result does not rule out a sum that
  rises among the parts supplied. Units leave few products to look at.
- The parts and the number of factors can be named. What is taken without that comes from the rates.
- What follows from other finds is left out, so that a list says what there is to know.

## Consequences

- A proof that something lasts can be found from the law and the start alone.
- Nothing new has to be trusted. A program that uses `reasons` gets the same proof, with the same
  [certificate](../specs/certificates.md), as one with the claims written out.
- It finds what is kept, and not what that means.

## What we decided against

- **Searching inside `lasts`.** A failed proof would then take minutes rather than seconds, and a program would not
  say where its reasons come from.
- **Guessing from runs of the motion,** as others do with neural networks. It finds more kinds of formulas, with
  rounded numbers in them, and misses some without a sign. Exact equations are enough for sums of products.
- **Sums of squares with numbers found by floating point.** It would show more inequalities, and needs a library for
  it and a way to round its answers to fractions.
