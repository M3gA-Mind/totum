# 19. Prove what holds after any number of steps

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

[ADR 18](0018-prove-every-case-in-python.md) brought proofs about unknown numbers, but only so many of them at a
time. The solvers for three bodies add up sums of any length: terms of a polynomial, parts of a matrix, rounding
at each step. Their bounds were argued by hand.

## Decision

- `repeats` is proof by induction over steps. It asks for what one step does, where it starts, and what it keeps.
- It is written like `lasts`, as pairs and claims, and not as Python functions. A function could do something else
  the second time that it is called, and the proof would then be about nothing.
- To put one formula into another, it works the first out again with the arithmetic that made it. So dividing by
  zero, or the root of what is below it, is refused as ever.
- What each step assumes of its new numbers is listed by `--evidence`.

## Consequences

- One more rule has to be trusted, and the code that puts formulas into others.
- A double sum takes two theorems, and joining them is up to the reader.
- There is still no word for "the sum of these terms". What is shown is about numbers that steps build up.

## What we decided against

- **Unknown whole numbers with sums over them.** That needs a notation for sums and rules for moving terms about.
  Nothing that we had to show needed more than one step at a time.
- **Finding what is kept by itself.** A wrong guess would only be refused, so this can be added later.
  For motions it was, in [ADR 23](0077-look-for-what-lasts.md).
