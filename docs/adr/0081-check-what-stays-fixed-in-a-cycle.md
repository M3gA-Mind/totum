# 81. Check what stays fixed in a cycle

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

`returns` integrated a rate as if everything except the countdown stayed fixed.
The prover and independent checker shared that idea and omitted the same condition.
With `q' = -1` starting at `Q` and `y' = 1`, a rate of `x' = y (q - Q/2)` gives a
net change of `-Q³/12`. Treating `y` as fixed gave zero. A denominator could also
depend on the countdown, and the written proof omitted where the countdown starts.

## Decision

The prover and checker independently require fixed coefficients in the polynomial
rate and a denominator independent of the countdown. The written proof states the
countdown's nonnegative starting length and its final value of zero, and the
equality that holds at both ends.

A moving coefficient would require a proof of its dependence on the countdown,
including its initial state. That calls for a different rule about the motion.

## Consequences

Write existing `returns` certificates again to include the conditions on the cycle.
See [returning after a cycle](../specs/returns.md).
