# 8. Say what a result rests on

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

[ADR 0004](0004-bound-the-error-of-inexact-numbers.md) bounds a measured number by three
standard uncertainties, and says results hold if the true value lies within that. This is easy
to read as a guarantee, and it is not one. Before CODATA widened the uncertainties of its inputs
for the gravitational constant by a factor of 3.9, one lay 7.7 standard uncertainties from the
agreed value ([evidence](../research/formal-science/error-bounds-audit.md)). Nothing in the
output told a theorem that rests on such a number from one that does not.

`agrees(a, b)` has a related weakness. It passes when the bounds overlap, so it gets easier to
pass as errors grow. A change that widened a bound would weaken checks without failing any. In
the library, most agreements hold to 30 digits or more, but a few had errors of over half the
value.

## Decision

- Keep three standard uncertainties, but call it an assumption.
- A quantity remembers whether a measurement went into it. `totum` counts the claims that
  looked at one, and those that passed only through `agrees`. `--evidence` lists them.
- If the bounds overlap but the errors add up to more than a tenth of the larger value,
  `agrees` raises an error. `within=` states a different limit.
- An exact zero gives no scale to compare with, so there `agrees` has no limit unless `within`
  sets one.

## Consequences

- A bound that grows too wide now fails a check instead of weakening it.
- A tenth is a judgement, not a result. It was chosen because it separates the library's few
  loose comparisons from the rest. Those now state what they accept.
- Taking a plain number out of a measured quantity, outside any claim, loses the mark. So does
  writing a measured number with `exact`.
- Wider coverage than three is not offered. A program that needs it can compare with `within`.
