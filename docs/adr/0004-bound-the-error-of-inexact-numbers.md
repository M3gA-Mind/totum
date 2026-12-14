# 4. Bound the error of inexact numbers

- **Status:** Accepted. [ADR 0007](0007-hold-inexact-numbers-as-balls.md) changes how
  inexact values are stored. [ADR 0008](0008-say-what-a-result-rests-on.md) limits `agrees`, and
  explains why three standard uncertainties is an assumption.
- **Date:** 2026-12-10

## Context

Every number in Totum has been an exact fraction, so a theorem that passes is true of
the numbers in it. Waves, decay, and equilibria need roots, exponentials, and pi, which are
not fractions. Constants of nature are measured, so they are not exact either.

Floating point would be fast and familiar, but it hides its error. A comparison could then
pass or fail because of rounding, with no warning.

## Decision

- A quantity carries a bound on its error, which is zero unless it is inexact. Arithmetic
  and functions widen the bound so that the true value always stays inside it.
- Inexact values are rounded to a fixed precision, and the rounding counts as error.
- A comparison answers only when the bounds settle it. Otherwise it raises `ChemError`.
- `agrees(a, b)` asks the weaker question: do the bounds overlap?
- A measured number takes three standard uncertainties as its bound and must name its source.
- Floating point stays banned, and there are still no runtime dependencies.

## Consequences

- Exact programs behave as before, and a passing theorem still means what it did.
- Results that use measured numbers are conditional: they hold if each true value lies within
  three standard uncertainties of its measurement.
- Bounds assume the worst case and ignore that errors can cancel, so long calculations can end
  with bounds too wide to decide anything. They then stop with an error.
- This is slower than floating point. Experiments prefer direct sums and closed forms to long
  step-by-step simulations.
