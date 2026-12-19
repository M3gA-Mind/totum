# 90. Refuse oversized exact results

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

Inexact quantities use [dyadic balls](0007-hold-inexact-numbers-as-balls.md). As in
[Arb](https://flintlib.org/doc/algorithms/ball-arithmetic/representation.html), a binary
midpoint saves fraction reduction and the radius covers what rounding loses. Totum shares
one binary exponent between midpoint and radius. A power of an exact fraction still
materializes both parts, even if the result is a tiny number. The older implementation of
`exp` made a 1,660,949-bit fraction before it started keeping a separate binary exponent.

## Decision

Allow up to 2,000,000 bits, about 250 kB per part, in a reduced result of exact division or
an exact power in a Totum program, an exact quantity, or a conversion using `.to(...)`.
The library's binomial example needs a 1,660,931-bit denominator before it multiplies
the probabilities together. Two million bits accommodates that exact calculation and
bounds unchecked growth in these operations.
Refuse a larger result with a diagnostic. Rounding an exact result into a ball would change
the comparisons a program can make, including equality, so callers choose bounded
arithmetic when their calculation allows it.

For a whole power, a part with `k` bits has magnitude at least `2**(k - 1)`, so raising
it to the magnitude of the exponent `p` needs at least `p * (k - 1) + 1` bits. This rejects
unbounded growth before exponentiation. A power that passes the estimate can still exceed
the limit, so check the actual result. Each part that passes the estimate but exceeds the
limit takes fewer than twice the allowed bits. Other covered arithmetic checks the reduced
result, allowing cancellation within the operation.

## Consequences

An accepted result keeps its exact value. The cap applies at these numeric operations.
Ordinary Python operators, number parsing, proof internals, and the exact endpoints of
inexact quantities can still use larger integers. A proof checker can still replay the
same proof using its own arithmetic.
