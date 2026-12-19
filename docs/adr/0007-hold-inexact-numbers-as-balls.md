# 7. Hold inexact numbers as balls

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

[ADR 0004](0004-bound-the-error-of-inexact-numbers.md) gives each inexact quantity a value and
a bound on its error. Both were fractions. Python reduces a fraction to lowest terms after
every step, and most of the time spent checking the library went into that, although inexact
values are rounded to a power of two and have nothing to reduce.

Arb, the standard library for this kind of arithmetic, stores the middle of the bounds as a
binary number instead of a fraction. Our measurements and its design are in
[the research notes](../research/compilation/exact-arithmetic.md).

## Decision

- An inexact quantity is held as a ball: a middle, a radius, and a power of two that scales
  both. All three are whole numbers. `balls.py` does the arithmetic and nothing else.
- An exact quantity is still a fraction, so `quantity("1 m") / 3 * 3` is still exactly 1 m.
- `value` and `error` are worked out from the ball when asked for. Programs do not change.
- One run of the `totum` command checks each program once, however many others use it.

## Consequences

- Checking the library and examples takes about 3.3 s instead of 19 s on the same machine, and
  gives the same results.
- Every bound had to be argued again. The arguments are in `balls.py` and `functions.py`, and
  tests compare them with exact fractions across numbers of very different sizes.
- The radius is a whole number of the middle's last digits, so a nearly exact value has a
  slightly wider bound than before, by about one part in 2^160.
- Exact fractions still take time to reduce. [ADR 0089](0089-refuse-oversized-exact-results.md)
  limits their size at exact arithmetic boundaries.
