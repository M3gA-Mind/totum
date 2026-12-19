---
description: How to show that a formula is back at its starting value when a cycle ends.
---

# Returning after a cycle

Use `returns` to show that a motion brings a formula back to its starting value when a countdown reaches zero.

```python totum
q, x, length = unknown("q"), unknown("x"), unknown("length")


@theorem
def the_stroke_returns():
    with given(length > 0, example=[length == 2, q == 2, x == 0]):
        return returns(x == 0, [(q, -1), (x, q - length / 2)], cycles=q, by=length)
```

The motion starts at `q == length` and `x == 0`, with a nonnegative length.
If the motion continues until `q == 0`, then `x == 0` there too.

The countdown's rate must be exactly −1. The rate of the formula that returns must be a polynomial
in the countdown with fixed coefficients. A denominator can contain fixed parameters whose
values are nonzero throughout. A coefficient can name an unknown with no rate or with a zero rate.
The rule refuses a wave of the countdown, a division by it, or a coefficient that involves another moving unknown.

The prover differentiates the formula using the motion's rates, integrates the derivative
from zero to the length, and proves the result is zero. The independent checker re-derives the
derivative, the conditions on its coefficients, and the integral.

`throughout` lists assumptions on the motion up to the end of the cycle. Use `using` for supporting
theorems and `example` for an exact start. The proof covers the end value of a completed cycle.
See [going round](rounds.md) for recurrence.
