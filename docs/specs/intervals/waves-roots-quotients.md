---
description: How increases, mean_value, and taylor_bound take waves, roots, and division, where a value between the ends is shown first.
---

# Waves, roots, and quotients

This page is part of [intervals](../intervals.md). Read it when the formula in `increases`, `mean_value`, or
`taylor_bound` has a sine, a cosine, a root, or a division in it, or when it is a function of several unknowns.

`F` may have, besides polynomials in unknowns, the exact waves `sin(u)` and `cos(u)` of an angle, the exact
`pi_angle`, roots, and division. Their rate is worked out by the same chain rule as for a polynomial. A wave
changes as the other wave times the rate of its angle, one over `D` as `-D' / D^2`, and a root of `D` as
`D' / (2 root)`. The claims are those of [the intervals page](../intervals.md).

```python totum
u, a, b = unknown("u"), unknown("a"), unknown("b")


@theorem
def the_sine_does_not_move_faster_than_its_angle():
    """The sine changes by no more than its angle, as |cos| <= 1."""
    with given(b >= a):
        return show(all(mean_value(sin(u), by=u, start=a, end=b, lower=-1, upper=1)))
```

This is `|sin b - sin a| <= b - a` (`|cos| <= 1` is shown for a `u` between the ends, from `sin^2 + cos^2 = 1`).
`taylor_bound(sin(u), by=u, at=0, end=b, order=3, bound=1)` is the Taylor bound of the sine, and `at=0` or an
end of `pi_angle / 2` is an exact angle.

## Division

A division has to be shown above zero where it is put in. A formula is written once, for one `u`, and the
language does not let it divide by what could be zero. So write it where the `u` is taken to be between the ends:

```python totum
u, a, b = unknown("u"), unknown("a"), unknown("b")


@theorem
def one_over_u_does_not_rise():
    """Above zero, 1 / u falls by at most 1 / a^2 for each unit of u."""
    with given(a > 0, b >= a):
        # Only to write 1 / u: u is between the ends, so it is not zero.
        with given(u >= a, u <= b):
            f = 1 / u
        return show(all(mean_value(f, by=u, start=a, end=b, lower=-1 / a**2, upper=0)))
```

The `given` on `u` is for writing `1 / u`, and for nothing else. It is not carried into the claim. The claim is
shown by `increases`, whose proof of the rate has only `a <= u <= b` and what is given outside that says nothing
of `u`. It has to show that `u` is above zero there, as `1 / u` and its rate `-1 / u^2` have to have a value. If
the ends were `-1` and `1`, the claim is refused, though the `given` was written. For `taylor_bound`, the writing
at the runner of each order takes `at <= runner <= end` in the same way, and the proof shows it.

## Roots

A root is the same: `(u**2 + 1).square_root()` is written for `u` between the ends, and the proof of the rate has
to show that what is under it is above zero for each such `u`. A root is refused at an end where it is zero, as
its rate `D' / (2 root)` has no value there, though the root does not fall.

## Help for each order

A claim in `using` is about the one unknown `u` of the interval. A Taylor bound has a runner of its own for each
order, so an item of `using` of `taylor_bound` may be a function: `lambda x: P(x) > 0` is called with the runner
of each order, and its claim is shown inside, for that runner, from what the runners above it are. It is also
taken for true, for the writing of the formulas at that runner only. At the end, the claim that has the end asks
for it to be shown.

## Several unknowns

`along_segment(f, [x, y], [a, b], [c, d], by=t)` is `f` at the point `(a, b) + t((c, d) - (a, b))`, a formula of
`t`. Then `mean_value(F, by=t, start=0, end=1, lower=-M, upper=M)` is `|f(c, d) - f(a, b)| <= M`, if
`|d/dt f| <= M` on the segment, which is shown for each `t` from 0 to 1. It is the mean value theorem for a
function of several unknowns, along the segment between two points. That the segment lies in a set where `f`
is defined and bounded is shown by the same step, for each `t`.
