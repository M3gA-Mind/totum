---
description: Show where the one motion that is regular at a singular point is a short time on, from a series at the point, with a bound on what the series leaves out.
---

# Motions that start at a singular point

Some rates cannot be followed from where the motion begins. The equations of a star have `r` below the
line in the rate of the pressure, and at the centre `r` is 0, with the mass 0 as well. The ball of a star, a
Bessel function, and the Lane-Emden equation have the same trouble. A series at the point says what the motion
is near it. `emerges` shows what that series is worth: that one motion is regular at the point, and where it is
a short time on, up to a bound that the checker works out.

```python totum
# Lane-Emden with n = 1, from the centre of the ball: th is sin(x) / x, and u is th' / x.
x, th, u, left = unknown("x"), unknown("th"), unknown("u"), unknown("left")


@theorem
def the_ball_at_one_half():
    """From the centre, th is between 0.95885 and 0.95886 when x is 1/2."""
    with given(x > 0):
        rates = [(x, 1), (th, x * u), (u, -(th + 3 * u) / x)]
    return emerges(
        rates,
        clock=x,
        series=[(th, 1 - x**2 / 6 + x**4 / 120), (u, -exact("1/3") + x**2 / 30)],
        until=exact("0.5"),
        remainders=[(th, left)],
        goal=[
            th > exact("0.95885"),
            th < exact("0.95886"),
            left > -exact("0.00001"),
            left < exact("0.00001"),
        ],
    )
```

The exact answer is `sin(1/2) / (1/2) = 0.958851...`. The program does not know that.

| Write | What it does |
| --- | --- |
| `emerges(rates, clock=x, series=[(z, formula), ...], until=x1, goal=[...], remainders=[(z, rest), ...])` | shows that one motion is regular where the clock is 0, is each `z` as its series plus a remainder, and meets `goal` when the clock is `x1` |

- `rates` is as for [`reaches`](orbits.md), and `clock` is the unknown that changes at the rate 1. It is 0 where
  the motion begins, and some rate has a denominator that is 0 there.
- `series` has one pair for each other unknown that moves: a polynomial in the clock and in unknowns that never
  change. Its value at the clock 0 is where the motion begins.
- `until` is an exact number above 0. The unknowns are dimensionless: scale them first, as the star does.
- `remainders` names, for some unknowns, the unknown `rest` that stands for what is left of `z` over its series
  when the clock is `until`. `goal` can bound it. A later `reaches` can then start from `z == series + rest`.
- `goal` has claims with `>`, `>=`, `<`, or `<=` of plain unknowns, true when the clock is `until`.
- Each unknown that never changes needs two ends, as `given(a >= 1, a <= 2)` says. The claims hold for all of them.

## How it works

The unknown `z` is its series `M` plus the clock `c` to the power `j` times a number `u` that is in a box. Where `c`
is above 0, `z` solves the rates exactly when `u` is a fixed point of

    (T u)(c) = c^(-j) times the integral from 0 to c of (the rate of z at M + s^j u) - M'(s) ds.

The checker puts `M + c^j u` into each rate, less the rate of `M`, as polynomials over one denominator. It takes
the lowest power `c^p` out of both parts, so that the 0 over 0 is gone, and bounds what is left with intervals.
For the numbers that never change it works about the middle of each box, so that a term and its opposite cancel.
Then it asks two things of each unknown:

1. `p + 1 - j` is not below 0, and the image of the box lies in the box. So `T` takes paths in the boxes to paths in
   them, and is continuous at 0.
2. The slope of each rate in each other unknown is `c^s` times a number, and the sums of the resulting
   distance bounds, scaled by the sizes of the boxes, are below 1. So `T` shrinks distances, and by Banach it has
   one fixed point.

That fixed point is the one motion with each `u` in its box. It is regular at 0, and has the series as its place
there. At the end, `u` lies in the image of its box at the clock `until`, which is narrower than the box, and
`goal` is shown from that. `certificates/emerges.py` has this as `_check_emerges`. The search that picks the orders `j`
and the boxes is in `centres.py`, and is not trusted.

## What it measured

| Case | Series | Result | Time |
| --- | --- | --- | --- |
| the ball above, to 1/2 | to `x^4` and `x^2` | `th` is the series less 0.0000034 to 0.0000028 (the exact is 0.0000031, from `x^6 / 5040`) | 0.15 s |
| a star, `e = p + 1`, central pressure 2.0290 to 2.0292, to 0.01 | to `r^2` and `r^5` | the remainders of the series are inside the bounds that a paper proof gave | 0.3 s |

## Limits

- It says that the motion that is regular at the point, with that series, is there. A motion that is singular
  there is not spoken of.
- The series has to be right to a power of the clock that the rates need. If it is too short it is refused: "the
  series is too short: what is left of its rate is of too low a power", or, if the remainder pulls its own rate,
  "the map of paths does not shrink distances".
- It follows the clock from 0 to `until` and no further. From there, [`reaches`](orbits.md) follows the motion
  with the end of this as its start, if the claims of `goal` are what `reaches` starts from.
- Rates are sums, products and divisions of unknowns. A root, `exp` and `log` are not supported.
- A denominator has to be 0 only at the clock 0, in the powers of the clock: after taking out the lowest one, what
  is left must not be 0 anywhere in the boxes.
- The unknowns have no units.
