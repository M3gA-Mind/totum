---
description: How lift_angle gives a point that goes round the origin an angle that moves without a jump, and what it assumes.
---

# The angle of a point that goes round

A point `(x, z)` in the plane moves, and it never reaches the origin. Then it has an angle that moves with it
without a jump, and that goes past a whole turn if the point goes round. That is the lift of a path in the plane
without the origin. A three-body proof needs it (K7-A17): the point is `e (cos theta, sin theta)` with `e > 0`, and
`theta` is a continuous function of time.

`lift_angle` shows it for a motion that has no formula.

```python totum
# A point (x, z) that moves at (p, q), which changes at (dp, dq).
x, z, p, q = unknown("x"), unknown("z"), unknown("p"), unknown("q")
dp, dq, theta = unknown("dp"), unknown("dq"), angle("theta")
motion = [(x, p), (z, q), (p, dp), (q, dq)]


@theorem
def the_point_has_a_lifted_angle():
    """A point that never reaches the origin has an angle with no jump."""
    return lift_angle(x, z, motion, theta, throughout=[x**2 + z**2 > 0])


@theorem
def a_match_at_the_start_lasts():
    """If x = e cos theta and z = e sin theta at the start, so they stay."""
    with given(x**2 + z**2 > 0):
        # The distance from the origin, and the rate at which the angle turns.
        e = sqrt(x**2 + z**2)
        lifted = [*motion, (theta, (x * q - z * p) / (x**2 + z**2))]
        return joined(
            [the_point_has_a_lifted_angle],
            lifted,
            start=[x == e * cos(theta), z == e * sin(theta)],
            always=[x == e * cos(theta), z == e * sin(theta), e > 0],
            throughout=[x**2 + z**2 > 0],
        )
```

## What it does

`lift_angle(x, z, rates, theta, throughout=[...])` gives `theta` the rate

```text
theta' = (x z' - z x') / (x^2 + z^2)
```

where `x'` and `z'` are the changes of `x` and `z` along `rates`. It adds that pair to the rates, and shows with
`lasts` that a match at the start is a match for ever:

- At the start, `x = e cos(theta)` and `z = e sin(theta)`, with `e = sqrt(x^2 + z^2)`.
- At every later moment, the same, and `e > 0`.

`x` and `z` may be formulas of the state and not bare unknowns, and `rates` may be anything that `lasts` takes.
`always`, `never_falls`, `using`, `example`, and `so` are as in [`lasts`](every-case.md), for what else is needed,
and they may use `theta`. `events` are not taken: a sudden change could turn the point, and `theta` does not
follow a jump.

## What it assumes

- **The point stays off the origin, and `throughout` says why.** It has to show that `x^2 + z^2` is above 0. Say
  `x^2 + z^2 >= c` with `c > 0` given, or just `x^2 + z^2 > 0`. It is assumed and not shown, as in
  `lasts`: it is what `theta'` divides by. A `given` about a point that moves does not count, as it may be true only
  at the start. The theorem lists the claim, and `x^2 + z^2 > 0` with it, as holding at every moment.
- **The start match is a hypothesis, and is never found.** The theorem says `at first` and then claims that the
  point and `e (cos theta, sin theta)` agree. They are given as two pairs of claims with `>=`, as that is what
  `lasts` keeps. A `joined` with `start=[x == e * cos(theta), z == e * sin(theta)]` ties them to the exact match, and
  checks that it is enough. A match that is not exact is refused: only `x == e cos(theta)`, the signs turned, the
  sine and cosine swapped, or `>=` for `==`.
- **Nothing says that a start angle exists.** That every point other than the origin is `e (cos a, sin a)` for
  some `a` is a separate claim (K7-A16), and it is not shown here. Without it, no start is known to match.
- **The motion goes on**, without a jump, as for `lasts`. Nothing says that it does.

## Why it is sound

`lift_angle` is `lasts`, and the second checker takes it as that. It has no rule or atom of its own, and nothing
that the checker reads is new. With `c = cos(theta)`, `s = sin(theta)`, and `e = sqrt(x^2 + z^2)`, it keeps

```text
F = (x c + z s) / e - 1        G = (x s - z c) / e
```

in `never_falls`, each both ways (`F >= 0` and `-F >= 0`, and the same for `G`). Where `x^2 + z^2` is above 0, the
chain rule `c' = -s theta'`, `s' = c theta'`, the circle `s^2 + c^2 = 1`, and `e^2 = x^2 + z^2` make the change of
`F` and of `G` exactly 0. So neither falls. They are `cos(a - theta) - 1` and `sin(a - theta)` for `a` the angle
of the point, and their change is 0 because `theta` and `a` change at the same rate.

At the start `F = G = 0` is the same as the match. Then at every moment `F = G = 0`, and

```text
x - e c = c e F + s e G        z - e s = s e F - c e G
```

which are 0, as the prover shows from `F` and `G` kept at 0. The checker reads the statement as a `lasts`, works
out the rates itself, and refuses a changed rate of `theta`. The rate is not free: no other rate keeps both `F` and
`G`, as `F = G = 0` makes `theta` an angle of the point, and a lifted angle moves at that rate.

## What it does not do

- It does not show that the point stays off the origin, only what follows if it does.
- It does not find a start angle, or show that there is one.
- It does not show that the lifted angle is the principal one. It is one angle that moves without a jump, and
  that is what was asked for. Adding a whole turn to `theta` at the start gives another.
- It takes no events, so it cannot follow a collision.
- A float run is a guess and not a proof, and the tests have one only as a check.
- It is slow for a point that is a long formula, as `lasts` is.

The test file `tests/test_angle_lift.py` breaks each part: a wrong or missing rate, a throughout that does not keep
the point off the origin, a dropped or changed start claim, and a start that is not the exact match. The reason
for the design is [ADR 49](../adr/0049-lift-the-angle-of-a-point.md).
