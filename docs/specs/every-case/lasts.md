---
description: Show that a fact about a moving thing stays true for ever, with lasts, and through bounces with event.
---

# What lasts

This page is part of [proofs for every case](../every-case.md). Read it when you want to show that a fact about a moving thing, such as a body above the ground or a
concentration in a flask, stays true at every later time.

`lasts` shows that a fact stays true while things move, when nobody has a formula for the path. This is a body
that goes straight up from a planet, at a speed whose square is above `2 G M / R` by at least `c`:

```python totum
# The pull of the planet, the distance from its centre, and the speed outwards.
pull = unknown("G M", "m^3 s^-2", above=0)
far, speed = unknown("R", "m"), unknown("v", "m/s")
start, slowest = unknown("start", "m", above=0), unknown("w", "m/s", above=0)
spare = unknown("c", "m^2 s^-2")


@theorem
def it_never_comes_back():
    """A body faster than it needs to escape never falls back to its start."""
    with given(spare > slowest**2, far > 0):
        # The distance grows at the speed, and gravity slows it by G M / R^2.
        return lasts(
            [(far, speed), (speed, -pull / far**2)],
            always=[speed > slowest, far > start / 2],
            never_falls=[far >= start, speed**2 - 2 * pull / far >= spare],
        )
```

It shows two things. While all of `always` is true, nothing in `never_falls` falls. And if the claims in `always`
were only just true, `never_falls` would make them true with room to spare. So there is no first moment at
which one fails. All of them have to be true at the start, which you check in a case of your own.

## What is assumed

What is given about something that moves is not used, and neither is what it is `above`, as both may hold only
at the start. A fact of nature that holds at every moment, such as a bound on a force, goes in
`throughout=[...]`. It is assumed, and not shown.


## What has to have a value

`lasts` looks at the first moment at which a claim fails. Just after it, each claim in `always` has to have a value,
or being true at that moment says nothing of the next. So each has to have a value from `throughout`, from what is
given of what does not move, and from the other claims in `always`, as `x > 0` gives the root of `x` one:

```python totum
x = unknown("x")


@theorem
def a_root_keeps_its_value():
    """The root of a number that grows from above zero has a value at every moment."""
    with given(x >= 0):
        rising = sqrt(x) + 1 > 0
    return lasts([(x, 1)], always=[rising, x > 0])
```

The prover puts `x > 0` first, and the root after it. No claim gives a value to itself, or to one that gives it
its own. Nor does one in `never_falls`, as it may be true at that moment only: `-x^2 >= 0` is true where `x` is 0,
and so is `1 + sqrt(-x^2) > 0`, and for `x' = 1` neither has a value a moment later.

A claim that is not shown to have a value is refused. For `x' = -1` and `always=[exp(1 / x) - 2 > 0]`, which is
true where `x` is 1, it says ``cannot show that '- 2 + exp(1/(x)) > 0' has a value at every moment, from
`throughout` and the other claims in `always` ``, and asks for a claim that gives it one.

An integral whose value is not known, such as one that `by_parts` leaves open, may jump as what it is made of moves.
So it may be in a claim of `always`, or in [a share](never-runs-out.md), only if the motion leaves it be.
[ADR 66](../../adr/0066-what-lasts-keeps-its-value.md) says why this is enough.
