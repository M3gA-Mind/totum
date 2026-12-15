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

Nor may they pick a formula. `max`, `min`, an `if`, and `x if c else y` ask whether a comparison is true, and
choose by the answer. So does the root of `1 / x**2`, which is written as `1 / x` where `x > 0` is shown. Here
`max(x, -x)` is `x`, as `x >= 0` is given:

```python
x, v = unknown("x"), unknown("v")


@theorem
def it_swings_inside_the_circle():
    """With a pull of the size of x back towards 0, x^2 + v^2 never rises above 1."""
    with given(x >= 0):
        pull = max(x, -x)
    return lasts([(x, v), (v, -pull)], always=[], never_falls=[x**2 + v**2 <= 1])
```

That is false: once `x` is below 0, the pull is away from 0, and the body goes for ever. So `lasts`, and every
other word about a motion, asks each such choice again, with nothing given about what moves and nothing that it
is `above`. If the answer is no longer shown, the theorem is refused:

```text
'- 2 x > 0' was answered no on line 8 of swing.totum.py, which may pick a formula. That came from what is
given, or from what an unknown is `above`, and it is about x, which `lasts` moves. So it may be true only at
the start, and the motion may leave it. Do not let what moves choose a formula: write a formula with no
choice in it, or one theorem for each side, joined where the motion crosses. If nature keeps it so at every
moment, say so in `throughout`
```

With `throughout=[x >= 0]` the choice holds at every moment of the motion, and the theorem says so: it is then
about motions that stay where `x >= 0`. What is never a choice:

- a choice about what does not move, or one that is shown without what is given, as for `max(x**2, 0)`,
- a check that lets the work go on: an `assert` that holds, the range of a law that holds, and Totum's own check
  that a root or a division has a value, as in `sqrt(x)`. `abs(x)` is a root, and no choice,
- an `if` that [takes cases](../cases.md), as each side is taken, and not given. That `if` picks one formula
  for the whole motion, as that page says.

A check that fails is a choice, as a program can catch the error and go on in another way. So is an `assert` or
a law's range that holds inside a `try`, as the `except` is then left out. Totum's own check that holds is not:
the root or the log that it lets be made has no value where it would fail, and no motion goes there. A `with` is taken to let errors through, as
`given` does: one whose manager swallows them, such as `contextlib.suppress`, is not seen.

A choice at the top of a program counts in each of its theorems, and in each program that `use`s it. One in a
theorem counts in that theorem. If the theorem changes something outside itself, such as a name, a list, or an
object, a choice by what is given in it refuses it, and a choice by what an unknown is `above` counts in the rest
of the program. A cache of `functools` forgets what it worked out in a theorem, so that the next one works it out
again. See [ADR 69](../../adr/0069-choices-stay-in-their-claim.md). So make each formula in the theorem whose
motion it is in, or at the top of the program.

The theorem still rests on what is given, so it has to be able to hold at the start. Some state has to meet all
that is given, all of `always`, `never_falls`, and `throughout`, and what each unknown is `above`. Else no motion
starts so, and anything would follow. So `with given(x > 0):` around `lasts([(x, -1)], always=[x < -1])` is
refused with "no state was found at the start that meets all claims of `always`, `never_falls`, and
`throughout`, all that is given ('x > 0'), and what each unknown is above. A theorem about such a start would be
about no motion at all. If there is one, name it with example=[x == 2, ...]". `happens`, `hits`, `settles`,
`joined`, `repeats`, `reaches`, and `encloses` ask the same, each of its own claims about the start.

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

## Through sudden changes

A ball in flight moves without a jump, and then it bounces. `event` says what a sudden change makes of the
unknowns, and `lasts` takes any number of them in `events`. Here a floor gives back a share `e` of the speed:

```python totum
# The height above the floor, the speed upwards, gravity, and the height
# it was dropped from.
height, speed = unknown("x", "m"), unknown("v", "m/s")
pull, top = unknown("g", "m/s^2", above=0), unknown("top", "m")
share = unknown("e")

# At the floor, a bounce turns the speed round and keeps a share e of it.
bounce = event([(speed, -share * speed)], when=[height == 0])


@theorem
def a_ball_never_rises_above_where_it_was_dropped():
    """A ball that bounces back no faster than it came stays below top."""
    with given(share >= 0, share <= 1):
        # Its energy of motion and of height never rises above that at the top.
        return lasts(
            [(height, speed), (speed, -pull)],
            always=[],
            never_falls=[speed**2 + 2 * pull * height <= 2 * pull * top],
            throughout=[height >= 0],
            events=[bounce],
            so=[height <= top],
        )
```

## What an event does

The motion is a row of flights. In a flight the unknowns change at their rates. Between two flights one event
happens, and the next flight starts from what the event makes of the last state. For each event, `lasts` shows one
more thing: if every claim is true just before the event, it is true just after. So the claims hold in every
flight, after any number of events. [`bouncing_ball.totum.py`](../../../examples/bouncing_ball.totum.py) has the
whole program.

- `when` holds what is true just before the event. It is assumed, and not shown. Nothing here says that the
  event happens, or when. The claims hold for every mix of flights and events.
- All of `throughout` is assumed at every moment of every flight, the first and the last too. What keeps a
  flight inside its bounds, such as a floor, goes there. An event is refused if it can never happen with all of
  that true, and also if no flight could ever follow it.
- An unknown that an event changes needs a rate, which can be 0. What is given about it is not used.
- `so` holds claims that follow from the others at every moment, such as the height above. They do not have to be
  true with room to spare or to never fall, and nobody has to check them at the start.
- If events pile up, as the bounces of a ball that comes to rest do, the claims hold at every moment before all
  of them have happened. Nothing is said about what comes after.
- An event that breaks a claim is refused with a case. For a floor that doubles the speed it says
  `'- 2 x g - v^2 + 2 g top >= 0' is not kept by the event 'v -> - 2 v': it fails if the event happens at x = 0,
  v = -5, g = 3, top = 5`.
