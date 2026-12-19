---
description: Show that something comes true in the end with happens, or that a formula settles near one number.
---

# What happens in the end

This page is part of [proofs for every case](../every-case.md). Read it when you want to show that something comes true after some time, such as two bodies meeting, or that a
quantity comes as near as you like to one number.

`lasts` says that something stays true. `happens` says that something comes true. Here two bodies close in on
each other at a speed `v` that nobody knows, but that is at least `w`:

```python totum
# The gap between two bodies, how fast it changes, and how fast that does.
gap, speed = unknown("s", "m"), unknown("v", "m/s")
least, push = unknown("w", "m/s", above=0), unknown("a", "m s^-2")


@theorem
def they_meet():
    """Two bodies that close in at a speed of at least w meet in the end."""
    return happens(
        gap <= quantity("0 m"),
        [(gap, speed), (speed, push)],
        counts_down=gap,
        by=least,
        throughout=[speed <= -least],
    )
```

To run one exact start, give the theorem an [example and a duration](../language.md#examples-of-motion).
The run checks the endpoint goal for `happens` or the bound and direction for `settles`.

## What `happens` needs

`counts_down` is a formula of your choice. While the goal is not met, it has to be at least zero and to fall at a
rate of at least `by`, which is fixed and above zero. So if the motion goes on for longer than
`counts_down / by`, as it was at the start, the goal has been met. A goal with `<` may be met only just after
that time: with `y' = -1` from `y = 5`, `y < 0` is not yet true at 5. Falling is not enough: `x' = -x` falls
for ever and never gets to 0.

- `throughout` holds what is true at every moment until then. It is assumed, and not shown. Often `lasts`
  shows it, in a theorem of its own.
- Some of what has no rate is taken as fixed, here and in `lasts`:
  - an unknown in a formula that is followed over time (`counts_down`, `always`, `never_falls`), or in `by`,
  - one in the share of itself at which something in `always` shrinks,
  - one that something is given about,
  - one that is `above` a number.

  `--evidence` names each of those. If one is not fixed, give it a rate, as the speed has above. A rate that
  nobody knows is an unknown too, such as `push`. Any other unknown may be another number at each moment.
- There are two other ways out: the motion ends first, as at a collision, or something in `throughout` stops
  being true first. For a goal that no motion can meet, such as a gap below zero, one of these has to come.
- It does not say that the goal stays true after that.

## When the goal itself counts down: `eventually`

`eventually(goal, rates, by)` is `happens` with the distance to the goal as what counts down: `-f` for a goal
`f >= 0` or `f > 0`, and `f` for `f <= 0` or `f < 0`. While the goal is not met, that distance has to fall at
a rate of at least `by`, which is fixed and above zero. A drug cleared in proportion to how much is left
never gets to zero, but it gets below any level above zero:

```python totum
# How much drug is left, the share cleared in each unit of time, and a level.
left, cleared = unknown("c", "mol/L"), unknown("k", "s^-1", above=0)
level = unknown("e", "mol/L", above=0)


@theorem
def it_gets_below_any_level():
    """A drug cleared at a share k of what is left gets below any level e above zero."""
    return eventually(
        left <= level,
        [(left, -cleared * left)],
        by=cleared * level,
        throughout=[left > 0],
    )
```

While `c > e`, `c` falls at `k c`, which is at least `k e`. With `left <= quantity("0 mol/L")` as the goal it
is refused, whatever `by` is: `c` falls for ever and never gets to 0. Once the goal is met it stays met, since
the distance would have to rise where it is shown to fall.

## What grows in proportion to itself

Some things grow faster the more there is of them, such as cells that divide. However few there are at the start, they
get to any number. But `goal - x` does not fall at a fixed rate, as `x` may grow as slowly as you like at first.
`1 / x` does, as long as `x` is at most the goal:

```python totum
# The number of cells, the share that divides in each unit of time, and a
# number to get to.
cells, share = unknown("x"), unknown("k", "s^-1", above=0)
many = unknown("L", above=0)


@theorem
def they_get_to_any_number():
    """Cells that divide at a share k get to any number, however few there were."""
    with given(cells > 0):
        return happens(
            cells >= many,
            [(cells, share * cells)],
            counts_down=1 / cells,
            by=share / many,
            throughout=[cells > 0],
        )
```

`given` is there so that `1 / cells` can be written at all. It counts only for the start, so `throughout` has to say it
too. Without that, it is refused: `'(1) / (x)' or its change may have no value before the goal is met`. `lasts` shows
that the cells [never run out](never-runs-out.md), and [`joined`](joining.md) puts the two together.

## What it settles at

Some things come nearer and nearer to a number and never get there. `settles` is for a formula that only falls
and has a floor. A puck slides on ice that slows it by as much as it likes:

```python totum
# The speed of the puck, and how fast the ice slows it.
speed, slowing = unknown("v", "m/s"), unknown("a", "m s^-2")
last, margin = unknown("w", "m/s"), unknown("e", "m/s", above=0)


@theorem
def the_speed_settles():
    """A speed that never rises, and has a floor of 0, settles at one w."""
    return settles(
        speed,
        [(speed, slowing)],
        at=last,
        within=margin,
        never_below=0,
        throughout=[speed >= 0, slowing <= 0],
    )
```

It shows that `speed` never rises and is never below 0. So there is one number `w`, at least 0, and for each
margin `e` there is a moment from which on `w <= v < w + e`. The speeds of the puck have a floor, so they have a
greatest one, `w`. As `w + e` is no floor, the speed is below it at some moment, and then for good. For a formula
that only rises, give `never_above`, and everything is the other way round.

`joined` can then use `w` like any number that is fixed. With `given(w > 0)`, a theorem with `happens` and `by=w`
shows that the puck passes every mark.
[`sliding_puck.totum.py`](../../../examples/sliding_puck.totum.py) has that proof.

## What to know about the number it settles at

- `w` is one number, and not any number. So it is an unknown of its own, without a bound, and neither it nor
  the margin may be in the formula, the rates, or what is assumed. In one theorem it cannot stand for where
  something else settles too: `theorem.where([(w, w2)])` gives it another name, and only an unknown can be put in.
- In `joined`, something can be assumed of `w`, in `given` or `throughout`. That counts only after a theorem that
  shows that there is a `w` and needs nothing of it, so put that one first.
- What is assumed of `w` has to fit what was shown of it, such as that it is at least the floor. One state where
  all of that is true is looked for. That does not find every contradiction. With `z` where `v - w` settles,
  `z > 0` can never be, and no single state shows it. From such an assumption anything follows.
- The moment depends on the margin, and nothing says when it is, or which number `w` is.
- The formula need not get to `w`. And `w` can be the floor even if the formula is always above it: `1 / (1 + t)` is
  above 0 and settles at 0. So `w > 0` does not follow from `v > 0`.
- The motion may end. Then `w` is what the formula comes near to at the end.
- `throughout` is assumed, and not shown, as in `happens`. `--evidence` says what settles at `w`.
