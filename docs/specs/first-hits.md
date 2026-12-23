---
description: Show that a level below zero comes to exactly zero, and by when, with what the proof assumes and what it leaves out.
---

# First hits

`happens` shows that a goal comes true in the end. `hits` shows more: that something which starts
below zero comes to exactly zero, and by when.

```python totum
# A level g that rises at a, a clock t, the least rate c, and a deadline T.
g, a, t = unknown("g"), unknown("a"), unknown("t")
c, T = unknown("c", above=0), unknown("T")


@theorem
def it_hits_by_the_deadline():
    """A level below zero that rises at least at c comes to zero by T."""
    return hits(
        g,
        [(g, a), (t, 1)],
        rising_by=c,
        clock=t,
        deadline=T,
        throughout=[a >= c],
    )
```

It says: `g` starts below zero, and rises at least at the rate `c` while it is below zero. If at the start
`g + c * (T - t) >= 0`, then at some later moment `g == 0` and `t <= T`. The motion may end first, as
with `happens`. A `joined` theorem has to show the start, which is `g < 0` and the deadline, at the moment
where the hit begins.

## The words

`hits(level, rates, rising_by=c, clock=t, deadline=T, throughout=[...])`

- `level` is a formula. The theorem is about the first moment at which it is not below zero.
- `rising_by` is a rate that does not change with time. It has the unit of the change of `level`.
- `clock` and `deadline` go together, or are both left out. The `clock` is one unknown whose rate is
  exactly 1. The `deadline` is a formula that does not change, in the unit of the clock.
- `throughout` is what nature makes true at every moment. It is assumed, and not shown, as in `happens`.
  `--evidence` lists it.
- What it takes from the start, that `level` is below zero and, with a clock, the deadline claim, is not assumed by
  the proof, and `joined` shows it. `--evidence` lists it too, as `at the start`, so that a theorem used alone does
  not look as if it rested on nothing.

## What it shows

For every state in which `level` is below zero, the prover shows:

1. `rising_by` is above zero.
2. `level` changes at a rate of at least `rising_by`.

And, without taking it that `level` is below zero:

3. `level` has a value. Nothing is divided by zero in it, and no root is taken of what is below zero.

Why that is enough. Take the first moment at which `level` is not below zero. Before it, `level` is
below zero, and by 2 it has risen by `rising_by` for each unit of time that went by. So if the motion goes
on for `-level / rising_by` from the start, that moment comes. It cannot be later, as `level` would then
be below zero at a moment where it has risen back to zero. By 3, `level` has no jump, so at that moment
it is not below zero, and it was below zero just before it. So it is exactly zero. `happens` cannot say
this, as its goal `level >= 0` gives only that it is not below zero.

With a clock, the start has `level + rising_by * (deadline - clock) >= 0`. That makes `-level / rising_by`
at most `deadline - clock` at the start, and the clock runs at the rate 1. So at the moment of the hit,
the clock is at most the deadline. The theorem says both of these at one moment: `level == 0` and
`deadline - clock >= 0`. That moment is the first one at which the level is zero or above, and not only a
later one.

## What it checks

The checker reads all of these from the file, and makes the statement itself:

- The statement is a first hit: `start` is `-level > 0`, and with a clock also
  `level + rising_by * (deadline - clock) >= 0`. The goal is `level == 0`, and with a clock also
  `deadline - clock >= 0`. A file that says something else is refused.
- The clock has a rate, and it is exactly 1. The rise and the deadline are not in the rates, and are
  in the unknowns that never change.
- Each of the three things above is proved, from `given` and `throughout`. The first two may take it
  that `level < 0`. The third may not: it has to hold where `level` first is not below zero.
- The change of `level` is worked out by the checker, as in `lasts` and `happens`.

The tests break each of these. Another start, a weaker deadline, a goal without the zero, a clock that
runs at 2, a clock without a rate, a rise or deadline that is not fixed, a missing proof, and a proof of
the value that leans on `level < 0` are all refused.

## What it does not do

- It says nothing about what happens after the hit. What a collision or a bounce does has to be given
  as an event in `lasts`. No rule yet says that an event fires at the first hit.
- It does not find the hit. The level and the rate are named by you. A level that can rise more and
  more slowly, such as one that approaches zero for ever, is refused, as in `happens`.
- It shows one hit. A return map, with a hit after a hit, has to be built with `joined`. What `joined`
  carries over is claims, so what a return map says of the other unknowns is not carried over.
- It hits from below, and by a fixed rate. A hit from above is the same with `-level`. A hit that is
  tangent, with a rise that goes to zero there, is not covered.
- It does not know whether the motion goes on. The motion may end first, and `--evidence` says what
  the theorem waits for. The [second checker](certificates.md) prints "unless the motion ends first".
  A `joined` with `by=(t, T)` that waits for it says more: if the motion is still going on at the moment
  `t` is `T`, the moment has come by then. See
  [by a deadline](every-case/joining.md#by-a-deadline-and-the-first-moment-of-something).

## Where it lives

The prover is [`hits`](../../src/totum/prover/motions/limits.py#L47). The checker is `_check_hits` in
[the certificate file](certificates.md). The decision, and what was decided against, is
[ADR 41](../adr/0041-first-hits.md). [ADR 87](../adr/0087-causal-structure.md)
uses `hits` on `1/theta` to say that light rays which converge meet within `2 / |theta_0|`.
