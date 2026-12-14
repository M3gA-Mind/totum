---
description: Put things with state into a world, say which rules act on them, and move the clock forwards or back.
---

# Worlds

This goes with [the language](language/laws.md#worlds).

```python
bodies = use("moving_bodies")
still = quantity("0 m/s")
ball = bodies.body(quantity("1 kg"), (quantity("20 m"),), (still,))

start = world().add("ball", ball).let(bodies.moves, bodies.falls)
later = start.after(quantity("2 s"))

assert later.ball.place[0] < quantity("0.4 m")
assert later.before(quantity("2 s")) == start
```

| Write | Meaning |
| --- | --- |
| `world()`, `world(quantity("1 fs"))` | an empty world at time zero, and how often its clock ticks |
| `w.add("ball", ball)` | the world with a thing in it, made with `thing` or by a program |
| `w.let(moves, falls)` | the world with more rules acting |
| `w.after(time)`, `w.before(time)`, `w.at(time)` | the world later, earlier, or at a time on its clock |
| `w.ball`, `w.things`, `w.time`, `w.tick` | what is in it, and when |
| `w.finer(2)` | the same world with each tick cut in two |

Nothing changes a world: each of these gives another one. A tick is the smallest unit of time, and
is 1 ms unless stated. A time between two ticks is an error.

A rule gives a rate for each property that it changes, and the rates of all rules add up. Its
docstring is required:

```python
@rule(reverses=True)
def falls(world):
    """Near the ground, everything speeds up downwards alike."""
    return {"ball": {"velocity": (quantity("-9.8 m/s^2"),)}}
```

A property that changes is an exact number, a quantity, an amplitude, a tuple of them, a dictionary
that names each of them, or a value that can be added and multiplied by a number. So a quantum
state can be a property, and Schrodinger's equation a rule.

Going back. A world that has been somewhere goes back to exactly the state that was there, with
any rules. Going back before its start means following the rules backwards, so each must say
`reverses=True`. Friction and the spreading of heat cannot: they lead from many pasts to the same
present. Each tick back is also followed forward again, and it is an error if that does not return.

Changing it midway. `later.add(...)` and `later.let(...)` act from that moment on. Before it,
the world is what it was.

How good it is. A state is an estimate with no bound, and any bounds on what moves are dropped
on the way. Half the tick leaves about a sixteenth of the error, if the rules change smoothly, so
compare with `w.finer(2)`. Claims that look at a world that moved say that they rest on steps in
time, unless they kept only a number from it outside the claim.
