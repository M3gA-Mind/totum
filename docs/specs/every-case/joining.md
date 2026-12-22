---
description: Put theorems about one motion together with joined, and check that each one fits the others.
---

# Joining theorems

This page is part of [proofs for every case](../every-case.md). Read it when you have shown several things about one motion, in separate theorems, and want one theorem that
uses them together.

`a() and b()` says that both theorems are true. It does not say that the second is about what the first has shown,
so the reader had to check that. `joined` checks it.

```python totum
far, speed = unknown("x", "m"), unknown("v", "m/s")
push, least = unknown("a", "m s^-2"), unknown("w", "m/s", above=0)
goal = unknown("L", "m")

# A body at x moves at v, and a push a changes v.
motion = [(far, speed), (speed, push)]


@theorem
def it_stays_fast():
    """Pushed only forwards, a body at least w fast stays that fast."""
    return lasts(motion, always=[], never_falls=[speed >= least], throughout=[push >= 0 * push])


@theorem
def a_fast_one_gets_there():
    """A body that is always at least w fast gets to the mark L in the end."""
    return happens(
        far >= goal, motion, counts_down=goal - far, by=least, throughout=[speed >= least]
    )


@theorem
def it_gets_there():
    """The two joined: a body that starts at least w fast gets to L."""
    return joined(
        [it_stays_fast, a_fast_one_gets_there],
        motion,
        once=[far >= goal],
        always=[speed >= least],
        start=[speed >= least],
        throughout=[push >= 0 * push],
    )
```

## What `joined` checks

`a_fast_one_gets_there` assumes `speed >= least` at every moment. `it_gets_there` no longer does, because
`it_stays_fast` shows it. `joined` goes through the theorems in order, and shows for each that:

- its unknowns change here as they do there, and what it takes as fixed is fixed here,
- what it was given, and what it assumes for every moment, is true at every moment here,
- what it needs at the start is true at the moment that has been reached.

Then what the theorem says is known from there on. After `happens`, the moment at which the goal is met has been
reached, and what was true only before it is forgotten. So the order matters, and the two swapped are refused.

## What the words mean

- `always` is what is then shown for every moment from the last one reached, and `once` for that moment itself.
- `start` and `throughout` are assumed, and not shown. `--evidence` lists them. Nothing else that the theorems
  assume is left over. A `sorry` in one of them is passed on.
- `--evidence` lists each goal the motion has to reach, and each goal that the motion has to go on for, as it
  may end before. The independent checker guarantees arrival when the link guarantees it, as `reaches` and
  `settles_at` do, and verifies continuation for the whole joined motion. The ambient rates of followed
  coordinates must be polynomial, and any remaining coordinates must be obtained by integrating polynomial
  rates of coordinates already carried or fixed. A claim in `throughout` can still end the joined motion
  first. `reaches` follows only the unknowns that it is about: the second checker leaves the condition out of
  its words only where each unknown of this motion is followed by it or added up from those that are. See
  [the proof file](../certificates.md).
- A numeric theorem counts at every moment if its premises are true at every moment. With premises
  proved only at the current moment, its conclusion is available there. A theorem that used `show`, or a
  comparison by itself, counts for every moment if what it was given is true at every moment, and otherwise
  for the one that has been reached.
- What a theorem showed is kept whole, whatever else the theorem says. If it showed several things, those that do
  not fit are left out, and at least one has to fit.

## Formulas for unknowns

`theorem.where([(x, formula)])` uses a theorem with a formula in place of an unknown.
For a total integral in a theorem about numbers, placement uses its checked endpoint value.
A total integral can also be the formula put in for an ordinary unknown. If that unknown moves there,
the formula has to change here at that rate, which is worked out. If it is fixed there, the formula has to stay the
same here, as an energy does. A bound that it is `above` has to be shown.

For claims about numbers only, `show` takes theorems too, and shows what they were given:

```python totum
p, q = unknown("p"), unknown("q")


@theorem
def a_cube_is_larger():
    """A number above 1 is less than its cube."""
    with given(p > 1):
        return show(p**3 > p)


@theorem
def for_any_q():
    """The same for q^2 + 2, which is above 1, by the theorem above."""
    return show((q**2 + 2) ** 3 > q**2 + 2, using=[a_cube_is_larger.where([(p, q**2 + 2)])])
```

`for_any_q` rests on nothing but its own numbers, because `q^2 + 2 > 1` was shown on the way.

## Derivatives in the start

`tangent(rates, along=[(x, dx), ...], direction=[...])` adds to a motion how its state at a time
changes with its start: for each pair, `dx` changes at the rate at which x's rate changes when each
tracked y changes at `dy`. These are the first variational equations, worked out by the chain rule.
Pass the result as the rates of `joined` and of the theorems it joins:

```python totum
x, v, dx, dv = unknown("x"), unknown("v"), unknown("dx"), unknown("dv")
k = unknown("k", above=0)
spring = tangent([(x, v), (v, -k * x)], along=[(x, dx), (v, dv)], direction=[1, 0])


@theorem
def kept():
    return lasts(
        spring, always=[], never_falls=[k * dx**2 + dv**2 - k >= 0, k - k * dx**2 - dv**2 >= 0]
    )


@theorem
def a_spring_is_as_far_from_its_start_as_it_was():
    return joined([kept], spring, always=[k * dx**2 + dv**2 - k == 0])
```

`joined` starts each `dx` at its part of the direction, takes every unknown of the rates that has
no rate as fixed, and its words say, after the start:

```text
so, at each moment, dx, dv are how x, v change with their start along (1, 0): the derivatives of x, v, at the same time after the start, as the start moves along (1, 0) from where it is, with all else as it was
so, from then on: -k + k * dx**2 + dv**2 == 0
```

The second checker differentiates the rates again and refuses a rate of `dx` that is not the
derivative, a `dx` that starts elsewhere, and rates that may have no derivative where the motion
goes, or that have what the motion's own rates do not: write `(1 + x**2) / sqrt(1 + x**2)` for
`sqrt(1 + x**2)`, so that one over the root is in the motion. Then the tangents go on exactly as long
as the motion. An unknown not in `along`, such as a clock, starts where it did: its rate may not lean
on one that is. Only `joined` says this; another word takes a tangent as rates. The moment is held, so at
a return or a first hit, whose time moves with the start, this is not the derivative of the state
there. See [ADR 116](../../adr/0116-derivatives-in-the-start.md).

## What each proof contributes

For one comparison at the last moment of a chain, write `show` with the same rates and
start as `joined`. The comparison is the `once` claim. For a comparison from that moment onward,
use `joined` with `always`.

```python totum
x = unknown("x")
rates = [(x, 1)]


@theorem
def bounded():
    return encloses(rates, start=[x == 1], time=1, goal=[x > 3 / 2])


@theorem
def past_the_mark():
    return show(x > 3 / 2, using=[bounded], rates=rates, start=[x == 1])
```

| Earlier proof | What the next proof can use |
| --- | --- |
| [`for_each_n`](../each-n.md) | Its conclusion at one choice of values where `given`, `each`, and `large` all hold. Use `where` to choose values or formulas. |
| [`repeats`](steps.md) | Its `keeps` claims with the initial formulas substituted. Use the same-step induction rule to reuse a later step. |
| [`encloses`](../flows.md) | Its `goal` and interval `always` claims at the exact endpoint. It must be the first link that advances time. |
| [`comes_back`](../rounds.md) | The return goal at the return moment, conditional on getting there when the original return proof is conditional. |
| [`tells`](../methods.md) | Claims about the motion that appear in every ending from the start onward. Put exact rational constants in for the method's fixed unknowns. |

Numeric claims can be used without `rates`. In a motion chain they count at every moment where
all of their premises hold. Motion claims require `rates` and a start that meets the source
theorem's conditions.
