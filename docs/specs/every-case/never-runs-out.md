---
description: Show that an amount which shrinks in proportion to itself stays above zero for ever.
---

# What never runs out

This page is part of [proofs for every case](../every-case.md). Read it when you want to show that an amount which a process uses up never reaches zero, as with a
reactant, a drug in the blood, or a cooling cup.

An amount that a reaction uses up shrinks more slowly as there is less of it. It comes near zero and never
reaches it. The first rule of `lasts` cannot show that, because where `a` is only just zero its change is zero
too, and not above it. `lasts` has a second rule for a claim in `always` that something is above zero:

```python totum
# A + B -> C, at a rate k a b that grows with each amount.
a, b, c = unknown("a", "mol/L"), unknown("b", "mol/L"), unknown("c", "mol/L")
k = unknown("k", "L/mol/s", above=0)
flow = k * a * b


@theorem
def no_reactant_runs_out():
    """A and B are used up, but stay above zero for ever."""
    return lasts([(a, -flow), (b, -flow), (c, flow)], always=[a > 0, b > 0], never_falls=[c >= 0])
```

The change of `a` is written as `a` times a share, plus a rest. Here `-k a b` is `a` times `-k b`, plus
nothing. The claim lasts if the rest is at least zero while all of `always` is true, and if the share has a value
even where they are only just true. Then `a` is at least what it was at the start, times e to the sum of its
share over the time so far, which is above zero. This is the Darboux rule of differential dynamic logic (Platzer
and Tan, J. ACM 67, 2020).
[`nothing_runs_out.totum.py`](../../../examples/nothing_runs_out.totum.py) proves it for a reaction, for the SIR
model of an epidemic, and for a cup of coffee that cools.

## More than one unknown

The claim may be about more than one unknown. A cup at `T` in a room at `room` cools at `-k (T - room)`, by
Newton's law of cooling. That is `T - room` times `-k`, so the gap never closes:

```python totum
hot, room = unknown("T", "K"), unknown("room", "K")
k = unknown("k", "s^-1", above=0)


@theorem
def coffee_is_never_colder_than_the_room():
    """A cup hotter than the room cools, but stays hotter than the room."""
    return lasts([(hot, -k * (hot - room))], always=[hot - room > 0])
```

## How the share is found

For one unknown, the share is what is left of each term with it in it. For a formula such as `T - room`, no term
has it in it, so a share has to be found. The search for proofs looks for it, as one more column of each sign for
each monomial that it may have. What it finds is checked like any other proof: the code that adds up the parts
also adds the share times the formula.

## What the rule accepts and refuses


- What comes in may rest on other claims. For A and B that turn into each other, `a` gains `k2 b`, which is
  above zero while `b > 0` is in `always`.
- A rest that may be below zero is refused with a case. For an `x` that falls by 1 each second it says
  `cannot show that 'x > 0' lasts: its change is x times a share, plus - 1, which may be below zero, as for x = 1/5`.
  So is `x' = -sqrt(x)`, which empties `x` in a finite time.
- An unknown in the share that has no rate is taken as fixed, and `--evidence` names it. For `v' = -d v`, a `d` that
  may be any number at each moment could grow without bound and bring `v` to zero: `v = (1 - t)^2` has
  `d = 2 / (1 - t)`. If `d` is not fixed, give it a rate, such as `(d, unknown("d'"))`. Then `d` changes without a
  jump.
- A share that has no value where the unknown is zero is refused, as the unknown may reach zero in a finite time.
  `x' = -x / x^2` is `x` times `-1 / x^2`, and empties `x` as `x' = -1 / x` does. Only tests check this, as the
  random motions in [what to trust](../every-case-trust.md) have no share without a value.
- With `using=[x != 0]` it is shown, if a rate divides by `x`. A motion goes on only while its rates have a value, so this
  one ends before `x` gets to zero, as a fall to a point that pulls with `1 / r^2` does. What is shown is then true for
  as long as the motion goes on, which may not be long. So `lasts` does it only if it is asked to, and `--evidence`
  says `the motion ends before 'x' gets to zero, as a rate divides by it`.
- Where a formula is 0 and its change can be below zero, the claim is refused with that case. A cup that cools
  towards 0 K, and not towards the room, says `cannot show that 'T - room > 0' lasts: where 'T - room' is 0, its
  change can be below zero, as for T = 2, k = 1/1000, room = 2`.
- A share for a formula is a polynomial, of degree up to that of the change less that of the formula, with no
  more than 120 terms. A claim that needs more is refused. So is one that holds for another reason, such as
  `x + 2 > 0` for a point that goes round a circle of radius 1. Say why in `never_falls`, here
  `x^2 + y^2 <= 1`, and the first rule shows it.
- A claim that is `>=`, as in `never_falls`, still has to have a change of at least zero.
- The claim itself has to have a value from those before it, as [any claim in `always`](lasts.md#what-has-to-have-a-value)
  does. Else `1 / x > 0` would last for `x' = -1`, as its change `1 / x^2` is not below zero while it has a value.
- A share with an integral in it whose value is not known, and that the motion moves, is refused. It may jump, and
  grow without bound: for `z' = 1` and `p' = A p`, with `A` an integral by parts that runs to `z`, there is a path for
  each moment that makes `p = (1 - t)^2`, which reaches 0.
