---
description: How no_closed_orbit shows that a motion in the plane has no path that comes back, for every number that a rate leaves open, by Bendixson and Dulac.
---

# Paths that cannot close

Two numbers, `x` and `y`, change at rates that depend on both. A path that comes back to where it began is a
*closed orbit*. For prey and predators it is a rhythm of fixed size. Bendixson and Dulac gave a rule that says there is
none, and `no_closed_orbit` shows it for rates with numbers that nobody has chosen.

```python totum
x, y = unknown("x"), unknown("y")
drag, stiff = unknown("drag", above=0), unknown("stiff", above=0)


@theorem
def a_spring_with_drag_never_swings_for_ever():
    """A stiffening spring that is rubbed at any rate above zero has no closed path in the plane."""
    return no_closed_orbit([(x, y), (y, -stiff * x - x**3 - drag * y)])
```

## What it does

`no_closed_orbit(rates, weight=1, where=[...])` takes `rates = [(x, p), (y, q)]`, a weight `B` that may be a formula
of both places, and a region. It works out the *divergence*:

```text
D = slope of (B p) in x + slope of (B q) in y
```

If `D` is above zero at every place of the region, or below zero at every one, then no closed orbit lies in the
region. The theorem shows which, for every number that the formulas leave open, and refuses if it cannot show either.

- `where` lists half-planes, each `>` or `>=` and linear in `x` and `y`, such as `x > 0` or `x + y <= c`. Their overlap is
  convex, so it has no hole. A claim that is not a half-plane, such as `x**2 + y**2 > 1`, is refused: a ring has
  a hole, and a path may go round it.
- `x` and `y` are unknowns with no bound of their own. Say where they may be in `where`.
- What is given of other numbers is taken as it stands. What is given of `x` or `y` is left out: it is `where`.
- `B`, `p` and `q` have to have a value in the whole region, and be smooth there. A formula that divides by what
  could be zero in the region is refused. Floors, a least, and integrals are refused.
- `using` is as in `show`.

## Why the rule is true

A closed orbit bounds a patch of the plane. The patch lies in the region, as a convex region has no hole. The path
goes along `(p, q)`, so it goes along `(B p, B q)` too, and the field has no part across the path. By Green's theorem
the flux out of the patch is the integral of `D` over it, so that integral is zero. But `D` has one sign at every
place, so the integral is not zero. `B` is not asked to be above zero.

With the weight `1 / (x y)`, prey `x` and predators `y` that crowd themselves have
`D = -prey / y - predators / x`, which is below zero in the quadrant. Without crowding `D` is zero, and the rule is
refused, as it must be: those paths do close. See
[`bendixson_dulac`](https://github.com/tinyhumansai/totum/blob/main/src/lib/motion/bendixson_dulac.totum.py).

## What is assumed, and what the second checker does

Green's theorem is assumed, as the rule of a proof file. The checker has a rule of its own for it,
`no_closed_orbit`, and works the divergence out again from the rates and the weight that are written down. It asks
that the claim of the statement is that, or its opposite, above zero, that the proof of it has every atom in the
formulas with a value, that each claim of the region is linear in the two places with nothing else in it but
unknowns, and that nothing given is about the places. [The rules](certificates/rules.md) say more.

It does not show that a closed orbit would be a smooth curve: that is what a path of the motion is, for rates that are
smooth. It says nothing of paths that are not closed, nor of a region with a hole. An empty region has no orbit, and
says so too. [ADR 75](../adr/0075-no-closed-orbit-has-a-rule-of-its-own.md) says why.
