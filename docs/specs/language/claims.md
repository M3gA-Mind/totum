---
description: How to write a claim with assert, and the seven things a passing claim can rest on.
---

# Claims

A claim is a statement that the checker tests. This page is for your first checks: it shows the plainest kind, an
`assert`, and then lists what a claim that passes can rest on. It is part of [the language reference](../language.md).

## Unit tests

Write a plain `assert` for each thing that should be true. There is nothing to import or set up:

```python totum
phases = use("phases")

# Water is two hydrogens bonded to one oxygen, and weighs 18.015 u.
assert water == H - O - H
assert mass(water) == exact("18.015")

# What each is in a room. The second is false, and says why after the comma.
assert phases.state(water) == phases.liquid
assert phases.state(oxygen) == phases.liquid, "oxygen is a gas in a room"
```

Run the file with `totum`. Every false line is reported, not only the first, with the reason
after the comma if you gave one:

```text
water.totum.py:9: error: this is false: phases.state(oxygen) == phases.liquid (oxygen is a gas in a room)
```

Use `@theorem` instead when a claim needs a name or takes several steps.

An `assert` outside a function must be `True` or `False`, like a theorem. Python alone would
also accept `assert mass(water)`, because a number counts as true, but Totum does not.
[`examples/common_molecules.totum.py`](https://github.com/tinyhumansai/totum/blob/main/examples/common_molecules.totum.py)
is a longer example.


## What a result rests on

Not every claim that passes is equally strong. `totum` counts the claims that rest on more than the numbers
in the program:

```text
decay.totum.py: ok (2 laws, 12 theorems; resting 12 on measurements, 1 on agreement)
```

- On measurements: the claim looked at a number that came from `measured`, however far
  back. It holds only if that number is within its bound.
- On agreement: `agrees` found two inexact numbers consistent, which does not show that they
  are equal.
- On reductions: a formula stood in for raw physics that it was compared with in a few cases.
- On steps in time: it looked at a [world](laws.md#worlds) that had moved, whose error has no bound.
- On the trig circle: it used a sine or cosine of a symbolic angle, which rests on [the exact wave rule](../../adr/0034-exact-waves-at-a-symbolic-angle.md).
- On sorry: a step of it, or of a theorem that it uses, is [still missing](../sorry.md).
- On assumptions: a proof [for every case](../every-case.md) took something as given.

A claim can rest on several. `totum --evidence FILE...` says which rest on what, and lists the paths of a claim that
[took cases](../cases.md). It cannot know where a number came from if the program writes it with `exact` or `quantity`, or
takes the `.value` of a measured quantity outside a theorem, so use `measured` for what was measured.
