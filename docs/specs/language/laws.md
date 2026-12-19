---
description: How to state a law with its range, a reduction that replaces a simulation, a search, and a world.
---

# Laws, searches, and worlds

This page is for writing down a rule of nature, and for the words that go beyond a single check: a reduction that
replaces a simulation, a search for new laws, and a world that moves in time. It is part of
[the language reference](../language.md).

## Laws and the library

A law is a function that says whether a concrete case obeys it. Its docstring is
required, and says what the law claims and when it applies:

```python
gases = use("gases")


@theorem
def squeezing_a_gas():
    return gases.boyle(quantity("1 atm"), quantity("2 L"), quantity("2 atm"), quantity("1 L"))
```

If the range of a law can be computed, state it too. It takes the same case as the law, and
its docstring names the range. Using the law outside it is an error, not `False`:

```python
def slow(energy, mass, speed):
    """The speed is below a tenth of the speed of light."""
    return speed * 10 < quantity("299792458 m/s")


@law(when=slow)
def newton_kinetic(energy, mass, speed):
    """The energy of motion is half the mass times the speed squared."""
    return energy == mass * speed**2 / 2
```

A law whose body expresses a comparison can also take an unknown number as an argument.
The call returns the comparison, so `show(a_law(x))` asks the prover to establish it.
A symbolic range must be proved in the caller's context. If the range is only known as an
assumption, state it with `given`. Calling the law supplies the comparison without assuming
that it holds.

`use("gases")` looks for `gases.totum.py` beside your program first, then in every folder of
the library. Names that start with `_` stay private. The
[map of the world](https://github.com/tinyhumansai/totum/blob/main/docs/specs/world.md)
lists every program in the library, what it claims, and where it holds.

## Core, derived, and empirical laws

[ADR 81](../../adr/0081-state-core-laws-and-check-what-follows.md) gives each library law
a standing. A core law states a premise and cites its source. A derived law names the premises
it uses and supplies a proof over its range. An empirical law names the observations it was
fitted to and the conditions of the fit.

For an ideal gas at fixed temperature and amount, each pressure-volume product equals the
same value. A theorem can already derive the equality of those products. Here the names
represent the numerical values in consistent units.

```python totum
p, v = unknown("p", above=0), unknown("v", above=0)
q, w = unknown("q", above=0), unknown("w", above=0)
energy = unknown("energy", above=0)


@theorem
def pressure_times_volume_stays_fixed():
    """The pressure-volume product is the same in both states of this model."""
    with given(
        p * v == energy, q * w == energy, example=[p == 1, v == 2, q == 2, w == 1, energy == 2]
    ):
        return show(p * v == q * w)
```

A pressure curve fitted to measurements would cite its measurements and their conditions.

The declaration and proof-file support for standing is tracked in
[#349](https://github.com/tinyhumansai/totum/issues/349).

## Reductions

Much of science is compression. Nobody follows the light inside a body to learn what it weighs, because
E = m c^2 gives the same answer in one line. A reduction is such a formula, tied to the raw physics that it
replaces:

```python
def let_it_fall(height):
    """Drop a stone and follow it in 1000 small steps until it lands."""
    speed, fallen, time = quantity("0 m/s"), quantity("0 m"), quantity("0 s")
    step = sqrt(height / quantity("9.8 m s^-2")) / 1000
    while fallen < height:
        speed += quantity("9.8 m s^-2") * step
        fallen += speed * step
        time += step
    return time


@reduction(of=let_it_fall, tried=[quantity("1 m"), quantity("80 m")], within=exact("0.001"))
def fall_time(height):
    """Without air, the time to fall grows as the square root of the height."""
    return sqrt(2 * height / quantity("9.8 m s^-2"))
```

- `of` is the raw physics. It takes the same case as the formula and works out the same number.
- `tried` lists cases. Each is worked out both ways when the program is checked, once.
- `within` is the most the two may differ, as a share of the raw answer, and at most `1 / 10`.
- `when` gives the range, as for a law.

If a case is further off than `within`, the program stops with an error. Afterwards `fall_time(height)` uses the
formula alone, and is an error outside its range. `fall_time.gap(height)` compares the two for another case,
even outside the range, and `fall_time.raw(height)` runs the raw physics.

`totum --reductions FILE...` says how far off each formula was, and how much time it saves:

```text
  reduction 'two_body_period': 5 cases tried, off by at most 3.2e-05, about 5,000 times faster
```

`within` is not added to the error of an answer. It was seen in the cases tried and is not a
guarantee for others, so a claim that uses a reduction says that it rests on one.

## Searching

A program can look for laws that nobody told it. `@question` lists the cases that decide, and
`record` keeps each guess with its fate:

```python
tried = record(hydrocarbons, "hydrocarbons.jsonl")
tried.try_claim("hydrogen <= 2 * carbon + 2")
```

A guess is text that compares two sums of products, and can never run code. It is `rejected` with the
case that breaks it, `undecided` if bounds overlap, or `holds` in the cases listed.
Checking such a program writes to its record, unless you use `totum --frozen`.
[Records of a search](../records.md) specifies all of this.

## Worlds

Some questions are about what happens, and not only about what holds. A world has things in it, a
clock, and rules for how fast the things change.

`world()` makes one, `w.add` and `w.let` give it things and rules, and `@rule` writes a rule. The words, the
rules, and how good a world is are in [worlds](../worlds.md).
