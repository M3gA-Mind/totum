---
description: Show a claim for any number of steps by induction with repeats, also when it rests on other inductions.
---

# Any number of steps

This page is part of [proofs for every case](../every-case.md). Read it when you want to show that something holds after one step, two steps, or any number of steps, by
induction.

A sum can have any number of terms. `repeats` says what one more step does, and what stays true:

```python totum
total, bound = unknown("total"), unknown("bound")
term, size = unknown("term"), unknown("size")


@theorem
def a_sum_is_at_most_the_sum_of_the_sizes():
    """The size of a sum is at most the sum of the sizes of its terms."""
    # Each step adds one term to the total, and its size to the bound.
    return repeats(
        [(total, total + term), (bound, bound + size)],
        start=[(total, 0), (bound, 0)],
        keeps=[total <= bound, -total <= bound],
        new=[term, size],
        each=[term <= size, -term <= size],
    )
```

It shows each claim in `keeps` at the start. Then it takes all of them as given, for numbers that nobody has
chosen, and shows each for what one step makes of those numbers. So they hold after one step, after two, and so
on. This is proof by induction. All the steps in the list happen at once.

## What the words mean

- `new` names what is another number at each step, such as the next term. Anything else is the same all along.
- `each` holds what is true of those at every step. It is assumed, and not shown. It may speak of what
  changes too, so take care that it is not what you set out to show.
- What is given about a number that changes or is new is not used, and neither is what a changing one is `above`.
  Both have to hold for the numbers of `start`, though: `with given(x >= 1):` around a start at `(x, 0)` is
  refused, as the theorem would be about no start at all.
- A start or a step that may have no value is refused, such as a step to `1 / x` where `keeps` does not say that
  `x` is not 0.
- A true claim is refused if one step alone does not keep it. Then `keeps` has to say more. To show that
  `(x.y)^2` is at most `|x|^2 |y|^2`, it has to say too that both of those are at least 0.

## One induction that rests on others

A claim that one step alone does not keep may follow from invariants that were shown before, over the same steps.
Put those theorems in `using`. A ball dropped from `top` rises after each bounce to a share `r` of the height
before. Its way, down and up, is never more than `top (1 + r) / (1 - r)`, after any number of bounces:

```python totum
top, r = unknown("top", "m", above=0), unknown("r")
h, way = unknown("h", "m"), unknown("way", "m")

# Each bounce rises to a share r of the height before, and adds the way
# up and down again.
bounce = [(h, r * h), (way, way + 2 * h)]

# Dropped from top, it has fallen top, and rises first to r top.
dropped = [(h, r * top), (way, top)]


@theorem
def the_next_rise_is_never_below_the_floor():
    """No rise goes below the floor."""
    with given(r >= 0, r < 1):
        return repeats(bounce, start=dropped, keeps=[h >= 0])


@theorem
def the_way_and_what_is_left_add_up_to_the_sum():
    """(1 - r) way + 2 h stays top (1 + r), after any number of bounces."""
    with given(r >= 0, r < 1):
        return repeats(bounce, start=dropped, keeps=[(1 - r) * way + 2 * h == top * (1 + r)])


@theorem
def the_way_never_goes_past_the_sum():
    """The way is at most top (1 + r) / (1 - r), from the two above."""
    with given(r >= 0, r < 1):
        return repeats(
            bounce,
            start=dropped,
            keeps=[(1 - r) * way <= top * (1 + r)],
            using=[
                the_next_rise_is_never_below_the_floor,
                the_way_and_what_is_left_add_up_to_the_sum,
            ],
        )
```

Without `using`, the last is refused: `way <= sum` alone does not say that `h` is not below zero, and a step from
`h = 5`, `way = 1/1000` would break it. [`bounces_add_up.totum.py`](../../../examples/bounces_add_up.totum.py) is this
program. What an earlier induction keeps is given at the start, before each step, and after it.

## What an earlier induction has to be

- Each unknown that changes there has to change here, from the same start by the same step. What is fixed there
  has to be fixed here. Its `new` may be anything here. Each mismatch is refused with the unknown that does not fit.
- What it was given is shown here. At each step, so is all of its `each`, from what is true before the step, and not
  from what it keeps. Otherwise its `each` could rest on what it keeps after that very step.
- Why that is enough: the steps here pass through the states that its steps pass through. What it keeps holds in
  each of them, as its `each` held at every step before, and that was shown at each step from what held then.
- For now it has to be plain: its steps and its claims are polynomials, without roots and without dividing by an
  unknown. This use takes it as it is. The [ADR](../../adr/0028-let-one-induction-rest-on-another.md)
  says why.

In `show` and `joined`, an induction contributes what it proved at step zero. The formulas in
`start` replace the changing unknowns, and `where` can then replace parameters in the result.
Only the original `given` claims need to hold. The `each` claims concern steps that have yet to be taken.
