---
description: Write an if inside a theorem about unknown numbers, and have each way through it proved by itself.
---

# Taking cases

In a proof [for every case](every-case.md), asking whether a comparison of unknowns is true is an error if it is
true in some cases only. In a theorem, an `if` does not stop there. It takes cases.

Some things are so for one reason where `x > 0`, and for another where it is not. Write the `if`:

```python totum
x = unknown("x")


@theorem
def a_size_is_the_number_or_its_opposite():
    """The size of x is x where x is above zero, and -x where it is not."""
    if x > 0:
        return show(abs(x) == x)
    return show(abs(x) == -x)
```

`x > 0` is true in some cases only. So the theorem is run twice: once with `x > 0` given, and once with `x <= 0`
given. Each run is a *path*, named by the sides that it took, and the theorem has to hold on each. Every case is on
one of them. `totum --evidence` lists the paths:

```text
  theorem 'a_size_is_the_number_or_its_opposite': rests on nothing but its own numbers
    path: 'x > 0'
    path: '- x >= 0'
```

- Whatever asks if a comparison is true takes cases, in a theorem or an `assert`: `if`, `and`, `or`, `not`,
  `x if x > 0 else -x`, `max(x, y)`, and `0 < x < 1`. `x == y` has the sides `x == y` and `x != y`.
- What a theorem returns is what it says, and is not split. `return x > 0` is false, as before.
- A side stays given until the run ends, also after a `with given(...):` block in which it was taken. One that
  has a value only by what the block gave, such as `F / m > 1` where `m > 0` is given, ends with the block.
- A path where nothing was shown is marked, as in `path: '- x >= 0', where nothing was shown`. A theorem that
  ends such a path with `return True` says nothing of those cases, as with `given`. So read these lines. If no path
  shows anything, the theorem is refused, as it speaks of unknowns and shows nothing of them.
- For a motion, a side is like what is given. It is about the start, and is not used for what moves. So "if it
  starts upwards, it stays upwards" can be said. A force that changes when a body crosses a line cannot: the
  `if` picks one formula, once, and `lasts` follows the motion that this formula gives.
- So a path on which no motion can start is refused: "no state was found at the start". With `start=[x == 1]`, that
  is the path where `x < 0`. To skip it would let a ball that starts above a floor fall through it, as the path
  above the floor has no push. Leave out the `if`, or end that path with `if x < 0: return True`. Totum looks for a
  start, and may miss one where little is allowed, as with `x**2 > exact("3/2")` for an `x` between -3/2 and 3/2.
  Then name one with `example=[x == exact("5/4")]`, on that path only. `reaches` takes no example.
- A path that ends with `return True` hides such a floor. With `if h <= 0: return True`, "the ball gets to -50" is
  shown for a ball that nothing pushes up, as the formula is that of the path above. The second checker prints the
  rates that were followed, so read those.
- Only a question takes cases: `if`, `and`, `or`, `not`, `while`, `assert`, or `bool(...)`. `(x > 0) is True` and
  `match x > 0:` do not ask, so they pick one formula for every case, and nothing says so. Do not use them.
- An `if` that is answered without taking cases, as `x > 0` is where it is given, is a choice. If it is about
  something that moves, and picks a formula of the motion, the motion is refused, unless it is shown without
  what is given. So is `max(x, -x)` on the path where `x >= 0`, as that side is then given. See
  [what lasts](every-case/lasts.md#what-is-assumed).

One claim on every path. If the paths show the same claim, it is kept with neither side given, by a rule of
its own. Other theorems can then build on it:

```python totum
x, y = unknown("x"), unknown("y")


@theorem
def a_number_is_at_most_its_size():
    """x times the size of y is at most the size of x y."""
    claim = x * abs(y) <= abs(x * y)
    if x >= 0:
        return show(claim)
    return show(claim)


@theorem
def so_is_any_formula():
    """The same for x - 1, by the theorem above with x - 1 for x."""
    lemma = a_number_is_at_most_its_size.where([(x, x - 1)])
    return show((x - 1) * abs(y) <= abs((x - 1) * y), using=[lemma])
```

Write the claim before the `if`. After it, `abs(x)` is written as `x` where `x >= 0` is given, and then the two
paths show two formulas. Two `with given(...):` blocks that are the two sides of one comparison join in the same way.

What is refused, as a theorem that takes cases is run once for each path:

- more than 32 paths. A `while` that turns as often as an unknown says has no end of them, and `repeats` is for that,
- a theorem that prints, or sets a name outside it with `global` or `nonlocal`,
- one that asks something else when it is run again, as it would with `random`,
- an `if` on unknowns in a helper, which can remember its answer, or in a generator that a rule goes through.

A change to something outside the theorem after its first `if`, such as `seen.append(x)`, is refused. What it
put there may rest on the side of the path, which ends with the run, and another claim would take it without the
side ([ADR 69](../adr/0069-choices-stay-in-their-claim.md)):

```text
theorem 'first' changed seen[0], outside it, after it took the side 'x > 0' of an `if` that takes cases. That
rests on what is given in it, or on a side that it took, and another claim has neither. ...
```

A change before the first `if` is not caught unless it changes what is asked. What each path showed is still true
by itself, with its sides given. Only "every case is on a path that holds" then rests on the theorem doing the
same each time.

## What you have to trust

- That the two sides of a comparison are every case, and that a theorem does the same each time it is run.
- That no path is left out is checked again by a function that shares nothing with the one that picks the next
  path.
- A second program checks each claim that was joined from two sides. It is [the small checker](certificates.md),
  with a rule of its own for them. It does not see the paths of a theorem, as those are not a claim about numbers.
- We tried to fool it. Of 860 random theorems with an `if`, 408 were shown. None failed in 49,368 exact runs of
  them as plain Python. Versions that we broke on purpose were caught. The numbers are in
  [the decision](../adr/0027-take-cases-at-an-if.md).
