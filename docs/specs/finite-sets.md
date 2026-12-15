---
description: How least and greatest take the smallest or largest of finitely many written-out numbers, what is known of them, and what is refused.
---

# Least and greatest of finitely many numbers

A set of costs that is written out has a least member. `least` and `greatest` let a proof say that "the
cheapest of these is at most any of them, and is one of them", and `certificates.py` checks it again.

```python totum
a, b, c, d = unknown("a"), unknown("b"), unknown("c"), unknown("d")


@theorem
def the_least_is_below_every_member_and_is_one_of_them():
    """The least of a, b, c is at most each, and equal to one of them."""
    m = least(a, b, c)
    return show(m <= a) and show(m <= b) and show(m <= c) and show((a - m) * (b - m) * (c - m) == 0)


@theorem
def a_floor_under_every_member_is_under_the_least():
    """What is at most each of a, b, c is at most the least of them."""
    with given(d <= a, d <= b, d <= c):
        return show(d <= least(a, b, c))


@theorem
def the_least_and_the_greatest_of_two_add_up_to_the_two():
    """The least and the greatest of a and b add up to a + b."""
    return show(least(a, b) + greatest(a, b) == a + b)
```

## The words

| Write | Meaning |
| --- | --- |
| `least(a, b, c)` or `least([a, b, c])` | a number that is one of the members and is not above any of them |
| `greatest(a, b, c)` | a number that is one of the members and is not below any of them. It is minus the least of their negatives |

The members are polynomials in unknowns, with one unit, and there is at least one. A set with no member has
no least, and `least()` is refused. A member that is a root, a fraction, an integral, or another `least` is
refused. The order of the members does not matter, and a member that is written twice counts once. With one
member, the least is that member.

## What is known of the least

Only this, for the least `m` of `p1`, ..., `pn`:

```text
p1 - m >= 0,   ...,   pn - m >= 0,   and   (p1 - m) * ... * (pn - m) == 0.
```

The product is 0 where `m` is one of the members, so `m` is attained at a member. Every member is not below `m`.
These are the facts that the search is given, and the checker's `least` step adds each of them.

For the other way, a number below every member is below the least, there is one more rule, `lower`. The
goal is `m + rest` with `m` alone in it, and `rest` without `m`. If each `p + rest` is shown to be `>= 0`,
or `> 0`, then so is `m + rest`, as `m` is one of the `p`. This does not need the product, so it is as quick
for ten members as for two. `d <= least(a, b, c)` is the goal `least(a, b, c) - d >= 0`, so `rest` is `-d`.

## Why it is enough

In each state the unknowns have numbers. The members are then finitely many numbers, and there is at least
one. Take `m` to be the least of them. It is one of them, so the product of the gaps is 0. It is not above
any, so each gap is not below 0. So the facts are true in each state. The checker's atom is this function of
the unknowns, and it has a value wherever the unknowns do, as a member is a polynomial in unknowns and has a
value in each state. `_vanishes` takes the atom for a number that nobody has chosen, which is stronger than
what is needed: a formula that is 0 for any number in its place is 0 for the least. [ADR 40](../adr/0040-least-and-greatest-of-finitely-many.md)
has the argument for `lower`.

## What it refuses

- A set with no member, a member with a unit that is not that of the others, or a member that is not a
  polynomial in unknowns.
- A `least` in a claim about motion: `lasts`, `happens`, `settles`, `reaches`, `repeats`, and `joined`. It has
  no rate. The prover refuses to take its change, and the checker refuses a statement of any of those rules
  that has one.
- A `least` put in for another name, or in `for_each_n`, or used by another theorem as an atom.
- A theorem about `sin(least(a, b))` used with other formulas for `a` or `b`. The sine would stay the one that
  was shown, and no longer be of the least of what was put in. The members may stand only for themselves.
- In a file: a `least` of no members, or of a member that is not a polynomial in unknowns. A `least` step for
  an atom that is not one, or for a member that is not there. A `lower` step that has a member without its
  fact, a fact for another formula, a `>` from a fact that is only `>=`, or a rest that is made of the least.

## What it does not do

- **Index ranges `0..n-1` with a symbolic `n`.** A family `c(0), ..., c(n-1)` of unknown length needs numbers
  with an index, and an induction on `n` that adds one member to the least. The language has neither. The
  members here are written out, so `n` is a number that is in the program. [ADR 40](../adr/0040-least-and-greatest-of-finitely-many.md)
  says what a sound version would need.
- **The least of a set that the program does not list.** There is no set type. The least of "all costs that
  meet a condition" is not a word.
- **Search for the product facts at many members.** `lower` shows a number below the least from a fact
  for each member. A claim that needs the product, such as `m + greatest(...) == ...` with many members, may
  not be found. Say it with `using`, or take cases at an `if`.
- **Rates.** There is no `change` of a least. It is not smooth where two members cross.
- Nothing here shows that a program has the members that it should. That the members are those of the three-body
  costs is up to the reader.

The rules are checked by `_read_least`, `Run._least`, and `Run._lower` in
[`certificates.py`](../../src/totum/certificates.py), and [the checker's page](certificates.md) says what the
file holds.
