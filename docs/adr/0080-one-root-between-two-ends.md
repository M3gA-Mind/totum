# 80. Show that a formula has exactly one root between two ends

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

A claim about numbers says what is so for every number that meets what is given. Many laws need more: that a
number with some property exists, and that it is the only one. Euler's three masses on a line are the case
that raised it ([issue 237](https://github.com/tinyhumansai/totum/issues/237)): for any three masses there is one
ratio of gaps at which they keep their shape. A first attempt compared the quintic with one ratio, the equal masses
with ratio 1, and showed nothing about the others. It was refused: a docstring that says "exactly one" has to be a
claim that something checked.

The prover has no word for "there is". `settles` and `hits` give one in a motion, and both wait for time to pass:
`hits` is true if the motion goes on, and does not say that it does. A root of a formula of one unknown is not a
motion, and the question is plainer than that.

## Decision

`root_between(f, by=u, start=a, end=b, rising_by=c, at=r)` is a new rule, `root`. It shows five things, each with
the search that `show` uses, and the checker checks each with a proof of its own:

1. `a <= b`.
2. `f(a) <= 0`.
3. `f(b) >= 0`.
4. `c > 0`.
5. `f - c u` does not fall from `a` to `b`, by the step `increases`, which also gives that `f` and its rate have a
   value at each number from `a` to `b`.

Then for every number that meets `given`, there is one `r` from `a` to `b` with `f(r) == 0`, and no other.

- **Existence is the intermediate value theorem.** `f` has a rate at each point, so it is continuous, and goes from not
  above zero to not below zero.
- **Uniqueness is the mean value theorem.** For `x < y` between the ends `f(y) - f(x) >= c (y - x) > 0`. So `f` is
  never zero twice.
- **The statement is made again by the checker.** The file has the formula, the runner, the root, the ends, and the
  rise. The checker works out the goal (`a <= r`, `r <= b`, `f(r) == 0`) and refuses any other. It also asks that
  the `increases` step is of `f - c u` between those very ends, so that a proof of the same inequality by another way,
  which says nothing of what is between, is not enough.
- **The root is not any number.** `r` has no bound, and nothing else is said of it: not what is given, not the
  ends, not the formula. The rule is not one that another rule builds on, so nothing can use `f(r) == 0` as if it
  held for every `r`. A claim that needs the root takes it as a number of its own.
- **It is true only once checked.** As for `encloses`, `root_between` writes its statement and runs the second
  checker before it returns.

## Why not the other ways

- **A rule for any continuous function.** The checker knows rates only for the atoms of `increases`. The rise is also
  what gives uniqueness. A bare sign change would give existence only, and "there is a root" could then be a
  claim with many.
- **A bisection that finds the root in boxes.** It would show one root for given masses. The law is for every
  three masses, and the ends and the rise are formulas of unknowns, as for `increases`.
- **Letting `hits` do it.** It says that the motion may end first, and a clock that runs at rate 1 cannot be shown
  to go on.

## Consequences

- One more rule has to be trusted, with its part in `certificates/rules_motion.py`: `_check_root`, and a list of the `increases`
  steps of a proof. The new work in the checker is the statement and five proofs.
- Any law whose balance is a root of a formula that rises can say that there is exactly one: an equilibrium of a
  force that falls with the distance, a break-even point, a pH where a charge balance is zero. `collinear_orbits`
  is the first.

## What it does not do

- It says nothing about a root outside the ends, nor which number the root is. To place it, give narrower ends.
- It does not ask that what is given can be met. A claim with a `given` that no numbers meet is about nothing, as
  for every claim about numbers.
- It needs a formula that rises. A formula with a root where it turns is refused, as `f - c u` falls there.
