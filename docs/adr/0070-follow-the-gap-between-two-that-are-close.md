# 70. Follow the gap between two that are close

- **Status:** Accepted
- **Date:** 2026-12-15

## Context

`reaches` and `arrival` lost two bodies that pass close by each other, long before they were near. In the
three-body problem of Burrau, from 1913, bodies of mass 3, 4, and 5 are let go from the corners of a triangle with
those sides. Two of them pass 0.0097 apart at 1.879. `arrival` stopped at 1.878, with "their tube grew too wide, or
they came close to where something has no value". Neither was so. The tube was 0.0000003 wide, and more digits did
not help: 14, 16, and 20 all stopped at the same moment. There were two causes, and each hid the other.

- **A small gap was measured by the large places around it.** A rate is kept as a polynomial, so `(x - y)**2` is
  x² - 2xy + y². Each term has a bound of its own on what it is off, and those add up. With x and y near 1 and 0.01
  apart, the sum of the bounds is a hundred times what the square itself can be off. So a step was only right if it
  was very short, and steps got shorter until one was 65536 times shorter than the longest, where the search gives up.
  For two bodies at places near 1000 it stopped after 0.002.
- **The box of the errors was laid along the wrong directions.** It is laid along the errors, the longest first. Near
  a close pass most errors point nearly the same way. Little is left of the second longest outside the first, and the
  box was laid along that little. Others then reach much further along it. For three errors of the test, the box was
  1,000,000 wide in a direction where 707 is enough. That was lost at each step.

With only the first mended, the errors grew until the tube really was too wide. With only the second, it stopped at
the same moment as before.

## Decision

- **A certificate of `reaches` may have `gaps`:** sums of unknowns, such as x - y, and the rates and roots written
  with them. The checker works out the tube of each gap from those of its unknowns, where x and y cancel before
  anything is multiplied.
- **The checker puts each gap back, and asks for the very polynomial that it knows.** It does so with all of them
  before the first step. So a gap adds nothing that is taken on trust, and which gaps there are is only a guess.
- **A gap is of unknowns only.** At the start, tubes are shown to be right in an order, each from those before it. A
  root waits for all unknowns in its gaps, also for one that cancels.
- **The search takes a gap if it makes a formula shorter.** `gaps.py` tries two terms that differ in one atom, in
  each formula and in how fast it changes. That finds x - y, a gap to a fixed place such as x - 3, and the one
  between two speeds.
- **Each direction of the box comes from the error that has most left,** outside the directions before it. No error
  then reaches further along a direction than the one it was made from. This is in the search alone.
- **Steps that get too short have a message of their own,** as a wide tube is only one of the reasons.

## Consequences

- Burrau's bodies are followed past the close pass to 2, in 118 steps. With the check that takes 36 s.
- Two bodies let go 1 apart are followed through a pass at 0.0025, and are back when Kepler's formula says.
- There are fewer products, so what worked before is faster. Once round the figure of eight takes 29 s, where it took 111 s.
- A certificate of a motion with no gaps is the same as before. An older checker refuses one with gaps, or rather
  finds its steps too long.
- The rule that gives up at 65536 times shorter is as it was. A pass that is close enough still meets it.
- Goals are not written with gaps. They are looked at once, at the end, where the tubes are narrow.

## Alternatives

- **Only bound how fast a rate changes with each atom.** By the mean value theorem, what a rate is off is at most the
  sum over its atoms of what each is off, times how fast the rate changes with it, and there x and y cancel too. We
  tried it, and with the new directions of the box it gets past the pass as well. But what is left out of each product
  is still as large as the places are, and there are many more products. The search took 135 s for Burrau's bodies,
  where it takes 23 s with gaps, and for two bodies the errors were over ten times wider. The checker would also
  have more to do than to compare two polynomials.
- **Let the program name the gap as an unknown.** That works today, and is what we did to find the cause. But then the
  theorem is about other unknowns than the law it came from, and whoever writes it has to know of this.
- **Let the checker find the gaps by itself.** The search would then be part of what is trusted, and of what anyone
  has to write again who writes a checker.
- **Other unknowns near a collision,** as Levi-Civita took them. Then steps stay long however close the pass is. It
  takes another clock and another pair for each pass, so it is a way to write a program, and no mending of this.
- **Give up later than at 65536.** The steps would get shorter and shorter all the same.
