# 63. A limit on steps that a program can raise

- **Status:** Accepted
- **Date:** 2026-12-15

## Context

`reaches` and `arrival` follow a motion in steps ([ADR 24](0024-follow-motions-with-bounds.md)). The loop that
takes them had two ways to stop that were tied to the wrong thing.

- **It stopped after 2000 steps, whatever was asked.** The number was fixed in the code. A spring that pulls
  with the cube of how far it is drawn out, started at 1, takes 2309 steps to a time of 400. It was refused
  after 346.4, with "lost track of the motions: their tube grew too wide, or they came close to where something
  has no value. Begin in a smaller box, or ask for more digits or bends." Neither was so: the tube was 0.000003
  wide. And the advice made it worse. With `digits=24` a step is shorter, so it stopped after 294.9.
- **A step had to be longer than `within` / 65536.** That is how steps that get shorter without an end are
  noticed, as before a collision. But `within` is how long to look, and not how fast the motion is. A goal one
  unit of time away was refused at once with `within=10**6`, with the same message, and passed with `within=2`.
  The spring above was refused at its first step with `within=8001`. The last step also fell under this rule.
  It is cut to end with `within`, so it can be as short as you like, and a motion that only missed its goal was
  then called lost.

## Decision

- **`steps=10000` is an option of `reaches` and `arrival`: the most steps to take.** It can be from 1 to
  100000. The step that meets the goal counts as one of them.
- **Running out of steps has a message of its own.** It says how far the motions were followed, that nothing
  went wrong with them, and how many steps all of `within` takes with steps as long as those so far, as in
  "ask for more with `steps=2400`". If that is above 100000, it says to lower `within`.
- **A step is too short if it is 65536 times shorter than the longest one before it.** That is told from the
  motion alone. So a longer `within` never refuses a step that a shorter one takes.
- **A step that ends with `within` is not judged that way,** as only the time that was left made it short.

Nothing changes in `certificates.py`. It reads the steps as it did, however many there are.

## Consequences

- The spring is followed to 400 by default, in 6 s. It is then lost after 530 to 680, where its tube does grow
  too wide, and the old message is the right one there. With `digits=24` it is followed to 2000, in 13584 steps.
- A program that was refused after 2000 steps now runs on to 10000 before it is refused. For a plain spring
  whose goal is never met, that is 39 s in place of 7 s.
- A long proof is a large file, as each step is in the certificate: 3.3 kB a step with 12 digits and three
  numbers that change, and 5.6 kB with 24 digits. The second checker took 96787 steps in 3 s. See
  [the limits](../specs/orbits.md#limits) for what was measured.
- With the limit out of the way, the next one showed. The box of the errors was made a thousandth wider at each
  step, so errors grew with the number of steps alone: 12 digits lasted for some tens of thousands of steps and no
  more. That was a matter of how exact the search is, and not of when it stops, so it was not changed here. It is
  changed since. The box is now as much wider as what is rounded asks for, which is a unit or two, and `_turn` in
  `orbits.py` says why. So the numbers in the first point are from before: the spring is now followed to 1000 by
  default, and lost after 1150 to 1230. See [the limits](../specs/orbits.md#limits) for those of today.
- `steps` means another thing for `encloses`: how many steps to use *at least*, as its steps are all of one
  length, and more of them make its boxes narrower. Here a step is as long as `digits` allows. Both pages say so.
- A motion with a close pass that needs steps 65536 times shorter than its longest is still refused. Before, it
  was refused when they were 65536 times shorter than `within`, which is never less strict.

## Alternatives

- **Work out the limit from `within` and the length of a step.** There is nothing to work it out from. How many
  steps a motion takes is `within` over the length of a usual step, and that length is only known once the steps
  are taken. A limit such as "64 times what the first step would need" is the rule for a step that is too short
  again, under another name, and it would refuse a motion that is fast for a short while.
- **No limit on the number, as `within` already bounds the time.** The loop does end without one: each step is
  at least 1 / 65536 of the longest before it. But the work is then set by a number that is easy to write too
  large. With `within=10**6`, a plain spring would take over a million steps, each of which is kept until the
  last, and would run for about an hour before it said that the goal was not met.
- **Keep 2000 as what `steps` is unless asked.** Then nothing would run longer than before. But 2000 steps are
  under 400 units of time for a spring, which 12 digits follow well, so the limit would be met in ordinary use.
  It is there for a motion with no end in sight, and should lie above what the default digits can follow.
- **Another word than `steps`,** as it does not mean what it means for `encloses`. Both count steps of one
  motion, and a program reads the same. Two words for that would be harder to remember than one difference.
