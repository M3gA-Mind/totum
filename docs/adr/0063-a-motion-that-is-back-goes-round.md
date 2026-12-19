# 63. A motion that is back where it began goes round

- **Status:** Accepted
- **Date:** 2026-12-15

## Context

Totum could not say that a motion comes back again and again. [`reaches`](0024-follow-motions-with-bounds.md)
follows every motion of a box to a goal, and its page said of that: "That it then does so again and again needs a
rule that Totum does not have yet." [ADR 30](0030-bound-how-fast-motions-drift-apart.md) and
[ADR 41](0041-first-hits.md) each left a return map out for the same reason.

Following for longer does not close this. Each turn costs digits, a box of starts is drawn out along the orbit, as
wider swings take another time, and no number of turns is all of them. On a spring that pulls with the cube of how
far it is drawn out, a box of starts 0.01 wide was lost after 9.2 units of time, which is less than two turns.

Two things were found before anything was written:

- **That a motion is back exactly, once, could be shown already.** `reaches` brings the spring to rest again on the
  side it began on. `lasts` shows that it keeps `v^2 + x^4`. `joined` puts the two together, and its `once` shows
  `x == x0` at that moment, as `x^4` is `x0^4` and both are above zero. Nobody had written that down. It takes 2
  seconds, and the second checker accepts it.
- **What was missing is one step:** that a motion which is back where it began does the same again. That is not a
  matter of following or of search. It is a theorem about differential equations.

## Decision

**A word `comes_back(theorem, rates, clock=t)`.** It takes one theorem, which says that at a later moment each
unknown is exactly what it was at the start, and shows that the motion then goes round for ever: from that moment
on, each unknown is what it was one turn before, and then nothing ends the motion.

**It rests on one start having one motion.** From the later moment on, the motion obeys the same rates and begins at
the same place. The rates do not have the time in them. Where they are polynomials, two motions from one start
are the same for as long as both go on (Picard and Lindelof). So what follows is what followed before. This is the
one thing that the rule trusts beside the theorem that it builds on. [`encloses`](0043-enclose-a-motion-in-boxes.md)
trusts the same theorem, for the same kind of rates.

**The second checker has a rule for it, `_check_comes_back`, and the rule reads no proof.** It asks that the
statement is about the same motion as the one that it builds on, name by name, that it takes all for true that
that one does, and that it says no more of the later moment. Then it asks three things of the statement itself:

- Everything in it is made of plain unknowns. So the rates are polynomials.
- Each unknown in it has a rate or never changes. An unknown that is only in the rates may be another number at
  each moment, as a push from outside is. With one of those, the same place at a later time is another start.
- One unknown is a clock. It changes at the rate 1, is in no other rate, is 0 at the start, and is above 0 at the
  later moment. Without it the later moment may be the start: "there is a later moment, or the same" is what a
  statement about a motion says. Nothing that is taken as true at every moment is about a clock, as that would
  not be true of a motion that goes on for ever.
- Every other unknown that changes begins at a formula of what is fixed, by a claim with `==`, and the later moment
  has that claim again.

**The theorem is taken as it is.** No formulas are put in for its unknowns, and its unknowns are found by name. That
keeps the rule to a comparison, with no proofs of its own.

**Nothing new for finding that a motion is back.** That stays with `reaches`, `lasts`, and `joined`, where the
search and its certificates are.

## Consequences

- `examples/a_spring_goes_round.totum.py` shows that a stiff spring goes round for ever, for each start from 1 to
  1.01, in 2 seconds. Each turn takes between 5.19 and 5.25 units of time.
- A long time is no longer the way to "for ever" for such a motion. One turn is followed, and with few digits, as
  `reaches` only has to say on which side of the middle the spring is at rest.
- It needs enough kept numbers: one for a motion of two unknowns, and `n - 1` for one of `n`. With fewer, nothing
  shows that the motion is back exactly.
- The checker grows by about 110 lines. It still searches for nothing, and imports only the standard library.

## What it does not do

- **A motion that is only near its start again.** That is what `reaches` gives where nothing is kept. To get a
  closed path from it takes the slopes of the return and a test such as Krawczyk's.
  [ADR 99](0099-certify-planar-periodic-orbits.md) adds this for planar polynomial rates.
- **Rates with a root or a division,** as a planet has. One start has one motion there too, where the rates have a
  value, but the rule would have to be told that they have one all the way round. It is refused, and says why.
- **Predators and their prey.** Their rates are polynomials, and what they keep has logs in it. Then `joined` has to
  show that the kept number rises along the line. The prover did not find that: it gave up after 61 seconds, and
  with the tangents of the two logs as four claims in `using`, it had found nothing after 7 minutes.
- **That the motion goes on until it is back.** `joined` lists that as taken for true, for all that it waits for,
  though `reaches` shows it. The new theorem passes the line on as it is.
- **Building on it.** `joined` and `show` refuse such a theorem. Where the motion is at a moment far off is the
  next step: it is where it was a whole number of turns before, and the language has no way to say that yet.

## What we decided against

- **Following for many turns.** It shows a number of turns, and not all of them, and loses a box of starts in two.
- **A rule that finds the return itself.** It would be `reaches` and `joined` over again inside the checker.
- **`reaches` with a goal inside its own start, again and again.** That is true where motions are pulled
  together. A spring and a planet keep their area in the plane of place and speed, so no box of theirs is taken
  into itself, and the error of each step makes it wider.
- **A clock that the word makes for you.** The theorem that it builds on has to name the clock, to start it at 0
  and to show that time has passed. So the program has it anyway.
- **To take a later moment as later, without a clock.** The statement that `joined` writes does not say so, and a
  goal that is true at the start would then make any motion go round.
