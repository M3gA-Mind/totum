# 23. Join motion with events

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

[ADR 18](0018-prove-every-case-in-python.md) brought `lasts`, for motion without a jump. [ADR 19](0019-prove-any-number-of-steps.md)
brought `repeats`, for steps. A ball that bounces is both: it flies, and then its speed turns round at once. So
do two bodies that collide. Until now each half was a theorem of its own, and the reader joined them by hand.
`lasts` said so: "It says nothing after a collision."

Joining them by hand is where a proof can go wrong without any check. Is the claim that the flight keeps the same
claim that the bounce keeps? Does the bounce start from a state that the flight can reach?

## Decision

- `event(steps, when=[...])` makes a sudden change: what it makes of the unknowns, all at once, and what is true
  just before it. It is only a description, and assumes nothing by itself.
- `lasts` takes `events=[...]`. For each event it shows that every claim of `always` and `never_falls`, if true
  just before the event with all of `throughout` and of `when`, is true of the state just after it.
- With what `lasts` showed before, that the claims hold through a flight, this covers any number of events. The
  proof is by induction over the flights, and is written in the docstring of `lasts`.
- **Whether and when an event happens is not part of the claim.** The claims hold for every mix of flights and
  events. What forces a flight to end, such as a floor, is a claim in `throughout`, which is assumed at every
  moment of every flight.
- An event is refused if no state is found in which it can happen, and if none is found from which it leads to a
  state where all of `throughout` is true. Without this, an event that can never happen would keep any claim.
- What is assumed about the state after an event is not used to show what the event keeps. Using it would not
  make a false theorem, as a run that leaves `throughout` is not one that the claim is about. But a proof that
  needs it rests on where a jump is assumed to land, and that is more often a mistake than a fact of nature.
- An unknown that an event changes has to have a rate. Then nothing that is given about it is used.
- `lasts` takes `so=[...]` as well: claims that follow from the others at every moment. A height that the energy
  bounds is true at every moment, but it falls, and it is not true with room to spare. So it fits neither
  `always` nor `never_falls`, and without `so` it took a second theorem and a reader to join them.

This is the usual way to state such a system. A *hybrid automaton* has flows inside a region, and jumps with a
guard (T. A. Henzinger, "The theory of hybrid automata", Proc. 11th IEEE Symposium on Logic in Computer Science,
1996). The rule that a claim which every flow and every jump keeps holds in every run is the invariant rule for
loops of differential dynamic logic (A. Platzer, "Logical Foundations of Cyber-Physical Systems", Springer, 2018,
chapters 7 and 10). There the region of a flow is assumed in the same way as `throughout` is here.

## Consequences

- The second checker, `certificates.py` ([ADR 22](0022-write-proofs-down.md)), checks events and `so` too. A
  statement of `lasts` lists its events, each with what it makes of the unknowns, its `when`, and one proof for each
  claim of `start`. The checker puts the event into each claim, as it puts a step into a claim of `repeats`, and
  asks for a proof of that from all that holds at each moment and from `when`. Claims of `so` come after those of
  `start` in `always`, each with a proof from them, and none of them is used to show what lasts.

- One more rule has to be trusted, and it is the first that joins two others. It was tried against random
  motions with random events, and five versions that were broken on purpose were caught.
  [The spec](../specs/every-case-trust.md#what-you-have-to-trust) has the numbers.
- A ball that bounces is one theorem, in [`bouncing_ball.totum.py`](../../examples/bouncing_ball.totum.py).
- The claims hold at every moment that is reached after some number of events. If events pile up before a
  moment, as the bounces of a ball that comes to rest do, nothing is said about that moment or after it.
- Three bodies that may collide need a rule for what a collision does, given as an event. This does not find
  one, and for bodies that are points the force has no bound as they meet.

## What we decided against

- **Events that have to happen.** Then `x >= 0` could be shown for a ball, and not assumed. But the proof has to
  find the first moment at which the event is due, and to say what happens if it is due again at once, as for a
  ball at rest on the floor. Both are hard to get right, and a claim that lasts does not need either.
- **A word of its own for motion with events.** It would repeat all of `lasts`. One more argument leaves every
  program that has no events as it was.
- **Numbers that are new at each event,** as `repeats` has with `new`. A floor that gives back another share of
  the speed at each bounce would need them. They can come later, with the same care as there.
- **Joining `happens` too.** That a ball comes down again needs a count that goes on through events. Nothing
  has needed it yet.
- **A check of the start.** `repeats` shows its claims at a start that is given. `lasts` leaves the start to the
  reader, and lists what has to be true there. This change keeps that.
