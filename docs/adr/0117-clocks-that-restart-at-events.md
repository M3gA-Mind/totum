# 117. Clocks that restart at events

- **Status:** Accepted
- **Date:** 2026-12-22

## Context

`lasts` takes `events`, each made by `event(steps, when)`. Such an event may happen at any moment at which its `when`
is true, and need not happen then. So a theorem is shown for every mix of flights and events. For a clock `c` with
the rate 1 and an event `c -> 0` at `x == 0`, `c` is then the time since some moment at which `x` was 0, as the reset
may have been left out at the last one. Nothing true only of "the time since the last crossing" can be shown. And
the claims of `lasts` are true at every moment, so "for the first second after each bounce: X" could not be said.

## Decided

- `event(steps, first=g >= 0)` makes an event that has to happen: at the first moment after the start at which
  `g >= 0`, and again at the first moment after each event, and at no other moment. `first` takes one comparison with
  `>=` or `<=`. `g` is below zero at the start, which is assumed, as the claims are. Such an event is the only one of
  its `lasts`, and takes no `when`.
- The checker asks, beside what it asks of any event:
  1. `g` holds still, and a proof from `given` and `throughout` alone shows that `g` and its change have a value at
     every moment. If each of their atoms has a value whatever is true, as a plain unknown does, it has no steps.
  2. Each unknown in `g` and in its change has a rate or is fixed.
  3. `when` is `g == 0` and `change(g) >= 0`, made by the checker, and nothing more. The file has to say the same,
     and the proofs take the checker's claims for true, not the file's: a term that is zero only where a root has a
     value, such as `sqrt(n - 2)^2 - (n - 2)`, would give that root a value, and so `n >= 2`, unprinted.
  4. Of what the event makes of the state, `g < 0`; or `g <= 0` and its change is below zero. Each is shown from all
     the claims, `throughout`, and that `when`.
  Then each proof about a flight may take `g <= 0` for true, as it takes `throughout`. It is not printed among what
  holds "at every moment", as it is not assumed.
- `lasts(..., so=[...], when=[...])` says what is in `so` only at the moments at which all of `when` is true, and
  shows it from that too. It is not used to show that an event keeps a claim.
- `joined` refuses a `lasts` with an event that has to happen, as it follows the motion without it. Of a `lasts` with
  `when` it takes only `always` and `never_falls`.
- The words: a line "at the first moment after the start at which g >= 0, and at the first after each event, an event
  happens, and at no other: ...", a line "if events pile up at a moment, nothing is said from that moment on", `g < 0`
  under "at first", and "so, from then on, at each moment at which W: ..." for `so` with `when`. A statement without
  `first` or `when` prints as before (ADR 71).

## Why it is sound

Take a motion of the kind that the words describe, with the events at t_1, t_2, ... Show by induction that just after
the event at t_k all of `start` is true, and `g < 0`, or `g == 0` with a change below zero (at t_0, the start,
`g < 0`).

By 1 and 2, `g` has a value at every moment of the flight from t_k, is continuous, and has its change as its
derivative. So it is below zero for a while after t_k, and the moments after t_k at which `g >= 0` form a closed set
that begins no sooner than some t_k + d with d > 0. If there are any, the first is t_{k+1}, at which `g == 0`, with
`g < 0` between. So `g <= 0` at every moment of [t_k, t_{k+1}], and this piece of the flight is a motion on which
`throughout` and `g <= 0` hold at every moment. The argument of `lasts` (ADR 66) holds for it with `g <= 0` as one
more claim of `throughout`, so `start` is true at every moment of it, t_{k+1} too. There `g` was below zero just
before, so its derivative is not below zero: what 3 takes for true is true. The event keeps `start`, and by 4 the next
flight starts as this one did.

So the claims hold at every moment before the events pile up, if they do, and nothing is said from such a moment on.
The claims of `so` with `when` are shown at one moment from what is true at every moment and from `when`.

A level that comes to zero with no change and is left so (a swing at rest at the bottom whose sign is turned round)
fails 4. A level that jumps or has no value fails 1. An input that may be any number at each moment, in the change of
`g`, fails 2. A stronger `when` fails 3. Each has a test in `tests/test_events_that_happen.py`, on a file that the
prover wrote and that was changed by hand.

## Decided against

- Making every event happen where its `when` is true. That changes what every existing theorem with events says.
- Two events that have to happen, or one beside one that may happen. Which comes first, and whether the other takes
  `g` above zero with no crossing, would need more checks.
- `first` with `==`. It does not say from which side the level comes. A sign that the event turns round does.
- A start at a crossing, with `g == 0`. Start just after it.
- Saying how often the events come, or that they come at all. A `hits` from one event to the next says that.

## With the other features

Merged into the branch that has whole numbers in motions (ADR 108), fields (ADR 112), and numbers the same for all
(ADR 110):

- In the second checker the level is `Statement.must`, as `Statement.first` is the comparison of `joined` with
  `first` (ADR 109). The file still says `first`.
- A whole number in the level, in what the event makes, or in a `when` of `so` is fixed (`_check_event`,
  `_check_fixed`, and `_check_lasts` for `when`, which it reads after the statement). A field in the
  level is refused, as one in `when` is: it would need an argument that the level has no jump.
- Around `same_for_all`, a `when` of `so`, and the level, name something that moves, as `throughout` must, by the
  prover and the second checker. What they say prints inside, after the numbers.
