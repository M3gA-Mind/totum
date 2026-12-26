# 143. One event that has to happen, in `goes`

- **Status:** Accepted
- **Date:** 2026-12-27

## Context

`goes` (ADR 111) says what each motion does for the rest of its life. Its motions had no jumps: an event was only in
`lasts` (ADR 117). A text that ties the occurrences of one motion together, as "the closest pair changes finitely
often under the margin rule", needs a motion that keeps a memory (the chosen pair), resets it by a rule that chooses
(ADR 142), and counts the resets, and a way about the whole of such a motion.

## Decided

**The word.** `goes(rates, start, ways, ..., events=[event(steps, first=g >= 0)])`, with one event that has to
happen, which may choose. Each motion jumps at the first moment after the start, and after each event, at which
`g >= 0`, and at no other. The words print ADR 117's event line, `-g > 0` under "at first", and two lines of their own:

```text
at the moment of an event, the values are what the event makes
if events pile up at a moment, or an event is followed at once by another, the motion ends at that moment, and nothing is said of it from that moment on
```

A `goes` without `events` prints as before.

**What such a `goes` is** (`events_in_goes._ask_goes_event`, of a shown one, an open one, and what a question asks):

- one event, with `first`; no premise at every point, no derivative in the start, no number that a motion defines;
- the level, its change and each guard have a value whatever is true, as polynomials of unknowns do, and each
  unknown in them has a rate or is fixed (an open statement has no proof that they have a value, the review's M-4);
- what holds at every moment names nothing that the event steps;
- an assumption says only `always`, and names nothing that the event steps (B-1, below);
- a way says no deadline, first moment, or moments one after another; its `when` names nothing that the event steps.

`either` is refused; `either_fixed`'s sides have the same event (`_moves_alike` holds it); `same_for_all` is not
around such a `goes`; `tells` takes no event.

**The joined of a way** has the event, and `-g > 0` among what is so at the start. It takes three kinds of link:

- **L1**, a `lasts` with this event: its level, put in, is this one; its guards are these, in order; each of its atoms
  put in for a formula that names a stepped atom is put in for exactly that one atom, and stepped in each case as it
  is here; no other atom of it is stepped. It is taken only at the start of the joined.
- **L2**, a link with no event, each of whose atoms, put in, names at any depth no atom that the event steps. Every
  formula that `into` gives is looked at.
- **L3**, an assumed part.

Such a joined is not marked `sure`: the events may pile up before its goal.

## Why it is sound

Take a motion M with the event, from a start that meets `start` and `g < 0`, that meets the assumptions. Its life
ends at T: where a flight ends or is cut, where events pile up, or at an event after which `g` is not left (no first
moment of `g >= 0` after it, though it is not below zero as near as one likes). At an event the values are what it
makes. Each fact that a way's joined takes holds of M:

1. **L1.** Through the link's atoms, M's flights obey the link's rates (checked as for any link); its events come at
   the same moments, as the level is the same; and each makes the same state of what the link carries, as the guards
   and steps are the same and it steps nothing else. So M, seen so, is a motion of the link's kind from a state that
   meets its start and `-g > 0`. Its `throughout` follows from the joined's facts. By ADR 117's induction, with ADR
   142 for the cases, its claims hold at every moment before T, of the state at an event and of the one just before.
2. **L2.** What it carries names nothing that the event steps, so along M it has no jump, and in each flight it obeys
   the link's rates, as the joined shows from facts that hold at every moment. Its rate, put in, is continuous along
   it, so it is differentiable at an event moment too. Before T the events are isolated, so it is one solution of the
   link's rates on [0, T), from a state that meets its start, and it goes on as some motion of the link's kind (no
   uniqueness is needed: the link speaks of each). What the link says of every moment holds before T; a moment that it
   waits for comes before T, or M ends first, which a part that waits is met by.
3. **L3.** An assumed `always A` holds at every moment, of the state then. A names nothing that the event steps, so
   its formula is continuous at each event, and has the same value just before it: A holds there too.

So every fact of `ever` holds at every moment before T, of the state at each event and the one just before it, and
each claim of a way that a proof shows from them holds where the words put it.

**B-1, the break that 3 closes** (the design review's counterexample, now `tests/test_goes_with_events.py`). Rates
`x' = 1, y' = 0, k' = 0` from 0; the event `x -> 0, k -> k + 1` at `x - 1 >= 0`; assumed `1 - x + y^2 - y > 0`. It
holds at every moment of the real motion: x < 1 in flights, and x = 0 at each event. But just before each event x = 1,
and an L1 link whose `throughout` is the assumed claim takes `y^2 - y > 0`, so y > 1, there, and shows `k y - k >= 0`
as the event keeps it. With `y == 0` from an L2 link, the way "k never rises" was shown, and it is false. Before the
refusal the second checker took it; now both refuse it.

**Zeno.** A pile ends M's life at T, and nothing is said from T on. A way "there is K with `K - k >= 0`" is false of
a motion that piles up, as k rises at each of infinitely many events before T, so it is not shown by a pile: an L1
proof would have to keep `K - k >= 0` through `k -> k + 1`. "For each N, at some moment `k > N`" is true of such a
motion, as k does pass every N. An event that does not leave its level ends M's life; no L1 link exists for it, as
each shows that its event leaves its level.

| Attack | What stops it |
| --- | --- |
| a `lasts` without the event that carries k | L2: it carries what jumps |
| a `lasts` with another level, guard, order of guards, or step | L1: put in, they are not these |
| a link whose stepped atom is put in for 2 k | L1: not one stepped atom alone |
| a link that carries a stepped atom without stepping it | L1, or its own check |
| a `lasts` with the event after a link that waits | L1 only at the start |
| a link with a may-event | a link with an event is a `lasts` with this one |
| an assumption of what jumps (B-1) | refused by the reader and the prover |
| an assumption with `once` or `sure`; a way with a deadline or a first moment | refused |
| `throughout` of what jumps; a `when` of what jumps | refused |
| a level with a root in a stated `goes` | refused: no proof that it has a value |
| `either`; `same_for_all` around it; two events; an event without `first` | refused |

## The prover

`goes(..., events=[...])` reads the event (`motions/goes_events.py`) and refuses what the checker refuses, in its own
words. A way's joined (`joins.put_together(..., event=)`) takes a `lasts` with the event only before anything waits,
and a theorem without it only if no formula put in for it names what the event steps.

## Decided against

- **Several events, the first whose level is reached.** A product of levels with guards is one event (ADR 142).
- **Assumptions of what jumps, with only the claims that hold at the limit of a flight taken** (the review's B-1 (b)).
  It is narrower, and no row needs such an assumption.
- **An L1 link from a later moment.** At a reached moment the state may be an event's, where `g == 0`. It needs the
  stepped atoms' values there and its own argument; until then the count of a whole motion is one invariant from the
  start, so "the count stops after some moment" cannot be written yet.

## What is not done

- Ways with deadlines, first moments or chains, and assumptions that wait, with an event.
- An event in `tells`, `either` across jumps, derivatives in the start with an event, `same_for_all` around it.
- A guard or level with roots or divisions.
- With W5-Q3's motions with a past (`before=`, on another branch): the event is "the first moment after the start",
  and a past would need each step undone. When the two meet, `before=` with `events=` is refused.
