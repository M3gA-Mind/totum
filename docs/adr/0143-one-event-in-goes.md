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

Such a joined is not marked `sure`: the events may pile up before its goal. No input reaches this line today, as a
joined is marked sure only when each link that waits carries every unknown that moves, and a link that carries what
the event steps is a `lasts` with the event, which never waits; it is kept as a guard for a later reader of `sure`.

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
3. **L3.** An assumed `always A` holds at every moment, of the state then. A names nothing that the event steps, and
   an unstepped atom keeps its value at an event, so every atom that A names has the same value in the state just
   before an event as in the state that it makes. So A has the same value there, whatever kind of formula it is, and
   holds there too.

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

Each attack has a test on a file that the prover wrote, with the prover's own refusal taken away where it would not
write it (G: `tests/test_goes_with_events.py`, F: `tests/test_events_forged.py`):

| Attack | What stops it | Test |
| --- | --- | --- |
| a `lasts` without the event that carries k | L2: it carries what jumps | G `..._a_link_without_the_event_that_carries_what_jumps_is_refused` |
| a `lasts` with another level | L1: put in, it is not this one | G `test_a_link_with_another_event_is_refused` |
| a `lasts` with other guards, or guards in another order | L1: the guards are compared in order | F `test_b4_a_link_with_other_guards_is_refused` |
| a `lasts` that does not step what jumps as here | L1: each case's steps | F `test_b5_...` |
| a `lasts` that steps what does not jump here | L1: nothing else is stepped | F `test_b6_...` |
| a link whose stepped atom is put in for k + y | L1: not one stepped atom alone | F `test_a_link_whose_stepped_unknown_is_put_in_for_a_formula_is_refused` |
| a `lasts` with the event after a link that waits | L1 only at the start | G `test_a_link_with_the_event_is_taken_only_at_the_start` |
| an assumption of what jumps (B-1) | refused by the reader and the prover | G `..._is_refused_by_the_second_checker` |
| an assumption with `once` | refused | F `test_b15_an_assumption_that_waits_is_refused` |
| a way with a first moment | refused | G `test_a_way_that_waits_for_its_first_moment_is_refused` |
| `throughout` of what jumps | refused | G `test_what_holds_at_every_moment_names_nothing_that_jumps` |
| a `when` of a way of what jumps | refused | F `test_b10_...` |
| a level with no value whatever is true | refused: no proof that it has one | F `test_b11_...` |
| `either` with an event | refused | F `test_b12_...` |
| sides of `either_fixed` without the event | `_moves_alike` holds the event | F `test_b13_...` |
| `same_for_all` around it | refused | G `test_numbers_the_same_for_all_are_not_around_a_goes_with_an_event` |
| two events; an event without `first` | refused | G `test_a_goes_has_one_event_and_it_has_to_happen` |
| a way's joined marked `sure` | never so with an event | F `test_b8_the_joined_of_a_way_with_an_event_is_not_sure` |

## The prover

`goes(..., events=[...])` reads the event (`motions/goes_events.py`) and refuses what the checker refuses, in its own
words: a premise at every point, a number that a motion defines, derivatives in the start, what is said of what jumps,
and `same_for_all` around it (`language/theorems.py`). A way's joined (`joins._ask_event_link`) takes a `lasts` with
the event only before anything waits, and with the level, the guards in order and each case's steps of what jumps as
here, and nothing else stepped; and a theorem without an event only if no formula put in for it names what the event
steps. A side of `either_fixed` has the same event (`goes._side`). Each of these was once written by the prover, which
said ok, and refused only by the second checker (the code review's BL-1): each now has a test of the prover's words.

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
- With ADR 141's motions with a past (`before=`): the event is "the first moment after the start", and a past would
  need each step undone. Both checkers refuse `before=` with `events=`: "a motion with a past has no event, so far".
