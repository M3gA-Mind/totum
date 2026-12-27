# 144. Questions about a motion with an event

- **Status:** Accepted
- **Date:** 2026-12-27

## Context

A question about a motion (ADR 132) asks one `goes`. With ADR 143 that `goes` may have an event. Its side no needs a
motion that exists for long enough, which `lasts_for` shows; for a motion with jumps it also has to show that the
events do not pile up before its time, or the motion ends there.

## Decided

**What is asked** may have an event, read as ADR 143 reads a `goes`, also its level, change and guards as polynomials
of unknowns, as there is no proof in a question.

**Side yes.** An earlier `goes` with the same event: `events` and `must` are among the fields compared
(`motion_questions._COMPARED`), by the level, each case's steps and the guards (`rules_methods._events_key`).

**Side no.** F is a `goes` with the asked event (ADR 143), so it is checked as one. H is a `lasts_for` with it:

```python
lasts_for(
    h, rates, clock=c, box=[(x, 0, 1), (k, 0, h)], at_end=[c >= h], never_falls=[...], events=[tick]
)
```

- Its `lasts` has the event, with its proofs, checked by ADR 117 and ADR 142.
- It has a counter: an unknown with the rate 0 that each case of the event makes one more. The box bounds it, as it
  bounds every unknown that moves but the clock.
- Its event is the asked one, and the point meets `-g > 0`, worked out exactly.
- It prints, beside ADR 117's line, "events pile up at no moment before c is h: k becomes k + 1 at each event, and is
  not above a number until then".

**A `lasts_for` with an event carries it**: its statement has `events` and `must`, as read from its file, so every
reader sees that it follows a motion with jumps. The readers of a `lasts_for` are three:

| Reader | With an event |
| --- | --- |
| `motion_questions._check_lasting` (H) | takes it, as above |
| `rules_methods._step`, the `arrives` step of a method | refuses it: a method follows the motion without jumps |
| `follows._check_definition`'s `goes`, the time that a definition's motion goes on | refuses it, as a definition's motion has none |

## Why it cannot let a false claim be checked

**Yes.** As in ADR 132: the side is a `goes` that says all that is asked, event and all, checked by ADR 143's rule.

**No.** Let M0 be a motion with the event from the point. By H's `lasts` (ADR 117's induction, with the cases of
ADR 142), its claims, the faces of the box among them, hold before the end T of M0's life. Each event makes the counter
one more, and it stays at most the box's top before T, so while the clock is at most h there are at most top minus
bottom events: they do not pile up then. Each flight stays in the box, closed and bounded, where the rates are smooth,
so by the continuation theorem it does not end there; each event leaves its level (ADR 117 rule 4). So T is past the
moment at which the clock is h, and with a time for ever (`_for_ever`), past every h. F speaks of every motion with the
event from the point, M0 among them, with the fresh clock that the event does not step. So M0 meets E: each assumption,
and for each way a part that fails it, as ADR 132 argues. What is asked is false at M0, and no side yes can be checked.

How a writer shows the counter's top: a `lasts` claim `G c - g - gamma n >= 0`, with G a bound on the change of the
level in the box, and gamma > 0 how far below zero each event leaves it. In a flight its change is `G - g' >= 0`; at an
event `g` goes from 0 to at most `-gamma` and n rises by 1. So `n <= (G h + Gamma) / gamma`, with `-Gamma` the least
of g in the box. No dwell time is argued by the checker.

**Zeno.** A motion whose events pile up has no side no, as H shows that there is none; and "the count is bounded" is
false of it (ADR 143), so it has no side yes either. That is ADR 132's kind of one-sidedness.

| Attack | What stops it |
| --- | --- |
| a side yes with another event | the event is compared |
| F with another event | compared, as F is the motion from the point |
| H without the event, or another | compared with what is asked |
| H with no counter, or one counted in one case alone | refused: nothing bounds how many events come |
| H whose event steps its clock | refused: a clock that jumps may never be h |
| H with two events | refused, in words |
| a point on the level, where `g == 0` | `-g > 0` at the point, exactly |
| a method that arrives by a `lasts_for` with an event | refused by `arrives` |
| a definition whose time is a `lasts_for` with an event | refused |

The tests are in `tests/test_questions_with_events.py`.

## Which other sides answer with an event

E's forms `moment`, `never`, `again` and `then_never` are parts that a way of F may say. `first` and the forms after
moments one after another need a first moment or a chain in F's way, which ADR 143 refuses: such a question is posed,
and has no side no yet. `never_when` needs a `when` of what has no jump.

The counter's rate is 0. That is more than the argument needs: any rate that the box keeps bounded would do, as the
count then changes by a bounded amount between events. Rate 0 is what a count is, and it is the simpler check.

The readers that refuse a `lasts_for` with an event do so as soon as they read it, before they compare its motion
with theirs, so that the refusal names the reason.

## Decided against

- **A dwell-time check in the checker** (a bound on |g'| and a depth below the level). A counter is shorter, and its
  bound is a claim of the `lasts` that the writer proves.
- **A counter made by the checker.** It would not be printed. The asked motion has its own.

## What is not done

- A question whose motion has no counter has no side no: the writer adds one to what is asked.
- A side yes for "the count stops after some moment" from a reached moment (ADR 143, decided against).
