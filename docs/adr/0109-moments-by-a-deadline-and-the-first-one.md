# 109. Moments by a deadline, and the first one

- **Status:** Accepted
- **Date:** 2026-12-22

## Context

`joined` says what is so at a moment that it waits for: "at the start or later, unless the motion ends first"
([ADR 68](0068-the-checker-prints-only-what-it-checked.md)). Two kinds of moment had no words.

- **A moment by a deadline.** "At some moment up to T, the ball is at the floor." A `hits` with a clock and a
  deadline ([ADR 41](0041-first-hits.md)) shows more than its words say: the level rises by at least `rising_by`
  for each unit of time, so if the motion is still going on at the deadline, the hit has come by then. A `joined`
  on it said only "unless the motion ends first". That is true of a motion that misses the window and is cut much
  later: it "ends first", as no such moment ever comes. Writing `t <= T` in `once` does not help, for the same
  reason.
- **The first moment of something.** "When the pendulum first gets to the bottom, it is this fast." After a
  `hits`, `joined` can speak of the moment at which a level that rises at a known rate comes to zero. For a
  formula whose rate is not known, or that may go out and come back, there was no word.

## Decision

**`by=(t, T)`** is a word of `joined`. `t` is a clock, an unknown whose rate is exactly 1, and `T` is made of what
does not change. Each theorem that waits is a `hits` with a clock and a deadline, or a `joined` with `by`. Put in
here, its clock is `t` itself, not `t + 1` nor another unknown of rate 1, and its deadline is made of what does not
change. A proof from what is given alone shows that its deadline is not after `T`. The goal gets `T - t >= 0` as
its last claim. `throughout` is taken, and each link's `throughout` has to follow from it, as `joined` always
asks. The words are:

```text
so, if the motion is still going on at the moment t is T, then at a moment, at the start or later: ...
```

`by` is refused with no theorem that waits, and with one that waits for a moment with no deadline: `happens`,
`settles`, `reaches`, `encloses`, `comes_back`, a `hits` without a clock, a `joined` without `by`, and every other.

**`first=g >= 0`**, or `first=g == 0`, is a word of `joined`, with `once`. `>` and `!=` are refused. The checks:

- **The sign at the start.** `-g >= 0` at the start, from `given`, `throughout`, and `start` alone, and from no
  theorem. With `==`, only this sign is taken.
- **From the start.** No theorem waits, before or after. The first moment is the first from the start.
- **What holds up to it.** A `lasts`, or a `joined` that waits for nothing, whose `throughout` is exactly
  `g <= 0`, written `-g >= 0`, is taken without that being shown. The checker makes that claim from `first`.
- **No jump.** `g` has a value at every moment, from `given` and `throughout` alone, as for the level of `hits`.
  And no integral in it whose value is not known moves, as `lasts` asks of its claims.
- **What is so then.** The claims of `once` are shown from what is true at every moment, from `g == 0`, and from
  what is given. What is so at the start alone is not taken, as the moment may be a later one. `always` is refused.

The words say that the moment may not come:

```text
so, if at some moment, at the start or later, g >= 0, then at the first such moment: ...
```

Nothing builds on such a theorem: `joined` and `comes_back` refuse it as a link, in the prover and in the checker.
`by` and `first` together are refused.

In the file, a "joined" has `by` as `[clock, deadline]` and `first` as `[kind, g]`. A link that waits in a join by a
deadline has `deadline`, the proof that its deadline is not after that of the join. A link that holds up to the first
moment has `first: true`, and no proof of its `throughout`. A "joined" with `first` has two more proofs at the end of
`proofs`: the sign at the start, and that `g` has a value. `_check_hits` keeps the clock and the deadline of a hit in
`Statement.by`. A statement without these is written and read as before.

## Why it cannot let a false claim be checked

**`by`.** Take a motion that is still going on at the moment `t` is `T`, cut where a claim of `throughout` first
fails. Each link that waits begins at a moment of it, and what the link takes for true at every moment follows from
what this one does, so the link is about this motion for as long as it goes on. Its deadline `D` is on the same
clock, and `T - D >= 0`. For a `hits`, its start gives `level + rise (D - t) >= 0` with `level < 0` and `rise > 0`,
so `D` is still to come when it begins. The motion goes on at the moment `t` is `D`, as that is not after `T`. So the
level has come to zero by then. For a `joined` with `by`, its first link that waits gives the same, and what it says
holds. So each moment comes, and is not after `T` on the clock. At the last one, all of `once` is shown, and the
moment may be the one at which `t` is `T`. Nothing asks that each unknown goes on as long as a link's: a link speaks
of every motion that obeys its rates and meets what it takes for true at every moment, and this one does, for as
long as it goes on. So `_carried` is not asked. It would refuse every rate that is not a polynomial, such as 1/r^3.
That the motion is still going on at the deadline is a condition, so "unless it ends before t is T" would be wrong:
`w' = w^2` from `w = 1/T` exists only for `t < T`, and is never going on at `T`.

**`first`.** At the start `g <= 0`. Take the motion, cut where a claim of `throughout` first fails. If `g >= 0` at
some moment of it, let t\* be the first. There is one, as `g` has a value at every moment and no jump, so the moments
at which it is not below zero are closed. Before t\*, `g < 0`, and at t\*, `g = 0`, as `g` has no jump and was below
zero just before, or as t\* is the start and the sign holds there. No link waits, so each begins at the start. One
whose `throughout` is `g <= 0` is about the motion up to t\*, which meets it, so its claims hold at t\*. Each other
link takes for true at every moment only what is so up to t\* as well. So what is in `ever` is so at t\*, and with
`g == 0` the claims of `once` follow.

The review that this design went through found each of these breaks, and each is a refusal in
`tests/test_moments.py`, by the prover and by the second checker: a first moment that starts with `g > 0` (a link
that lists `-g >= 0` from its `throughout` would give anything at the start), a `>`, a link that waits before or
after the first moment, a join inside that waits, `by` on a `happens`, a link deadline later than `T`, a link clock of
`t + 1`, a link whose `throughout` does not follow, a `g` with an open integral that moves, and `by` with nothing
that waits. A hit exactly at the deadline is taken: the moment `t = T` counts.

## What was decided against

- **Words without "if" for `first` where a link shows that the moment comes.** A link that shows it, such as a
  `hits`, waits, and a link that waits moves the moment that is the first. That needs a statement whose start is the
  state there. It can be added.
- **`>` in `first`.** From `g < 0`, the moments at which `g > 0` may have no first one: they come ever closer to one
  at which `g == 0`.
- **The sign at the start from what links say.** A link that holds up to the first moment may list `-g >= 0` itself,
  from its `throughout`, and then anything would follow at the start.
- **Asking `_carried` for `by`.** See above. The claim is about a motion that is still going on at `T`.
- **A link clock of `t + c`, or another unknown of rate 1.** Its deadline would be on another clock, ahead or
  behind, so "not after `T`" would compare two times that are not the same.

## What is not done

- `by` and `first` in what `goes` assumes (`assuming`): `_assume` would need an argument of its own for a moment
  that it waits for by a deadline, or for the first one. Nor does a way with `by` or `first` wait for a part of an
  assumption with `once`: that moment comes only unless the motion ends first, by no deadline, and the first moment
  of something may come before it. A part with only `always` is so at every moment, and may be taken. They are in the endings of `tells` and the ways of `goes`
  (added later): `says(once=[...], by=(t, T))` and `says(once=[...], first=g >= 0)`. The statement-level parts of
  the checks are asked when the statement is read (`_ask_its_moment`), the rest of the `joined` that shows the part,
  and `_ending_key` holds both, so a method or a side that goes by another is matched with them. The words of the
  part are those of the `joined`.
- The first moment after a moment that was waited for, and the words without "if".
- An answer of a method from later (`later=True`, ADR 115) with a part with `first`: it would show the first moment
  after the method's own one, and one may have come before it. A `before` proof of `-g > 0` from `so_far` could
  show that it did not.
- A theorem about numbers at the first moment. In a `joined` with `first`, one is used at every moment or at the
  start. Claims in `using` help instead.
- The least value of a formula over a window, as a number.
- A deadline for `happens`, `settles`, `reaches`, `encloses`, and `comes_back`. An `encloses` has a time, but the
  clock at its start is not a number, so its end is not one either.

## Consequences

- `joined` has two more parts in the checker, in `_check_joined`, and `in_words` two more lines. No statement that
  was checked before reads or prints otherwise, as the fields are written only where they are used.
- The prover's `put_together`, which `tells` shares, has `by` and `first` with defaults that change nothing there.
- A claim at the moment of a hit can now be said with the window it is in, and a claim at a moment that a formula
  defines can be said at all, each with words that say when the moment may not come.
