# 41. Prove that something first hits zero, and by when

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

[ADR 20](0020-prove-that-something-happens.md) brought `happens`: a count that falls at a fixed rate gets
to zero, so a goal comes true in the end. Three problems still wait on more than that. The research on three
bodies has returns, collisions, and escapes. Each needs three things that `happens` does not give:

- the state at the moment of the hit. `happens` has a goal such as `g >= 0`, and says nothing of how far
  above zero `g` is. A goal that is a bound is not an equality.
- when it is. `happens` says the goal comes true, and the time `counts_down / by` is only in its
  docstring. No theorem carries it, so a later step cannot use it.
- that the first hit can be told apart from a later one, so that an event can be tied to it.

The language spec said: "Nothing shows that an event happens, or when." That is the gap. A full answer, with
a rule that says that an event fires at its hit, is large. This ADR makes the first sound piece of it.

## Decision

`hits(level, rates, rising_by=c, clock=t, deadline=T, throughout=[...])` is a new rule, `hits`.

- **It shows a first hit.** For every state with `level < 0`, `c > 0`, and `level` rises at least at the
  rate `c`. Without taking `level < 0`, `level` has a value. Then, if the motion goes on, there is a first
  moment at which `level` is not below zero, and `level == 0` there. The first moment exists, as
  `level` has risen by `c` for each unit of time that went by. The value is zero, as `level` has no
  jump, and was below zero just before.
- **It can say when.** With a clock whose rate is exactly 1 and a fixed deadline, the start has
  `level + c (deadline - clock) >= 0`, and the goal also has `deadline - clock >= 0`. Both are about the
  same moment. This is the time `-level / c` of `happens`, but as a claim that `joined` can carry.
- **The value is shown without `level < 0`.** The proof that `level` has a value cannot take it that
  `level < 0`. Otherwise a level such as `-1 + x * (1 / x)`, which is written down where `x != 0`, could
  look as if it had a value at the hit, where `x` may be zero. The prover checks this for the claim
  `level * level >= 0`, with `given` and `throughout` only, and the checker lets that proof take nothing else.
- **The statement is made again by the checker.** The file has `counts` for the level and the rise, and
  `clocked` for the clock and the deadline. The checker works out `start` and `goal` from them, and
  refuses any other.
- **It uses the old parts.** The three proofs are the proofs of `happens`, and the work of `joined` is the
  same: `start` is what a theorem needs at the moment where it begins, `goal` is what it says at a later
  moment, and the motion may end first.

## Consequences

- One more rule has to be trusted, with its part in `certificates.py`. It is small, and the new work in the
  checker is the statement and three proofs.
- `joined` takes it with no change. A theorem that shows the deadline, such as one that gives `a >= c`
  from a `lasts`, can be put before it, and what is true at the hit follows after.
- `happens` stays as it was. Where only a bound is wanted, `happens` is enough.

## What it does not do, and what that would take

- **Say that an event fires at the hit.** `lasts` takes an event with a `when` that it assumes, and not
  shows. A rule that takes a `hits` theorem and an `event` with `when=[level == 0]`, and shows that the
  event is the next thing that happens, needs a way to say "the first moment at which `when` is true" in a
  statement. `joined` only has "some later moment" and "from then on". It also needs a state after the
  jump to be the start of the next flight, with claims that are about what the event made.
- **Collisions, bounces, and escapes** are those events, plus a proof that nothing else comes first. So they
  are still given.
- **A return map.** A hit after a hit, from the state that the first made, needs a claim about every
  unknown at the hit, and not about one formula. `joined` carries claims, and the first hit gives one:
  `level == 0`. The return map needs the others too, and the language has no way to say a state.
- **A tangent hit.** If the rise is zero at the hit, as for a ball that just touches the floor, `c` is
  not above zero, and nothing is shown. That needs a bound of another kind.
- **A hit from above, or of a level that jumps.** Above is `-level`. A jump needs the event.

## What we decided against

- **Make `happens` take an equality as its goal.** `happens` has one goal, which may be met just after
  the time. A goal of `level == 0` with a count of `-level` would be false for a bound that jumps over zero
  at an event. The new rule asks for what it needs, which is no jump.
- **Say the time as a number.** As in ADR 20, it is `-level / c` and the reader can write it down. A
  theorem gives back only whether a claim holds. The clock and the deadline do the same job without a
  value that has no meaning before the hit.
- **A level with no value check.** The proof of the first hit goes through a limit of `level`. If `level`
  has no value at the limit, the proof is wrong, and the earlier drafts of other rules of this kind
  were caught on that kind of mistake. So it is checked, and without `level < 0`.
- **A search for the level and the rate.** A wrong guess is refused, so it can be added later.
