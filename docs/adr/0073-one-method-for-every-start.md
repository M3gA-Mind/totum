# 73. One method for every start

- **Status:** Accepted. A later change ([ADR 108](0108-whole-numbers-in-motions.md), 2026-12-22): a
  whole number may be an exact number of the start, and a proof may use that it is whole. The first two items of "What is not done", a motion
  that goes on for a time and a step that moves on, are done by [ADR 115](0115-methods-that-follow-the-motion.md).
- **Date:** 2026-12-18

## Context

The three-body question is not "what happens from this start?". It is whether there is *one method* that says how the
three end up, from any exact start, always stops, and is never wrong. The research program on three bodies ends in that
question, and could only write it in prose: its last theorem is a `sorry`. Problems of Life could not list it, as a
theorem that is only a `sorry` states nothing.

What Totum could and could not say was tried before anything was written:

- **"It gets past any size, for good" could be said already.** `joined` with `once=[x > N]` and `always=[x > N]`, for an
  unknown `N` that is any number, says it. A puck that slides shows it, and the second checker accepts it.
- **"It stays within some size" could not.** The size had to be named in the claim. The one number that a statement may say
  there is, is where something [settles](0025-prove-that-something-settles.md).
- **"One method" could not be said at all.** A statement is about every motion from some starts. It had no way to say that
  the answer is found in one way for all of them, nor that finding it ends.

## Decision

**A word `tells`.** It shows that one method, for every exact start, always stops and gives one of some `ending`s, and
that what the ending says is then true. [One method for every start](../specs/methods.md) is its page.

**A method is a tree of exact steps, and not Python.** It asks comparisons (`asks`), changes the numbers that it keeps and
begins again (`goes_on`), goes on as another method does (`goes_by`), and gives an ending (`answers`). It can add, subtract,
multiply, divide, and compare. With fractions that is enough for any computation: two whole numbers and a test for zero
are. So the statement says "a program can tell", and the checker never runs or reads a program.

**The statement does not have the method in it.** The certificate has. The words are the same for every method, so a
question can be stated, and its words fixed, before anyone can answer it. A site that pins a statement needs that.

**The exact numbers of the start are fractions.** Every fixed unknown of the statement is one. A method that compares any two
real numbers is another thing, and asks another question: no computer has all of a real number. The proofs are for all
real numbers, which is more than is needed.

**An ending may say that there is a number, and may say something for each number.** The proof gives the first as a formula of
what the method has by then, so it is there before the second is chosen. The checker takes it as one more fact,
`R == formula`, and needs no new step for it.

**The checker's new rule hands the motion to an old one.** For each answer it makes the statement that a `joined` would show,
with all that was given, kept, and answered on the way as given, and calls `_check_joined`. What is new is only about
numbers: that each formula has a value, that what is kept is kept, that what counts down is not below zero and falls by a
fixed number. Those are proofs of kinds that `repeats` and `happens` have already.

**A proof about the numbers is made without a motion.** In a motion all that is in the rates has a value, and the step
`moving` says so. A method has to stop also for a start at which a rate has none. So there the step gives nothing.

**The start is one state.** `start` has one claim `x == f` for each unknown that moves, with `f` made of the exact numbers. If
it left something open, the method would have to be right for motions that it cannot tell apart. That may be true, but it
reads as if the method had all of the start.

**Nothing is taken for true of the motion.** There is no `throughout`. What has to hold is shown, or an ending says it.

Two things in the prover came with it, and change nothing in the second checker:

- **What a rate divides by is not zero, for who asks.** With `using=[r != 0]`, `lasts` can show that a body never gets to
  the centre of the one that pulls it, as the pull has no value there and the motion ends before. The checker could follow
  that proof already, by `moving` and `nonzero`. It is not done by itself: `x' = -1/x` empties `x` in a finite time, and
  [ADR 24](0078-prove-what-never-runs-out.md) has `lasts` refuse `x > 0` there, so that nobody takes it for good news.
- **The writer asks the motion first** why something in the rates has a value, unless a given claim says just that. It used to
  look for another reason first, and for a distance in a plane that took over 30 seconds.

## What was decided against

- **Running or reading a Python function.** To check that it stops and is right, the checker would need the meaning of Python.
  It would no longer be small, nor stand alone.
- **Saying that for every start there is a proof.** A method could then look through all proofs. That speaks of Totum's own
  proofs inside Totum, and needs a checker that reasons about itself.
- **Saying only that one of the endings happens.** For three bodies that is known (Chazy). It is not the question.
- **Printing the method.** Each answer to one question would then be another statement, and could not be held against the
  words of the question.

## Consequences

- `examples/does_it_come_back.totum.py` shows it for a ball thrown up from a planet, for every start, with the start that
  has just the speed to escape. `examples/do_they_part.totum.py` shows it for two bodies in a plane.
- A question can be split by what a method can ask, with a theorem for each side, and `goes_by` puts them together. The
  checker then says that the sides are all of it. In a plan with `a() and b()` a reader has to see that.
- The three-body question can be written down. Whether it can be answered is open.

## What is not done

- **A method that follows the motion.** For most starts of three bodies nothing is known but to take steps along the motion,
  with a bound on the error, until something shows how it ends. What such a method keeps in mind is about where the
  motion is by then, and `keeps` has only claims about numbers. It would take three things: that a motion does not end
  before a given time, from claims that hold it in a bounded place away from where its rates have no value; a step that
  moves on to that time, and keeps claims about the state; and a number for the moment at which `happens` says that
  something comes true, for `counts_down` to lean on. None of them changes a word of the statement.
- **That no method can tell.** This would need a method as a number, and one that runs all others.
- **Proofs that use that the start is made of fractions.** The checker has [whole numbers](0039-whole-numbers-floors-and-divisors.md),
  and not in a motion.
