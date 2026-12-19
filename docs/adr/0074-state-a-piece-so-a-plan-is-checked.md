# 74. State a piece, so that a plan is checked

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

[ADR 17](0017-let-a-proof-be-unfinished.md) let a proof be unfinished with `sorry(why)`. A `sorry` is `True`, and
says nothing that a proof can use. So nothing checks that the pieces of a plan give its goal: `a() and b()` is the
author's word, and the page on [unfinished proofs](../specs/sorry.md) says so.

Problems of Life lists problems by the words of their statements, and wants to break a hard one into pieces that
others answer. A plan whose pieces are only trusted to give the goal cannot be shown as a step towards it. The
three-body research ends in such a plan: its joins are "joined by reading".

The second checker already lets a proof build on an earlier statement: `using` for claims about numbers, `joined`
for motions, `goes_by` for methods. Each reads the other statement by its number, and asks that what it was given
holds here.

## Decision

**A word `stated(why)`.** Inside `with stated(why):`, `show` and `tells` say their claim and look for no proof. The
claim rests on a gap with `why`, as with `sorry(why)`, so `--sorries` lists it and `--no-sorry` refuses it. Others
build on it as on any theorem.

**It is written down as an open statement.** The statement has `"open"`, the words of the gap, and no proof. Its
words are those of the same claim shown, so it can be stated as a problem by itself.

**The second checker says what rests on what.** It reads an open statement as any other, and checks no proof of it.
Each check reads earlier statements through a list that notes each number read. A statement rests on what each
statement read rests on, and on itself if it is open. A theorem that rests on nothing is in `theorems`, as before.
One that rests on something open is in `resting`, with the words of each open statement. So a program that reads
`theorems` alone stays as safe as it was, even for a file written by hand.

**Only claims about numbers and methods, so far.** Those are what a plan of a question needs: a method that asks a
comparison and goes by a method for each side, and claims about numbers for `using`. The other words refuse to be
stated, with a message.

## What was decided against

- **A list of what each proof cites, written in the file.** The checker would have to check that the list is
  right. Noting what each check reads needs no trust in the writer, and cannot be wrong by leaving one out.
- **Counting each theorem that uses a `sorry` as resting.** The prover's marks are not in the file, and a file
  written by hand would have none.
- **A gap that is a statement inside a proof.** It would need a step of its own in each rule. A stated theorem is a
  statement like any other, which each rule can read already.

## Consequences

- A plan can be checked to give its goal from its pieces, before any is shown. Problems of Life can then accept a
  reduction of a problem only if it is checked so, and list each open statement as a piece, by its words.
- When each piece is shown in its words, the goal holds with nothing open, and the second checker says so for a
  file that has all of them.
- `Checked` has `resting` beside `theorems`. `theorems` no longer lists a theorem that rests on something open; a
  file without open statements is checked as before.
