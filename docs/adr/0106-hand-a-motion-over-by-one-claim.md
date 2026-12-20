# 106. Hand a motion over to another one by single claims

**Status:** Implemented as `handed_over`.

A law that changes where a quantity crosses a mark is two sets of rates. `reaches` follows one. A program could
follow each with its own `reaches`, and read the box where the first ends from the same table row as the box where the
second starts. Then nothing said that the two boxes were one, and the evidence did not say that the second rests on the
first.

## Decided

- `handed_over(first, second)` is a statement of its own with no rates, which names the two statements and
  where their unknowns go. It is not `joined`, whose rates are one set that each theorem has to match.
- The checker asks that each claim the second starts from, and is given, follows from **one** fact at the hand-over: a
  claim of the first's goal, or of what the first is given or starts at about what does not move in it. It follows if
  it is a positive multiple of the fact and a number more (`C = mu F + kappa`). Nothing is searched for or combined.

## Decided against

- Proving the second's start from all that is known, with the proof steps of `joined`. That reads the whole prover into
  a rule whose job is to compare boxes, and it is not needed: a program states the goal of the first as the second
  wants its start, and the check is a few lines of exact arithmetic.
- Letting a hand-over be the first of another. Its `start` is about the moment before its own first stage, so what it
  says of what does not move would not hold after its second. A chain of three is `handed_over(a, handed_over(b, c))`.
- Saying that the hand-over is at the first moment that the goal is met. `reaches` does not say that, so this cannot.
