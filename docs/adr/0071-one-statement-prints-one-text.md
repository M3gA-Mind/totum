# 71. One statement prints one text

- **Status:** Accepted
- **Date:** 2026-12-15

## Context

[The second checker](../specs/certificates.md) prints what each theorem says. A site that poses problems compares that
text with the one it has for the problem, letter by letter, and takes an answer only if they are the same. We proved
one claim in several ways, and the texts differed. So a right answer could be refused. There were three causes:

- **The proof was written before the statement.** Each unknown got its number when something first named it, and the
  terms of a formula are printed by number. A proof of `z >= 2` from `x * y == 1`, `y > 0`, and `z == x + y` came to
  `y` first and printed `y * x - 1 == 0`. A proof through a helper theorem printed `x * y - 1 == 0`. Of two unknowns
  with one name, the one that the proof came to second was called `s #2`.
- **A bound was printed only if the proof used it.** For `a`, `t`, and `c` made with `above=0`, one proof of
  `2 a c < a^2 + c^2` printed `a > 0` among what is given, and another did not.
- **A root is kept as it was first written.** After a theorem about `sqrt(y**2 + x**2)`, a later one about
  `sqrt(x**2 + y**2)` printed the first. So did `exp`, `log`, and one over something.

No claim was wrong, and each text was true. It was caught late as our tests looked at one proof of each statement.

## Decision

**What is said is written before why it is so.** `Book.number` gives atoms to the rates, what is given, and the
claims, and then writes the proofs. An atom that only a proof needs comes after them.

**The new names in a formula are numbered by what they are.** Unknowns come first, in the order in which the program
made them. Then come roots, powers of e, and the rest, sorted by kind and by what they are made of, and not by when
they were made. `_Table._place` says where each goes.

**Every bound is printed.** `unknown("m", above=0)` takes `m > 0` for true, as `given` would, so the words say so
wherever `m` is in what is said. A theorem that this prints says no more than was checked, as it takes more for true.
The exception is an unknown that moves: its bound is about the start, no proof may use it, and it stays out.

## What was decided against

- **Sorting by name in the checker.** That would give one text to any file, also from another prover. But names do not
  tell two unknowns of one name apart, and the numbers `#2` are in the file. The checker is also what is trusted, and
  it stays smaller without it. The site that poses problems does sort so for new problems, as it cannot change the
  files. It takes one claim for each problem, and no bounds and no logs.
- **Telling people to end with a helper theorem,** as in `show(claim, using=[helper])`. The order then followed what
  the helper was given, so it changed the text as often as it mended it. What a helper was given is also shown again
  by a search, which can fail for a long equation.
- **Printing only the bounds that were used.** That says the most that was shown. But it makes the statement depend on
  the proof, and the program did take the bound for true.
- **One text for all statements that mean the same.** `a > c` and `2 * a > 2 * c` would need a normal form for claims,
  and for what is given there is none.

## Consequences

- The words of many theorems change, in the order of their terms, and some have more in `given`. Nothing that was
  shown changes, and no proof in `src/lib` or `examples` is refused. A text that was kept from an older version has to
  be made again.
- The format is still 1. A file from before is checked as it was, and prints its terms in its own order.
- `tests/test_one_text.py` proves claims in several ways each, and asks for one text.
- Tests that change a file find an atom by its name, and not by a number.
