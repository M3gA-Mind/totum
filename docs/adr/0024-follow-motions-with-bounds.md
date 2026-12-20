# 24. Follow motions with bounds that a small program checks

- **Status:** Accepted
- **Date:** 2026-12-11

## Context

Work on three bodies needs facts such as "every motion from this small box comes back through this plane, into that
box". No formula gives them. One program of that research followed its orbit with bounds, in several hundred lines written
for that orbit. Why its steps were right stood in docstrings. No certificate covered it, and nothing else could
use it.

## Decision

- `reaches` follows any motion whose rates are made of sums, products, divisions, and roots. `arrival` says what it
  could show.
- `certificates/` has a rule for it, with its own whole-number arithmetic. `reaches` always asks that rule, and not
  only with `--proofs`. What finds the steps decides nothing.
- Numbers are polynomials in time and in the place within the starting box, with a tube around them. Errors
  have a box that turns with the motion, after Lohner.
- The moment at which a goal is met may depend on the start. So what comes back to a plane is as narrow as it is, and
  not as wide as the time that the box takes to pass.

## Consequences

- The checker grows by about 300 lines. It still searches for nothing, and imports only the standard library.
- There is one arithmetic with bounds and not two, as the search uses that of the checker to guess widths. A mistake in
  it would not be caught by the other. So the tests hold it against exact products, and known orbits, and we held
  6,077 changed statements that it accepted against a simulation.
- Files get large: 1.5 MB for two theorems.

## What we decided against

- **A box around each number, without polynomials.** It is much shorter. But a turning box then grows with each turn,
  and an orbit was lost after a third of its way.
- **Floating point that rounds up and down.** It is many times faster. Python has no way to ask for it, and the
  checker would have to trust the machine for it.
- **Checking with the bounds of the search, and the certificate only when asked.** Then a mistake in the search
  would make false theorems for all who do not ask.
