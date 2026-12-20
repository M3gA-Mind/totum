# 106. Start a motion at a singular point from a series

- **Status:** Accepted
- **Date:** 2026-12-20

## Context

A star is followed outwards from its centre, where the Tolman-Oppenheimer-Volkoff rates have `r` in a
denominator and the mass is 0 over 0. `reaches` and `encloses` cannot start there. A program began at a small
radius from a truncated series at the centre and took the error bound of the series from a paper proof, as a
`given` that `--evidence` listed. So each theorem about a star rested on that.

## Decision

- **A rule `emerges`, in `certificates.py`, and a word of that name.** The statement has the rates, a clock, a
  series for each other unknown that moves, an order `j` and a box for what is left, and the time `until`.
- **A contraction on what is left.** Each unknown is its series `M` plus `c^j u`. The checker puts that into the
  rates, less the rate of `M`, as polynomials over one denominator, takes out the lowest power of the clock, and
  bounds the rest with intervals taken about the middle of each box. The map `T` that integrates it keeps the
  boxes and shrinks distances, so by Banach there is one fixed point. It is the motion that is regular at the point.
- **The end is the narrower image.** The claims at `until` use the image of the box at that moment, which is
  narrower than the box.
- **Orders and boxes are guessed by the search** in `centres.py`, from the series, and checked again.

Decided against:

- **Checking the series by the prover with `show`**, as the program did. That shows algebra of a bound from a paper,
  and the argument that the bound is right stays on paper.
- **A rule for one equation of state.** It needs only rates with a denominator that is 0 where the clock is 0.
- **A fixed shape such as `x y' = A y + x f`.** The orders of the remainders are found from the series instead, so
  Lane-Emden, Bessel, and the star need no rewriting into it.

## Consequences

A series has to be given, and has to be long enough: too short is refused, with the reason. The rule is one more
statement in the second checker, which does not trust the search.
