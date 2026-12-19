# Partial derivatives need certificate provenance

**Status:** Accepted for the standalone polynomial certificate slice. [ADR 94](0094-replay-partial-derivatives-in-equations.md) adds derivative provenance to theorem proofs.

## Context

`Unknown.change` differentiates an expression along rates. Supplying rate 1 for one unknown and
rate 0 for the others gives the formal partial derivative in that direction. The independent
checker has its own `_change` implementation for replaying rates in motion proofs.

That is not enough to prove a partial differential equation. A program could call
`change(u, [(t, 1), (x, 0)])` and use the returned expression in a claim. The witness stores the
expanded expression in atoms and polynomials. It does not store which original expression was
differentiated or which variable was selected. The independent checker can replay an algebraic
identity between expanded expressions, but cannot establish that they are the derivatives the
program says they are. An arithmetic construction trace alone does not establish derivative
meaning.

The heat kernel also has a domain condition (`t > 0`) and uses exponentials and inverse powers.
Validated enclosures of PDE solutions are a separate problem.

## Decision

The first implemented slice is a standalone `polynomial_partial_derivative` certificate checked by
`check_partial_derivative_certificate`. It records an ordered list of formal variable names, one
selected axis, a source polynomial, and its expected derivative. The checker parses both
polynomials as exact rational coefficient maps, computes the formal derivative with respect to that
axis, and compares the maps exactly. Variable names and order are part of the record, so changing
the selected axis or its ordering changes the checked meaning.

This slice admits only dimensionless rational polynomial equations. It does not add a runtime
`partial(...)` operation, attach a derivative record to theorem witnesses, or compose derivatives
into claims. It has no square roots, division, exponentials, logarithms, waves, or domain conditions.
In particular, it does not prove a heat-kernel or PDE residual, or establish a scale or unit
relationship. Those need expression provenance that remains attached through later arithmetic and
domain facts that the checker can establish.

## Consequences

- Existing exact directional derivatives for motion rules remain unchanged.
- The standalone polynomial checker has mutation tests for source, axis, and expected derivative.
- Any later `partial(...)` operation must add semantic witnesses to the proof format and preserve
  them when derivative values are combined or canceled. It also needs exact domain checking for
  non-polynomial expressions.
- Heat-kernel residuals, dimensional PDE composition, Fourier-mode stability, Turing conditions,
  and validated PDE enclosures remain outside this slice.
