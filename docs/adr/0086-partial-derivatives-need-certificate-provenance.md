# Partial derivatives need certificate provenance

**Status:** Proposed

## Context

`Unknown.change` differentiates an expression along rates. Supplying rate 1 for one unknown and
rate 0 for the others gives the formal partial derivative in that direction. The independent
checker has its own `_change` implementation for replaying rates in motion proofs.

That is not yet enough to prove a partial differential equation. A program could call
`change(u, [(t, 1), (x, 0)])` and use the returned expression in a claim. The witness stores the
expanded expression in atoms and polynomials. It does not store which original expression was
differentiated, which variable was selected, or the rate assignment. The independent checker can
replay an algebraic identity between expanded expressions, but cannot establish that they are the
derivatives the program says they are. An arithmetic construction trace can record how a value was assembled. Replaying arithmetic
alone does not establish this derivative meaning. A wrong derivative
expansion could therefore be substituted before the certificate is checked.

The heat kernel also has a domain condition (`t > 0`) and uses exponentials and inverse powers. The
existing derivative machinery can form these derivatives, but a theorem needs the checker to
replay their construction, including its domain. A finite set of sample points or an unchecked
symbolic residual is not an adequate certificate. Validated enclosures of PDE solutions are a
separate problem and are not covered here.

## Decision

Keep the runtime unchanged until the certificate carries and replays derivative provenance. The
first admitted operation will be `partial(expression, by=variable)`, for a closed expression
formed from exact rational constants, ordinary unknowns, addition, multiplication, division,
positive square roots, exponentials, logarithms, sines, and cosines. It will differentiate with
respect to one ordinary unknown while holding every other unknown fixed. It will not differentiate
floors, whole-number operations, minima, integrals, or expressions selected by a conditional.

The operation is defined only on the expression's differentiability domain: every denominator is
nonzero, each differentiated square root has a positive argument, and every logarithm's argument
is positive. The program must state domain assumptions such as `t > 0`; the checker must establish
that the derivative identity holds wherever those assumptions hold. A PDE residual is an ordinary
exact equality over that domain. This operation will not claim that an approximate or numerical
PDE solution is enclosed, nor that a differential equation has a particular solution.

Each use will add a derivative witness containing the source expression, the independent variable,
and the exact result expression, all written in the certificate's atom format. The standard-library
checker will:

1. parse and validate that the variable is an ordinary unknown and every referenced atom is
   earlier in the certificate;
2. recompute the partial derivative from the source using its own exact rules (the same elementary
   chain rules as `_change`, implemented in the checker, not imported from the prover);
3. compare the recomputed formula with the recorded result by exact algebra, under the source's
   explicit domain conditions; and
4. check the PDE residual by the existing claim rules only after all its derivative witnesses have
   passed.

Nested derivatives are separate witnesses checked in dependency order. The witness must remain
attached to the claim when arithmetic combines or cancels a derivative result. A construction
trace alone is not an acceptable replacement for these semantic witnesses.

## Consequences

- Existing exact directional derivatives for motion rules remain unchanged.
- No `partial` operation or PDE claim is implemented by this decision record.
- A future implementation may reuse the rules in `_change`, but it must implement independent
  checker rules and tampering tests for the source, variable, result, and domain.
- The heat-kernel residual is a suitable first acceptance example only after its derivative
  witnesses pass the replay above and the checker verifies `t > 0`.
- Fourier-mode stability, Turing conditions, and validated PDE enclosures are outside this first
  slice.
