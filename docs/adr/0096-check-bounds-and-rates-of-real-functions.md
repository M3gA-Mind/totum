# 96. Check bounds and rates of real functions

- **Status:** Accepted
- **Date:** 2026-12-19

## Decision

Keep a bounded numeric evaluation and an exact symbolic formula for real functions.
For tangent and the hyperbolic functions, use the existing sine, cosine and
exponential operations. Represent arctangent, the unnormalized error function,
Gamma and the first derivative of Gamma as atoms defined by integrals.
The proof checker derives rates itself and verifies the positive argument wherever
Gamma or its derivative is used. Gamma sign rules use its strict convexity and
the equality of its values at 1 and 2.

Keep the exact log as a log atom. The prover proposes rational endpoints, and
the checker recomputes an enclosing interval from a separate series evaluation
before accepting either endpoint. A product of numeric pi with a symbolic formula
uses the exact angle atom. Numeric arithmetic continues to use bounded pi.

Using rounded values as symbolic coefficients would lose identities such as
`exp(exact_log(2)) == 2`. Accepting a rounded endpoint sent by the prover would
also let a malformed proof claim arbitrary digits. Recomputing the enclosure
keeps the independent checker small. New atom kinds and proof steps extend the
existing certificate format. The existing forms retain their meaning.

See [real functions with bounds](../specs/language/functions.md),
[the log of a number](../specs/exp-log/exact-log.md), and
[the proof file format](../specs/certificates/format.md).
