# 42. Write vectors and small matrices out as scalar formulas

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

The three-body work has to talk about the 3D tide, the 6 by 6 Jacobian, and vector tides. Each is a claim
about vectors or matrices, and 26 files in that work go through the components by hand. That is slow and
easy to get wrong, and a slip in one component changes the claim without anyone seeing it.

The language has no vector, no matrix, and no dot, cross, or determinant.

Two ways to add them were weighed.

**A vector atom and vector steps in the certificate.** The prover would reason about `u . v` as one
object, and the checker would learn dot products, cross products, and determinants. Every new object in
the checker is new code that must be right, and two earlier drafts of other rules in this repository
accepted false claims that only an independent review found. A vector rule would have to say what a
claim is about vectors of every size, and what a norm is, which needs roots.

**Write every operation out as scalars.** A vector is a tuple of formulas. `dot` is a sum of products.
`cross` is three differences of products. `det` is a cofactor sum. The claim that comes out is an ordinary
claim in unknowns.

## Decision

The second. `src/totum/algebra/vectors.py` adds `Vector` and `Matrix`, with `vector`, `matrix`, `dot`, `cross`,
`norm_squared`, `det`, `transpose`, and the operators `+`, `-`, `*` by a number, `/` by a number, `==`,
and `@`. The size is fixed when the object is made. Each operation checks sizes and units, and refuses what
does not fit.

- `cross` takes size 3 only.
- `det` takes square matrices up to 6 by 6. A cofactor sum has n! terms.
- Real entries may be exact numbers, quantities, or formulas in unknowns. Vectors also accept exact
  algebraic entries from `turn`, and their `dot` conjugates the left entry. An algebraic vector contains
  only algebraic values and rational numbers; matrices and `cross` remain real. A float, a truth value,
  or a vector entry is refused.
- `==` on vectors is every entry equal, stopping at the first that is not equal in any case. A vector has
  no order. A claim of order is written on `norm_squared` or `dot`.
- Division of whole numbers in an entry is an exact fraction.
- There is no `norm`. A length is `sqrt(norm_squared(u))`, which uses the root that the prover already
  knows.

`certificates.py` is not changed. The prover is not changed. No checker is made laxer. No test was
changed.

## Why it is sound

A vector claim is a scalar claim, by how the file works: nothing in a proof mentions a vector. The
prover proves the scalar claim and the witness writes it. The checker, which reads no vector, checks it.
A proof cannot be accepted for a vector claim unless the scalar claim that it compiles to is shown.

What can go wrong is the compilation itself: a `cross` with a wrong sign, or a `det` with a missed term,
would make a program say something other than what it means. The checker cannot see that, because it only
sees the scalar claim. That is a join by reading, and it is written at the top of `vectors.py` and in the
spec. The tests narrow it:

- `dot`, `cross`, `det`, `@`, and `transpose` are compared on random exact numbers with separate code.
  The determinant is compared with a sum over permutations for every size from 1 to 6, and for nine
  unknowns, which is the whole 3 by 3 polynomial.
- The hand of `cross` is fixed on the unit vectors.
- Identities that a wrong operator would break are proved for every vector: Lagrange's identity,
  `u . (u x v) = 0`, the triple product in three forms and as a determinant, `u x (v x w)`, the
  parallelogram law, `det(m @ n) = det(m) det(n)`, and `det(m^T) = det(m)`.
- Claims that are false are refused: Cauchy-Schwarz backwards, the triangle inequality backwards or
  with a slack taken off, `cross(u, v) == cross(v, u)`, a swapped determinant, and `det(m + m) == 2 det(m)`.
- A certificate for Cauchy-Schwarz, with its claim changed by a constant, is refused by the other
  checker. So is one for a false claim: none is written.
- Sizes, shapes, floats, units, and the vector-times-vector `*` are refused.

## Consequences

- Cauchy-Schwarz and the triangle inequality, for sizes 2 to 4, and Lagrange's identity, for size 3, were
  found by the existing search with no hint. Cauchy-Schwarz and Lagrange's identity are sums of squares.
  The triangle inequality uses the root that the search already has. Each of the three is certified for
  the other checker for size 3, in the tests.
- A leaf can write `dot(r, v)` for the three terms it wrote by hand. It is a change of how a program
  is written, and not of what is proved.
- The size of a vector is a number in the program, so there is no claim for every size `n`. That would
  need an induction over the size and a vector atom in the checker. It is not done here, and a design for
  it is not made.
- `det` past size 6 is refused rather than slow. A claim that needs the determinant of a larger matrix
  has to be broken up by hand.
- The names `dot`, `cross`, `Matrix`, and `det` now come with `from totum import *`. A library file
  that defines its own keeps its own, since its definition comes after the import.

## What was decided against

- A checker atom for a dot product. It would be new code in `certificates.py` for no claim that scalar
  formulas cannot make.
- A `norm` that is a root. It would hide where a square root is taken, and a root carries a bound that
  a reader should see.
- A float matrix, or a numeric `det`. A float run is a guess, not a proof.
- A vector order such as `u <= v`. It does not say one thing.
- Complex matrices and a complex `cross`. The Hermitian dot is the ordinary complex operation needed for lengths;
  a real-space cross product remains limited to real vectors.

## Review round: complex entries

A breaker showed that the old bilinear `dot(u, u)` let `norm_squared(vector(turn(1/4), 0))` be negative:
the scalar product `i * i` is -1. `Algebraic` already has exact conjugation and multiplication, so `dot`
now uses `conjugate(u[i]) * v[i]` for algebraic vector entries. Then `norm_squared(u)` is a sum of exact
algebraic probabilities. Algebraic vectors are kept dimensionless and exact: they may contain rational
numbers, but not `Quantity` or `Unknown` entries, which would need a different complex value type or
approximation bounds. Matrices and `cross` remain real.

## Review found, and what was done

A second breaker got round that fence. `Quantity(turn(1/4))` is a `Quantity` whose exact value is the
complex number `i`, since the constructor took any value. So `vector(Quantity(turn(1/4)), 0)` passed the
entry check, `norm_squared(u).value < 0` was shown, and `det` of a matrix with two such entries gave
`det(u).value == -1`. The `.value` accessor returned that raw exact value, with no type on it.

- The root is in `units.py`. A `Quantity` now holds only an int or a Fraction, and refuses anything
  else, so `.value` is always a real rational and a quantity can no longer carry a complex amplitude.
- `vectors.py` checks again that a quantity entry holds a rational, at construction and in each
  operation (`dot`, `cross`, `det`, `transpose`, `+`, `-`, scaling, `@`). So a vector or matrix made
  round its constructor is refused when it is used.
- The prover and the checker are unchanged. Nothing was cut from the feature. Each exploit is now a
  refusal test in `tests/test_vectors.py`, and each was seen to fail before the fix.
