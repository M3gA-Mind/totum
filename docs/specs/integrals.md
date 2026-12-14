# Definite integrals

`integral(F, rates, by=x, start=a, end=b)` is the integral of how fast the exhibited `F` changes as
`x` runs from `a` to `b`. It is the fundamental theorem of calculus, part 2:

```text
integral from a to b of F'(x) dx = F(b) - F(a).
```

The integral is over the parameter `x` alone. Usually `F` is a polynomial in `x` and in names that
do not change along the integral. Every other name is held fixed. The value is `F(b) - F(a)`.

A separate, narrow wave-aware path also admits polynomials in `t`, `sin(t)`, and `cos(t)`, with
fixed ordinary unknown coefficients. Its complete rate map is exactly `t' = 1`. Its ends are only
zero, one fixed ordinary angle, or `whole_turn(k)`. The language does not search for an
antiderivative. You exhibit one. It checks that `F` changes at the integrand along `rates`, and gives
the integral the value `F(b) - F(a)`.

```python
from chemlean import *

u = unknown("u")
area = integral(u**2 / 2, [(u, 1)], by=u, start=0, end=3)
assert area == exact("9/2")
```

The assertion passes. The integrand is `change(u**2 / 2, [(u, 1)])`, which is `u`, and the value is
`3**2 / 2 - 0**2 / 2`.

A name that does not change along the integral may still be in `F` and move in the surrounding
motion. The integral then moves with it:

```python
from chemlean import *

u, t = unknown("u"), unknown("t")
area = integral(t * u, [(u, 1)], by=u, start=0, end=1)
assert area == t
```

`t` is fixed along the integral, so the integrand is `t` and the value is `t * 1 - t * 0`, which is
`t`.

## What it checks

The atom is a certificate, not an axiom. The checker reads all of these:

- `by` is one unknown, and its rate is exactly 1. The integral is along that parameter.
- `F` depends only on `by` and on names that do not change along the integral. A name that changes
  along the integral may not be in `F`: its path would change the value.
- The only end values in the atom are the parameter's. There is no arbitrary value for another name.
- The start and end are values that do not change along the integral.
- The antiderivative, the integrand, the rates, and the ends are polynomials in unknowns. There is no
  root, fraction, or other integral among them.
- The rate of the antiderivative along `rates` is the integrand. Since only `by` in `F` changes, this
  is its derivative by `by`.
- The value is `F(end) - F(start)`, with the fixed names left as they are.

The checker recomputes all of this from the atom. A changed antiderivative or rate is accepted only
if the derivative identity still holds. A changed parameter end gives another value; it does not
reuse the old one. The tests break each of these: a wrong antiderivative, a wrong rate, a missing or
non-fixed parameter end, an auxiliary end value, and a wrong step are refused.

## The five nearest parents

The full-turn integrals that `i01a`, `i06a`, `i07a`, `i08a`, and `i11a` need are

```text
integral from 0 to 2 pi of (1 + a cos u + b sin u) du = 2 pi.
```

That integral cannot be taken by this rule yet. Its antiderivative contains `st = sin u` and
`ct = cos u`, which change along the integral, and this sound rule refuses a changing name in the
antiderivative. The parents stay blocked until A15 can compose semantic waves soundly, so that a
trigonometric term can be substituted into the integral without an unverified path. There is no
`at_start` or `at_end` escape for this.

## What it does not do

- **It does not take a changing name in the antiderivative.** That is the A15 boundary above.
- **It does not add intervals, change variables, or integrate by parts.** There is no rule for those.
- **It does not take a rational function or a root as an integrand.** Those would need a proof that they
  are continuous on the whole interval, which the language cannot state.
- **It does not put an integral in for another name, or use it in another theorem.** A formula may compare
  an integral with other formulas, and the fundamental theorem gives its value wherever it is used.

## Where it lives

The atom and the `integral` step are in [the certificate file](certificates.md#what-is-in-the-file). The
decision, and what was decided against, is [ADR 33](../adr/0033-definite-integrals-and-ftc.md).
