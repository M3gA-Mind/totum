# Definite integrals

`integral(F, rates, by=x, start=a, end=b, at_start=..., at_end=...)` is the integral of how fast the
exhibited `F` changes as `x` runs from `a` to `b`. It is the fundamental theorem of calculus, part 2:

```text
integral from a to b of F'(x) dx = F(b) - F(a).
```

The language does not search for an antiderivative. You exhibit one. It checks that `F` changes at the
integrand along `rates`, and gives the integral the value `F(b) - F(a)`.

```python
from chemlean import *

u = unknown("u")
area = integral(u**2 / 2, [(u, 1)], by=u, start=0, end=3)
assert area == exact("9/2")
```

The assertion passes. The integrand is `change(u**2 / 2, [(u, 1)])`, which is `u`, and the value is
`3**2 / 2 - 0**2 / 2`.

A name other than the parameter may change along the integral. Give its rate and its value at both
ends, as a list of pairs:

```python
from chemlean import *

u, st = unknown("u"), unknown("st")
F = u + st
area = integral(
    F,
    [(u, 1), (st, u)],
    by=u,
    start=0,
    end=3,
    at_start=[(st, 0)],
    at_end=[(st, exact("9/2"))],
)
assert area == exact("15/2")
```

`st` changes at the rate `u`, so its value at `3` is `9/2`. The value is `F(3, 9/2) - F(0, 0)`.

## What it checks

The atom is a certificate, not an axiom. The checker reads all of these:

- `by` is one unknown, and its rate is exactly 1. The integral is along that parameter.
- Every name with a nonzero rate has a value at both ends. A name with no rate is a constant along
  the integral.
- The two ends are values of names that do not change along the integral. A name that moves in the
  surrounding motion may still be in the value, and then the integral moves with it.
- The antiderivative, the integrand, the rates, and the ends are polynomials in unknowns. There is no
  root, fraction, or other integral among them.
- The rate of the antiderivative along `rates` is the integrand. The checker works out that rate itself.
- The value is the antiderivative with each changing name put to its value at the end, less the same at
  the start.

The checker recomputes all of this from the atom. A changed antiderivative or rate is accepted only
if the derivative identity still holds. A changed end gives another value. The tests break each of
these: a wrong antiderivative, a wrong rate, a missing or non-fixed end, and a wrong step are
refused. A changed end that is still fixed is a different path, and is the join.

## The five nearest parents

The route to `i01a`, `i06a`, `i07a`, `i08a`, and `i11a` is in
`test_takes_the_turn_integral_the_five_nearest_parents_need` in `tests/test_certificates.py`. It declares
`st` and `ct` with the rates `st' = ct` and `ct' = -st`, gives their values at `0` and at a full turn, and
shows that the area is the turn. The proof has three claims:

```text
first = area == end - start
second = end - start == two_pi
show(area == two_pi, using=[first, second])
```

The first is automatic from the `integral` atom. The second is arithmetic from the endpoint values. The
third joins them. A single `show` of the last claim does not find this: the search does not combine the
multi-term integral fact with the endpoint facts in one step. That is a limit of the search, not of the
rule. Write the three claims, as the test does.

The test also gives `example=...`, a concrete instance of the endpoint values, so that the search can see
the arithmetic. The endpoint values themselves are still symbolic in the claim.

## What it does not do

- **It does not show what the names are.** That `st` and `ct` are the sine and cosine of the angle, with
  those endpoint values, is a join. The checker sees only the algebraic rates `st' = ct` and `ct' = -st`.
  The three-body work marks this as A15.
- **It does not show that a path with those rates and ends exists.** The endpoint values are part of the
  exhibited path, like the endpoint values of the sine and cosine. If no path has them, there is nothing
  for the claim to be about.
- **It does not add intervals, change variables, or integrate by parts.** There is no rule for those.
- **It does not take a rational function or a root as an integrand.** Those would need a proof that they
  are continuous on the whole interval, which the language cannot state.
- **It does not put an integral in for another name, or use it in another theorem.** A formula may compare
  an integral with other formulas, and the fundamental theorem gives its value wherever it is used.

## Where it lives

The atom and the `integral` step are in [the certificate file](certificates.md#what-is-in-the-file). The
decision, and what was decided against, is [ADR 33](../adr/0033-definite-integrals-and-ftc.md).
