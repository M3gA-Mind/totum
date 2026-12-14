# 35. Compose exact waves into definite integrals conservatively

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

ADR 33 admits definite integrals whose antiderivatives are polynomials in the parameter and fixed
ordinary names. ADR 34 gives symbolic angles exact sine and cosine atoms, their pair, and their chain
rule. Those rules alone cannot compose them. In particular, the K7 work needs full-turn integrals of
linear, quadratic, and cubic trigonometric polynomials.

A changing wave cannot be treated as a changing ordinary name with a value supplied at each end. ADR
33 records why that is unsound: the supplied value is an unverified path. Nor can a sine at the old
angle be left behind when the parameter is replaced. The value `F(end) - F(start)` must use `sin(end)`
and `cos(end)` semantically.

The design read for this change was the local `CHEMLEAN-WAVE-INTEGRAL-DESIGN.md`, together with the
A06/A15 implementation, its certificate checker, and ADRs 33 and 34. No outside paper was read, and no
floating-point computation is used.

## Decision

Keep the public interface and certificate schema unchanged:

```python
integral(F, [(t, 1)], by=t, start=a, end=b)
```

Add a separate wave-aware path only when the antiderivative contains an exact symbolic wave. On that
path require all of the following:

- the complete rate map is exactly `t' = 1`, with no additional rate, even a zero one;
- the antiderivative and computed integrand are polynomials in `t`, `sin(t)`, `cos(t)`, and fixed
  ordinary unknown coefficients;
- every wave has angle exactly `t`, with no scale, shift, other angle, or nesting;
- each end is zero, one fixed ordinary unknown angle, or a direct `whole_turn(k)` for a whole `k`;
- no root, inverse, nested integral, or other compound atom occurs.

The existing polynomial-only path is unchanged. In particular, this rule does not make a fixed wave a
permitted coefficient, and it does not admit an arbitrary changing ordinary name.

The prover uses its structural wave rebuilder for endpoint substitution. The witness serializes every
atom needed by the derivative and by a symbolic endpoint value before the integral atom. The
certificate retains only `at_from` and `at_to` for the parameter. It has no serialized integral value
and no auxiliary wave endpoint entries.

The independent checker recomputes the derivative and the value. Its endpoint substitution replaces
the parameter and all waves together. At zero and whole turns it uses exact angle-level wave values:
sine 0 and cosine 1. At a symbolic ordinary angle it must find the required sine or cosine atom,
already ordered before the integral, with exactly the same kind and substituted angle. Otherwise it
refuses the certificate. It never invents an endpoint atom and never trusts a cached value.

Integral values may contain endpoint waves. Name traversal and differentiation follow that value
recursively. The existing `Run._integral` value check therefore applies to the waves as well. An
explicit numerical example likewise evaluates an integral through its value rather than demanding an
independent sampled value for the integral atom.

This is local endpoint evaluation for FTC part 2. It does not change A15's identity-only placement in
`joined`, `repeats`, or events.

## Why it is sound

On either path the checker establishes that the exhibited `F` has the stated integrand as its derivative
along the integration parameter. On the wave path, the exact rate map and atom whitelist make that
derivative precisely the ordinary derivative with respect to `t`, including

```text
sin(t)' = cos(t),       cos(t)' = -sin(t).
```

Polynomials in `t`, `sin(t)`, and `cos(t)` are continuous and differentiable for every real `t`. Thus
FTC part 2 gives `F(end) - F(start)` on every admitted interval, including a reversed or symbolic one.
There is no denominator, branch, or arbitrary path to justify separately.

Endpoint evaluation is the same mathematical substitution, not an extra assumption. A zero or whole
turn has the stated exact sine and cosine by ADR 34. At a symbolic ordinary angle, the reused atom is
literally the required `sin(end)` or `cos(end)`, not an unknown with a similar name. Atom ordering
makes its angle available to the independent checker before the integral is read. Changing an end
therefore recomputes the value, and an old endpoint wave cannot satisfy a different angle.

All other rates and changing names are excluded, so no unmeasured path enters the antiderivative. A
missing partner makes the chain rule fail. A wrong integrand makes the derivative identity fail.
Extra endpoint entries fail the existing schema check. The integral step still adds only the value
computed by the checker.

## What we decided against

- **Auxiliary endpoint values.** They could retain a stale value or assert a value for the wrong path.
- **A sine or cosine left at the old angle.** That is not evaluation of `F` at the new end.
- **A name-only or kind-only endpoint match.** The exact wave kind and full angle must match.
- **Generic substitution or arbitrary trigonometric antiderivatives.** The admitted fragment is only
  the one needed here. Other angles, independent waves, and fixed wave coefficients remain refused.
- **Relaxing A15 placement.** Reusing a local endpoint atom for FTC does not permit replacing a wave or
  its angle in another theorem.
- **Changing the atom schema.** The certificate already contains everything needed to recompute the
  value; adding a cached value would add something else to distrust.

## Consequences and limits

The rule checks the signed K7 linear combination, the `sin(t) cos(t)` quadratic windows, and cubic
antiderivatives including the integral of `sin(t)^3`. It also checks sine and cosine over symbolic and
whole-turn intervals. Each accepted example in the tests is serialized and checked by
`certificates.py`.

This does not close a three-body parent theorem by itself. It supplies only the wave-integral
composition step; the other lemmas and joins remain open. Nor is it a completeness claim for
trigonometric integration. Valid forms outside this fragment are refused.

The tests include forgeries with stale ends, auxiliary values, swapped and wrong-angle waves, missing
atoms, partners and rates, extra changing names, wrong integrands, roots, inverses, nested integrals
and waves, hidden wave endpoints, and malformed whole turns. Existing polynomial and A15 placement
regressions remain in force.
