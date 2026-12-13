# 33. Take a definite integral from the fundamental theorem

- **Status:** Accepted
- **Date:** 2026-12-13

## Context

The K7 work in the three-body problem needs a definite integral. Five parents that are near the mechanical
gap, `i01a`, `i06a`, `i07a`, `i08a`, and `i11a`, all need the full-turn integral

```text
integral from 0 to 2 pi of (1 + a cos u + b sin u) du = 2 pi.
```

The language had no integral term and no rule for one, so every such proof stopped at the term. A15, the
symbolic sine and cosine at a symbolic angle, is a separate gap. This record is only about the integral.

The obvious wrong answer is an axiom that an integral is anything the proof asks for. That would make every
integral equality true. The other wrong answer is a numerical rule: it would use floats or exact samples, and
would not prove an identity.

## Decision

The language gets one new word:

```python
integral(F, rates, by=x, start=a, end=b, at_start=..., at_end=...)
```

It is the definite integral of how fast the exhibited `F` changes under `rates`, as `x` runs from `a` to `b`.
The rule is the fundamental theorem of calculus, part 2:

```text
integral from a to b of F'(x) dx = F(b) - F(a).
```

The integrand is not passed in. It is worked out as `change(F, rates)`, so the proof exhibits the
antiderivative and the rates, and the checker works out the rest.

The certificate has a new atom and a new step:

- The atom is `{"integral": {"of": P, "by": n, "antiderivative": P, "rates": [...], "at_from": [...],
  "at_to": [...]}}`. `of` is the integrand, `n` is the atom of the parameter, `antiderivative` is the
  exhibited `F`, and the two end maps give the value of each name that changes at each end.
- The step is `integral`, atom. It adds that the atom is `F` at the end, less `F` at the start. The checker
  computes that value itself.

The prover makes the atom when `integral(...)` is called, and adds the equality as a fact wherever the atom
is used. The witness writes the atom and the step. `certificates.py` checks them. A formula that contains the
atom is checked with the atom's value put in its place.

## Why it is sound

The checker does not accept an integral equality as given. It reads the declaration and checks all of these:

- `by` is one unknown, and its rate is exactly 1.
- Every name with a nonzero rate has a value at both ends, and no name with a zero rate has one.
- Every end is a value of names that do not change along the integral. This makes the atom's value a
  formula in the state, not a different path at each moment. A name in that formula that moves in the
  surrounding motion makes the atom move with it; the checker works out that rate from the value.
- The antiderivative, the integrand, the rates, and the ends are polynomials in unknowns. There is no root,
  fraction, or other integral in them. Polynomials are continuous and differentiable everywhere, so the
  fundamental theorem applies without a separate continuity proof.
- The rate of the antiderivative along the rates is the integrand. This is the formal derivative identity.
- The value is the antiderivative with each changing name put to its value at the end, less the same at the
  start.

The checker then puts that value in for the atom. There is no rule that an arbitrary integral has a value.
Changing the antiderivative or a rate is refused unless the derivative identity still holds, and the step
is refused for anything else. Changing an end gives another value; an end that is still fixed is a
different path, and is the join. The tests for this are in `tests/test_certificates.py`; the prover tests
are in `tests/test_prover.py`.

The endpoint values, and the fact that the names really are functions of the parameter with those rates, are
a join. The checker sees the algebraic rates, not the functions. For the turn integral, `st` and `ct` are
declared with `st' = ct` and `ct' = -st`, and their values at the ends are the values of the sine and cosine.
That they are the sine and cosine at a symbolic angle is A15, and remains open.

The endpoint values are also not shown to be reachable. They are part of the exhibited path, like the values
of the sine and cosine. If no path has those rates and ends, there is nothing for the claim to be about. The
checker does not add an existence claim.

## Consequences

- The five nearest parents have a route. The test
  `test_takes_the_turn_integral_the_five_nearest_parents_need` shows the three claims: the integral is `F` at
  the end less `F` at the start, the endpoint arithmetic gives the turn, and the two together give the area.
  A single `show` of the last claim does not find this, because the search does not combine the multi-term
  integral fact with the endpoint facts. That is a limit of the search, not of the rule.
- The value is exact. Every number is a fraction, and no float is used.
- `integral` has no side condition that a denominator is nonzero, because it takes only polynomials. A
  rational or root integrand would need a proof that it is continuous on the interval, and the language
  cannot state that yet.

## What we decided against

- **An axiom that an integral is whatever the proof asks for.** It would assert every integral equality,
  including false ones.
- **A numerical integral.** It would use floats or samples and would not prove an identity.
- **Taking the integrand as an argument.** The point is to exhibit an antiderivative and check the derivative
  identity. Taking both would let a proof pair any integrand with any antiderivative.
- **A rational or root integrand.** The formal derivative is easy, but continuity on the whole interval is
  not. A pole or a branch would make the fundamental theorem false, and the language has no way to say that
  the interval avoids it.
- **Letting an end be a name that changes along the integral.** Then the atom's value would use a
  different start or end of the path at each moment, and would not be the integral from the start to
  the end of one path.
- **Letting an integral be put in for another name, or used by another theorem.** Both would need the
  substitution and the `use` rule to carry the integral's declaration. They are left for later.
- **Additivity, monotonicity, substitution, and integration by parts.** They are separate rules, and none is
  needed for the five parents.

## Left for later

- A15: the sine and cosine at a symbolic angle, including their values at a full turn.
- Integrals of rational functions and roots, with a proved interval where they are continuous.
- Additivity over adjacent intervals, and change of variables.
- Putting an integral in for another name, and using it in another theorem.
