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

A first version of this rule let a name other than the parameter change along the integral, with its value
at each end given in the atom. An independent review found it unsound. It accepted `F = st`, `st' = u`,
`st(0) = 0`, and `st(3) = 100`, and gave the integral `100` instead of `9/2`. The arbitrary end value was
an unverified path, not a proof.

## Decision

The language gets one new word:

```python
integral(F, rates, by=x, start=a, end=b)
```

It is the definite integral of how fast the exhibited `F` changes as `x` runs from `a` to `b`. The rule is
the fundamental theorem of calculus, part 2:

```text
integral from a to b of F'(x) dx = F(b) - F(a).
```

The integral is over the parameter `x` alone. `F` may depend on `x` and on names that do not change along
the integral. Every other name is held fixed. The value is `F(b) - F(a)`.

The integrand is not passed in. It is worked out as `change(F, rates)`, so the proof exhibits the
antiderivative and the rates, and the checker works out the rest.

The certificate has a new atom and a new step:

- The atom is `{"integral": {"of": P, "by": n, "antiderivative": P, "rates": [...], "at_from": [...],
  "at_to": [...]}}`. `of` is the integrand, `n` is the atom of the parameter, `antiderivative` is the
  exhibited `F`, and `at_from` and `at_to` hold only the value of `n` at the two ends.
- The step is `integral`, atom. It adds that the atom is `F` at the end, less `F` at the start. The checker
  computes that value itself.

The prover makes the atom when `integral(...)` is called, and adds the equality as a fact wherever the atom
is used. The witness writes the atom and the step. `certificates.py` checks them. A formula that contains the
atom is checked with the atom's value put in its place.

## Why it is sound

The checker does not accept an integral equality as given. It reads the declaration and checks all of these:

- `by` is one unknown, and its rate is exactly 1.
- Every name in `F` is either `by` or a name that does not change along the integral. A name that changes
  along the integral may not be in `F`: its path would change the value.
- The only end values in the atom are the parameter's. There is no value for another name.
- The start and end are values of names that do not change along the integral.
- The antiderivative, the integrand, the rates, and the ends are polynomials in unknowns. There is no root,
  fraction, or other integral in them. Polynomials are continuous and differentiable everywhere, so the
  fundamental theorem applies without a separate continuity proof.
- The rate of the antiderivative along the rates is the integrand. Since only `by` in `F` changes, this is
  its derivative by `by`.
- The value is `F` at the end, less `F` at the start, with the fixed names left as they are.

There is no path to choose: every name in `F` except `by` is fixed along the integral. A fixed name may move
in the surrounding motion, and then the integral moves with it; the checker works out that rate from the
value. There is no rule that an arbitrary integral has a value, and no arbitrary auxiliary end value.

The tests for this are in `tests/test_certificates.py`; the prover tests are in `tests/test_prover.py`. They
include the exact `st' = u`, `st(3) = 100` witness, which is now refused.

## Consequences

- The value is exact. Every number is a fraction, and no float is used.
- The five nearest parents remain blocked. Their antiderivative contains `st = sin u` and `ct = cos u`,
  which change along the integral, so this rule refuses it. They stay blocked until A15 can compose
  semantic waves soundly, so that a trigonometric term can be substituted into the integral without an
  unverified path.
- `integral` has no side condition that a denominator is nonzero, because it takes only polynomials. A
  rational or root integrand would need a proof that it is continuous on the interval, and the language
  cannot state that yet.

## What we decided against

- **An axiom that an integral is whatever the proof asks for.** It would assert every integral equality,
  including false ones.
- **A numerical integral.** It would use floats or samples and would not prove an identity.
- **Taking the integrand as an argument.** The point is to exhibit an antiderivative and check the derivative
  identity. Taking both would let a proof pair any integrand with any antiderivative.
- **A changing name in the antiderivative, with an arbitrary value at each end.** That was the first
  version. The `st' = u`, `st(3) = 100` witness showed it gives a false value. The end values were an
  unverified path, not a proof.
- **Calling an unreachable path a join.** A join is for what no program checks, but it cannot make a false
  integral equality true. The sound rule holds the other names fixed instead.
- **A rational or root integrand.** The formal derivative is easy, but continuity on the whole interval is
  not. A pole or a branch would make the fundamental theorem false, and the language has no way to say that
  the interval avoids it.
- **Letting the parameter's end be a name that changes along the integral.** Then the atom's value would
  use a different start or end of the path at each moment, and would not be the integral from the start to
  the end of one path.
- **Letting an integral be put in for another name, or used by another theorem.** Both would need the
  substitution and the `use` rule to carry the integral's declaration. They are left for later.
- **Additivity, monotonicity, substitution, and integration by parts.** They are separate rules, and none is
  needed for the minimal rule.

## Left for later

- A15: the sine and cosine at a symbolic angle, including their values at a full turn, and a sound way to
  compose them into an integral.
- Integrals of rational functions and roots, with a proved interval where they are continuous. Done in
  [ADR 60](0060-integrals-of-e-logs-division-and-roots.md), with e to a power and logs.
- Additivity over adjacent intervals, and change of variables.
- Putting an integral in for another name, and using it in another theorem.
