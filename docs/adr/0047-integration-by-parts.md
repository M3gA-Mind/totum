# 47. Integrate by parts, with one integral left open

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

The three-body K7 work needs `int_W (e - e0) cos t dt = -int_W (de/dt) sin t dt` on `W = [theta0, 2 pi k]`,
where `e` is a function with a rate `de/dt`. ADR 33 and ADR 35 take an integral only of an exhibited
antiderivative in the parameter and fixed names. A changing name `e` is excluded there, since its
supplied end value is an unverified path. No exhibited antiderivative of `(e - e0) cos t` exists. So the
fundamental theorem cannot reach either side, and the rule is not an exhibited one.

The design read for this change was ADRs 33 to 35, the integral and wave sections of the certificate
checker, and the integral atom keys of the follow-up fixes. No outside paper was read.

## Decision

Add `by_parts(u, v, rates, by=x, start=a, end=b, at_start=[...], at_end=[...])`. It gives `(A, B)`:
`A` is the integral of `u v'` and `B` that of `u' v` along `rates`.

- `A` is an **open integral**, a new atom `open_integral`. It has no value. It is a number, keyed by its
  integrand, parameter, rates, and both ends.
- `B` is an `integral` atom with `against: A`. Its value is `F(b) - F(a) - A` for `F = u v`. The checker
  recomputes that the rate of `F` along the rates is the integrand of `A` plus the integrand of `B`.
- The ends of a changing unknown are given names, and `F` is evaluated at them exactly. Waves of the
  parameter are rebuilt at the ends as in ADR 35, so `sin(whole_turn(k))` is 0 and `sin(a)` is the genuine
  atom. Whatever makes the boundary term vanish stays a given or a computed value, and is never assumed.
- Each unknown that changes has the rate of one other unknown, which is not in `F` and not any other
  rate, and which is never differentiated. The ends of the parameter and the ends of each unknown are
  values of names that do not change.
- `B` is opaque to `_vanishes`. Its value is added as a fact by the `integral` step, which, when an
  unknown changes, names a fact that the two ends of the parameter differ.
- An open integral or one that closes it is refused in a motion that changes a name it depends on, and
  cannot be put in for another name or used by another statement.

## Why it is sound

Take any real values of the free atoms. If the ends differ, each changing unknown `e` has a `C^1`
function with the two end values, such as a straight line, and its derivative is the free rate. The
integrands are polynomials in continuous functions, so `A` and `B` are numbers. `F` is `C^1` along the
motion, so the product rule gives `F' = A.of + B.of`, which the checker verifies as a polynomial identity
under the circle. FTC part 2 then gives `A + B = F(b) - F(a)`, with the waves at their true values at
the ends. The same function can serve every integral over the same motion and ends, as they are the same
atom or an atom of the same key. Two open integrals with other ends are other atoms, with no relation.

The ends have to differ. At one point a function has one value, so `e_a = e(a)` and `e_b = e(b)` with
`a = b` force `e_a = e_b`. A rule that did not ask for the fact would prove `e_a = e_b` from `a = b` to a
later `use`. The step asks for the fact and the checker compares it with the gap of the ends. A gap
that is a number is known to differ.

`B` is not rewritten as its value, since that would drop the fact. Every earlier integral is unchanged: an
integral without `against` is rewritten as before, and the new atoms use only the same ends, rates and
waves rules plus the checks above.

## What we decided against

- **An integral term with an unknown integrand.** The language has none, and it would make each
  integral opaque with no way to relate two of them. Only the pair that the product rule relates is here.
- **Trusting `B` as its value everywhere.** That would give the value with no fact that the ends differ.
- **A general rate for a changing unknown.** A rate such as `e' = e` ties the end values together. A free
  rate leaves every pair of end values reachable.
- **Taking the vanishing of the boundary as a hypothesis.** It is computed, from the given `e(theta0) = e0`
  and the exact sine at a whole turn.
- **Making the checker laxer.** Nothing in the old integral path is loosened.

## Consequences and limits

K7-I14 is shown for `M1 = int (e - e0) cos t dt` and `M2 = int (de/dt) sin t dt` on `[theta0, 2 pi k]`
with the given `theta0 < 2 pi k` and `e(theta0) = e0`. The extra given `theta0 < 2 pi k` is a real
hypothesis: the window has to have a length. A second rule is needed for `u'` with its own rate, since a
rate is never differentiated. `u` and `v` are not general functions: only polynomials in unknowns and the
sine and cosine of the parameter. The integrals themselves are never given a value.

Tests break each part: the missing and wrong apartness fact, a degenerate interval, a different motion
or ends for the two integrals, a wrong antiderivative, rates that are not one free unknown, a rate in the
antiderivative, an end that changes, other angles of a wave, a motion that moves what an integral depends
on, and putting an integral in for another formula.

## Review fix: a moving end moves the integral

`_unknowns` in the checker followed an open integral only through its integrand, so a given about
`A` (the open integral of `edot`, with `e` from a moving `x` to 0) looked fixed while `x` grew, and a
forged `lasts` certificate was accepted. It now follows the integrand, the antiderivative, the ends
and the names that drive a rate, for the open and the closing integral alike. The prover already did
this in `_all_names_in`, and its example search refuses open atoms. A regression test builds the
forged certificate and must see it refused. Nothing was cut from the feature.

Known and not fixed (not unsound): the prover accepts an end `whole_turn(k)` that the checker refuses
when only the closing integral has a wave; such a theorem is shown but not certified.
