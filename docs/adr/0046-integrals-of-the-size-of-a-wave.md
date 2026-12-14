# 46. Integrals of the size of a wave, split at certified zeros

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

ADR 33 and 35 give the definite integral of a polynomial, and of a polynomial in `t`, `sin(t)`, and
`cos(t)`, as `F(end) - F(start)` for an exhibited `F`. The K7 micro-ledger of the three-body work needs
integrals of the size of a wave, which no polynomial is:

- `int_0^{2 pi} |sin u| du = 4`, and `int_0^tau |sin u| du <= 4` for `0 <= tau <= 2 pi`;
- `int_0^{2 pi} |cos u| du = 4`, and `int_0^{2 pi} cos u du = 0`;
- `int_W cos t |sin t| dt = -(1/2) sin(theta0) |sin(theta0)|` for `W = [theta0, 2 pi k]`;
- `int_0^{2 pi} cos^2 t |sin t| dt = 4/3`, so at most `4/3` over any subinterval.

The last of `int cos u du = 0` already holds, with `whole_turn(1)` as the end. The others were named
`sorry` in the ledger. Three earlier drafts of integral and wave rules accepted false statements, so each
step here has its own refusal tests, and the checker recomputes every value.

The design read for this change was ADRs 33, 34, and 35, the integral and wave code of `prover.py` and
`certificates.py`, and `docs/specs/integrals.md`. No outside paper was read. No float is used.

## Decision

Add `abs_wave_integral(F, rates, by=t, wave=sin(t) | cos(t), start=a, end=b, factor=P)`. It is the
integral of `P * |wave|`, where `P` is a polynomial in `sin(t)`, `cos(t)`, and fixed ordinary unknowns, with
no `t`. The rates are exactly `t' = 1`. The certificate atom is an `integral` atom with three added
fields: `wave`, `factor`, and `opaque`. Its `of` is `P * wave`, and the checker asks that `F` changes at it.

**Split at the zeros.** If both ends are a half number of pi (`0`, `pi_angle` times a half whole number,
or `whole_turn(n)` for a literal `n`), at most sixteen turns apart and in order, the value is

```text
sum over each quarter q of [q pi / 2, (q + 1) pi / 2] of  sign(q) * (F((q + 1) pi / 2) - F(q pi / 2)).
```

The sine is zero only at the multiples of pi, and the cosine only at the odd multiples of pi / 2. Both
are ends of a quarter, so neither is zero inside it. The sign on a quarter is therefore that of its
nonzero end value. The checker reads the exact values of `sin` and `cos` at a multiple of pi / 2 from its
own table, `(0, 1, 0, -1)` and `(1, 0, -1, 0)`, and not from the prover.

**A closed form for other ends.** If an end is zero, one fixed ordinary angle, or `whole_turn(k)`, then
`F` has to be zero where the wave is. The checker puts `F` in the circle's normal form: sine of power at most
one, so `F = F0(c) + s F1(c)`. For the sine, that `F` is zero where `s = 0` and `c = +-1` means `F0` has the
factor `1 - c^2`, which is `s^2`, so `F = s R` with `R = s G + F1`. For the cosine it means that every term
has a cosine. Then `|wave| R` is continuous, as it is zero at each zero of the wave. It is `sign * F` on each
stretch, so its change is `sign * P * wave = P |wave|` there. It is a continuous, piecewise `C^1`
antiderivative on every bounded interval, so the value is `|wave(end)| R(end) - |wave(start)| R(start)`.
A symbolic end needs the genuine `sin(end)` and `cos(end)` atoms and the root atom of its square, as ADR 35 asks
for the waves; the checker never invents one.

**A window, and its rule.** With `F = None` the integral is an *opaque* atom: it has no value, and
the checker refuses the `integral` step for it, its change along a motion that moves its ends, and its
putting in for another atom. A new step `window(inner, outer, h1, h2, h3)` gives
`outer - inner >= 0`. The checker asks for all of these:

- both are integrals of the same wave, parameter, and integrand;
- the factor is a sum of numbers not below zero, times even powers of sines and cosines of the parameter,
  so `P |wave|` is not below zero for any angle;
- `h1`, `h2`, `h3` are earlier facts, at least zero, that are the same formula as `a - c`, `b - a`, and
  `d - b`, for the ends `a, b` of the inner window and `c, d` of the outer, so `c <= a <= b <= d`;
- the ends have values.

Then `outer - inner` is the integral over `[c, a]` plus that over `[b, d]`, each of a nonnegative
integrand over a forward interval. The prover finds the step when the three orders are among what is
given, or are the same formula on both sides, as for `0` and `0`. Otherwise it gives no fact.

## Why it is sound

On each stretch the integrand is `sign * P * wave` with a constant sign, and `F` is exhibited and checked to
change at `P * wave` by the existing exact derivative. So FTC part 2 gives the stretch's value, and the stretches add. The
checker recomputes the stretches, the signs, the closed form, and the nonnegativity of the factor from the
certificate alone, and reads no value from it. A symbolic end uses only atoms that already exist with
exactly its kind and angle. The orders of a window are facts that the proof shows, so the step cannot
be used for ends that are out of order.

## What we decided against

- **A sign atom.** `sgn(sin t)` would need a rule for the derivative of the size, which does not exist at
  the zeros. Splitting needs no such rule, as `F` is exhibited per stretch.
- **Unconditional facts about a window,** such as `J(a, b) >= 0`. They are false for reversed ends.
  The window rule is conditional on facts shown before, so a hidden order cannot enter.
- **A closed form for any `F`.** Adding a constant to `F` leaves its change alone, but makes `|wave| R`
  jump at a zero. The checker refuses an `F` that is not zero where the wave is.
- **Splitting at a symbolic zero.** A symbolic end of `int |sin|` has no value without cases on the sign of
  `sin(end)` and a floor of `end / pi`. Only a window has such an end, and it is bounded, not valued.
- **Making the checker lax for the three-body proofs.** Nothing here weakens an earlier rule.

## Consequences and limits

All four K7 statements prove, and the independent checker accepts each certificate. A factor has no `t`, and a
window needs a nonnegative factor of even powers: `sin^2 t` is written in the circle's normal form as `1 - cos^2 t`,
so a window with that factor is not recognised, though `cos^2 t` is. The orders are not searched for;
a theorem has to give them. The window rule compares windows of the same integrand only. This closes no
three-body parent theorem by itself; the other lemmas and joins remain open.

The tests include forgeries with a changed end, wave, factor, and antiderivative; a constant added to the
antiderivative; a window with an antiderivative; a valued atom turned into a window; a missing or wrong
root atom or endpoint wave; swapped atoms and orders in a window step; windows of different integrands;
reversed ends; a factor below zero; and false values and bounds.

## Repair after review

Two holes were found and closed, in the prover and in the checker both.

- **A window moved with the unknowns of its factor.** `change` of a window only looked at its ends, so
  `d/dx` of `integral x |sin t|` over `[0, pi]` was shown to be 0, when it is 2. A window now refuses any
  motion that moves an end or an unknown of its factor.
- **The division by `1 - c^2` stopped early.** `_vanishing_part` walked the degrees that were present at
  the start, so a remainder pushed into a degree that was not there was never divided or checked. An `F`
  with `F0 = c^4` was taken as zero where the sine is. It now walks every degree down to two, and refuses
  unless the whole remainder is zero.

Cut: a motion that moves the parameter `t` itself also refuses a window whose factor has a wave of `t`,
as the factor's atoms are all checked. Nothing was widened.
