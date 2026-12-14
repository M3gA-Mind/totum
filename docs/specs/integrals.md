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
- On the polynomial path, `F` depends only on `by` and on ordinary names that do not change along
  the integral. A name that changes along the integral may not be in `F`: its path would change
  the value.
- On the wave-aware path, the complete rate map is exactly `by' = 1`. Every wave in `F` and in its
  derivative is a sine or cosine of exactly `by`, not of a scaled, shifted, or nested angle. Every
  other atom is a fixed ordinary unknown coefficient.
- The only end values in the atom are the parameter's. There is no arbitrary value for another name.
- Polynomial ends do not change along the integral. Wave-aware ends are only zero, one fixed
  ordinary unknown angle, or a direct `whole_turn(k)` for a whole `k`.
- Neither path takes a root, inverse, nested integral, or nested wave. The wave path is not generic
  substitution.
- The rate of the antiderivative along `rates` is the integrand, including the chain rule for the
  sine and cosine pair.
- The value is `F(end) - F(start)`, with fixed names left as they are. Substitution replaces the
  parameter and every wave together: `sin(t)` becomes `sin(end)`, never an independent value and
  never a sine of the old angle.

At zero and whole turns, the checker evaluates endpoint sine and cosine exactly at the angle. At a
symbolic ordinary angle, the required `sin(end)` or `cos(end)` atom must already occur before the
integral atom, with exactly that kind and angle. Otherwise the certificate is rejected. The witness
writes those genuine atoms before the integral. No auxiliary endpoint wave value is serialized or
trusted.

For example, this signed K7 combination has value one whole turn:

```python
from chemlean import *

u, a, b = angle("u"), unknown("a"), unknown("b")
k = integer("k")
turn = whole_turn(k)
area = integral(u + a * sin(u) - b * cos(u), [(u, 1)], by=u, start=0, end=turn)
assert area == turn
```

The checker recomputes all of this from the atom. A changed antiderivative or rate is accepted only
if the derivative identity still holds. A changed parameter end gives another value; it does not
reuse the old one. The tests break each of these: a wrong antiderivative, a wrong rate, a missing or
non-fixed parameter end, an auxiliary end value, a missing or wrong-angle endpoint wave, and a wrong
step are refused.

## The five nearest parents

The full-turn integrals that `i01a`, `i06a`, `i07a`, `i08a`, and `i11a` need include

```text
integral from 0 to 2 pi of (1 + a cos u + b sin u) du = 2 pi.
```

The wave-aware path can check this identity, including its sign, and the quadratic and cubic
antiderivatives used by the K7 work. That alone does not close any parent theorem. Their other
proof obligations and joins remain separate. There is no `at_start` or `at_end` escape for them.

## The size of a wave: `abs_wave_integral`

`integral` is of a polynomial, so it has no `|sin t|`. A separate rule takes the integral of
`factor * |sin t|` or `factor * |cos t|`, where `factor` is a polynomial in `sin t`, `cos t`, and fixed
ordinary unknowns:

```text
abs_wave_integral(F, rates, by=t, wave=sin(t), start=a, end=b, factor=P)
    is  integral from a to b of P(t) |sin t| dt
```

You exhibit `F`, which changes at `P * wave`. That is the integrand where the wave is not below zero. The
program checks this, and the checker checks it again. The value has two forms.

**Both ends a half number of pi** (`0`, `pi_angle`, `2 * pi_angle`, `whole_turn(1)`, ...). The ends are
in order, and at most sixteen turns apart. The sine is zero only at the multiples of pi, and the cosine
only at the odd multiples of pi / 2. So the wave has one sign between two quarters of a half turn, and
the sign is read off the exact values at the two ends of the stretch, where one is 0 and the other is 1 or
-1. The value is the sum over the stretches of that sign times the gain of `F`, which the exact values of
`sin` and `cos` at each end give. Each zero is certified by exact arithmetic on `pi_angle` and `whole_turn`,
and no sign or zero is read from a float.

```python
from chemlean import *

u = angle("u")
turn = 2 * pi_angle
sine = abs_wave_integral(-cos(u), [(u, 1)], by=u, wave=sin(u), start=0, end=turn)
cosine = abs_wave_integral(sin(u), [(u, 1)], by=u, wave=cos(u), start=0, end=turn)
squared = abs_wave_integral(
    -(cos(u) ** 3) / 3, [(u, 1)], by=u, wave=sin(u), start=0, end=turn, factor=cos(u) ** 2
)
assert sine == 4
assert cosine == 4
assert squared == exact("4/3")
```

**Any other ends** (zero, one fixed ordinary angle, or `whole_turn(k)`), when `F` is zero where the wave is.
For the sine that is when `F` has the factor `sin(t)`, as `sin(t)**2 / 2` has; for the cosine, when every
term has a cosine. Then `F = wave * R`, and `|wave| * R` has no jump at the zeros and changes at the
integrand away from them. It is the antiderivative, so the value is `|wave(end)| R(end) - |wave(start)|
R(start)`. A symbolic end needs the genuine `sin(end)`, `cos(end)`, and the root for `|wave(end)|` as atoms
before the integral.

```python
from chemlean import *

u, theta0, k = angle("u"), angle("theta0"), integer("k")
area = abs_wave_integral(
    sin(u) ** 2 / 2, [(u, 1)], by=u, wave=sin(u), start=theta0, end=whole_turn(k), factor=cos(u)
)
assert area == -sin(theta0) * abs(sin(theta0)) / 2
```

**A window.** With `None` for `F`, the integral has no value. It is a *window*: the integral over some
`[a, b]` of the same integrand. The window rule says that if `factor` is a sum of even powers of
waves, times numbers not below zero, then the integrand is not below zero, and a window inside another has
the smaller integral. It needs the three orders `c <= a`, `a <= b`, and `b <= d` for the ends `c, d` of the outer
window and `a, b` of the inner as given facts, or as the same formula on both sides. Without all three
the rule gives nothing, as an integral over reversed ends has the other sign. This is how
`integral from 0 to tau of |sin u| du <= 4` for `0 <= tau <= 2 pi` is shown:

```python
from chemlean import *

u, tau = angle("u"), angle("tau")
turn = 2 * pi_angle
whole = abs_wave_integral(-cos(u), [(u, 1)], by=u, wave=sin(u), start=0, end=turn)
part = abs_wave_integral(None, [(u, 1)], by=u, wave=sin(u), start=0, end=tau)


@theorem
def a_subinterval_integral_is_at_most_four():
    with given(tau >= 0, tau <= turn):
        return show(part <= 4, using=[part <= whole])
```

The rule is refused for a factor that may be below zero, such as `cos(t)`, as `cos(t) |sin(t)|` is
negative on part of a turn. Nor does a window have a value or move with its ends. Nor does it move with an unknown of its factor.

## What it does not do

- **It does not admit an arbitrary changing name or wave.** Only the listed sine and cosine pair of
  the parameter itself can change in the antiderivative. A fixed wave used as a coefficient is also
  outside this fragment.
- **It does not add intervals, change variables, integrate by parts, or perform generic substitution.**
  Those would need separate rules. The window rule is the one comparison of integrals.
- **A sign-split integral has no `t` in its factor or `F`,** no other angle, and no wave of a sum. It does
  not split at a symbolic zero, so a symbolic end needs the closed form above. A symbolic end for `|sin|`
  alone, whose `F = -cos` is not zero where the sine is, has no value. Only a window may have it.
- **`whole_turn(1)` and `2 * pi_angle` are two atoms.** The language does not show them equal, so the
  integral from 0 to one and the integral from 0 to the other are different atoms. Pick one for a whole
  program, and use it in the orders of a window too.
- **The value is not kept.** A constant added to `F` gives the same integrand, but not the closed form,
  as it makes `|wave| * R` jump at a zero. The checker refuses it.
- **It does not take a rational function or a root as an integrand.** Those would need a proof that they
  are continuous on the whole interval, which the language cannot state.
- **It does not put an integral in for another name, or use it in another theorem.** A formula may compare
  an integral with other formulas, and the fundamental theorem gives its value wherever it is used.

## Where it lives

The atom and the `integral` step are in [the certificate file](certificates.md#what-is-in-the-file).
The original polynomial rule is [ADR 33](../adr/0033-definite-integrals-and-ftc.md). The conservative
wave composition is [ADR 35](../adr/0035-wave-aware-ftc-composition.md).
