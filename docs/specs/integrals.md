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

```python totum
# u^2 / 2 changes at the rate u, so the integral of u from 0 to 3 is 9/2 - 0.
u = unknown("u")
area = integral(u**2 / 2, [(u, 1)], by=u, start=0, end=3)
assert area == exact("9/2")
```

The assertion passes. The integrand is `change(u**2 / 2, [(u, 1)])`, which is `u`, and the value is
`3**2 / 2 - 0**2 / 2`.

A name that does not change along the integral may still be in `F` and move in the surrounding
motion. The integral then moves with it:

```python totum
# t does not change along u, so the integral of t from 0 to 1 is t.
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
  other atom is a fixed ordinary unknown coefficient. A wave of a whole multiple of `by`, up to
  ten, is taken, since `sin(2 * t)` is made as `2 * sin(t) * cos(t)`
  ([ADR 57](../adr/0057-a-wave-of-a-multiple-is-made-of-the-waves-of-the-angle.md)). A share
  such as `sin(t / 2)` is not.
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

```python totum
u, a, b = angle("u"), unknown("a"), unknown("b")
k = integer("k")
turn = whole_turn(k)

# Over whole turns the waves come back to where they started.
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

```python totum
# Over one turn: the size of the sine, of the cosine, and cos^2 |sin|.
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

```python totum
# cos u times the size of sin u, from any angle to a whole number of turns.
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

```python totum
u, tau = angle("u"), angle("tau")
turn = 2 * pi_angle

# The size of the sine over a whole turn, and over a part, with no value.
whole = abs_wave_integral(-cos(u), [(u, 1)], by=u, wave=sin(u), start=0, end=turn)
part = abs_wave_integral(None, [(u, 1)], by=u, wave=sin(u), start=0, end=tau)


@theorem
def a_subinterval_integral_is_at_most_four():
    """Over any part of a turn, the size of the sine adds up to at most 4."""
    with given(tau >= 0, tau <= turn):
        return show(part <= 4, using=[part <= whole])
```

The rule is refused for a factor that may be below zero, such as `cos(t)`, as `cos(t) |sin(t)|` is
negative on part of a turn. Nor does a window have a value or move with its ends or with an unknown of its factor.

## What it does not do

- **It does not admit an arbitrary changing name or wave.** Only the listed sine and cosine pair of
  the parameter itself can change in the antiderivative. A fixed wave used as a coefficient is also
  outside this fragment.
- **It does not add intervals, change variables, or perform generic substitution.**
  Those would need separate rules. Integration by parts has its own rule, below. The window rule is the one comparison of integrals.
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

## Integration by parts

```text
integral from a to b of u v' dx = [u v] from a to b - integral from a to b of u' v dx.
```

`by_parts(u, v, rates, by=x, start=a, end=b, at_start=[(e, e_a)], at_end=[(e, e_b)])` gives the pair
`(A, B)`, with `A` the integral of `u v'` and `B` that of `u' v`. `A` is an **open integral**: no value is
worked out, and it is only a number. `B` is closed by `A`: its value is `F(b) - F(a) - A`, for `F = u v`.
So the rule is linearity, the product rule, and FTC part 2, and nothing is read from a table.

Here `u` and `v` are polynomials in unknowns, `sin(x)` and `cos(x)`. Along `rates` the parameter has the
rate 1. Each other unknown `e` named there is any continuously differentiable function, and its rate is one
other unknown `edot` that is not in `u` or `v`, is not any other rate, and is never differentiated. The
value of `e` at each end is a name that you give, such as `e_a`. All ends obey the wave rules above: for
`sin` and `cos`, zero, one fixed ordinary angle, or `whole_turn(k)`. With no wave they are polynomials in
fixed unknowns. The boundary term is worked out exactly: `sin(whole_turn(k))` is 0, and `sin(a)` is the
genuine atom `sin(a)`. Nothing about the boundary is assumed to vanish. For K7-I14,
`e(theta0) = e0` is given, and it is that, with `sin(2 pi k) = 0`, that kills the boundary term.

```python totum
t, e, edot, e0, e_a, e_b, a = (unknown(n) for n in ("t", "e", "edot", "e0", "e_a", "e_b", "a"))
k = integer("k")

# A symbolic end needs its sine named before the integral.
sin(a)

# M1 is open, and M2 is the boundary term less M1.
M1, M2 = by_parts(
    e - e0,
    sin(t),
    [(t, 1), (e, edot)],
    by=t,
    start=a,
    end=whole_turn(k),
    at_start=[(e, e_a)],
    at_end=[(e, e_b)],
)


@theorem
def by_parts_for_M1():
    """With e at e0 at the start, the boundary term is 0, so M1 is -M2."""
    with given(whole_turn(k) > a, e_a == e0):
        return show(M1 == -M2)  # M1 is the integral of (e - e0) cos t, M2 that of edot sin t
```

**The ends must differ.** If an unknown changes along it, `B` has its value only when `start` and `end` are
known to differ, as a given fact `end > start` or `start > end`. At one point `e` has one value, and `e_a`
and `e_b` are two names. Without that fact the rule would give `e_a = e_b` from `a = b`. A gap that is a
number is known to differ. The checker asks for the fact as the last part of the `integral` step, and
refuses a step without it. With no unknown that changes, nothing is asked.

## What it checks, and what is open

- The open integral and its closing one have the same parameter, rates, and ends. The checker compares
  them, and recomputes the rate of `F` along the rates: it has to be the two integrands added.
- A rate is one unknown that nothing else here is. So each changing unknown is any `C^1` function, its end
  values are any two numbers if the ends differ, and the rate is a free continuous function. Neither a
  fixed unknown nor a rate is differentiated, and no root, inverse, or integral is taken.
- A changing name may not be in an end. The ends are values that do not change along the integral.
- `B` is not rewritten as its value by the checker. Only the `integral` step, which asked for the ends to
  differ, adds that value as a fact. Neither integral may be in a motion where a name it depends on, one
  that it does not bind, changes, as how it changes is not known. Neither can be put in for another name.
- `A` stays a free number. Nothing here says what it is. Two open integrals are one atom only if the
  integrand, parameter, rates, and both ends are the same.

It does not take `u` or `v` from a general function, and it does not give `e` a second rate. It does not
integrate `B` by parts again, since a rate is never differentiated. A second derivative is future work.

## Where it lives

The atom and the `integral` step are in [the certificate file](certificates.md#what-is-in-the-file).
The original polynomial rule is [ADR 33](../adr/0033-definite-integrals-and-ftc.md). The conservative
wave composition is [ADR 35](../adr/0035-wave-aware-ftc-composition.md).
