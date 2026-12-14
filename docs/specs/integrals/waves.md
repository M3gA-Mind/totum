---
description: How abs_wave_integral integrates a polynomial times the size of a sine or cosine, in closed form or as a window.
---

# The size of a wave: abs_wave_integral

This page is part of [definite integrals](../integrals.md). Read it when an integral has the size of a sine or
cosine in it, such as the area under `|sin t|`. It covers `abs_wave_integral`, in closed form and as a window.

[`integral`](../integrals.md) is of a polynomial, so it has no `|sin t|`. A separate rule takes the integral of
`factor * |sin t|` or `factor * |cos t|`, where `factor` is a polynomial in `sin t`, `cos t`, and fixed
ordinary unknowns:

```text
abs_wave_integral(F, rates, by=t, wave=sin(t), start=a, end=b, factor=P)
    is  integral from a to b of P(t) |sin t| dt
```

You exhibit `F`, which changes at `P * wave`. That is the integrand where the wave is not below zero. The
program checks this, and the checker checks it again. The value has two forms.

## Both ends a half number of pi

The ends are `0`, `pi_angle`, `2 * pi_angle`, `whole_turn(1)`, and so on. They are in order, and at most
sixteen turns apart. The sine is zero only at the multiples of pi, and the cosine only at the odd
multiples of pi / 2. So the wave has one sign between two quarters of a half turn, and the sign is read off
the exact values at the two ends of the stretch, where one is 0 and the other is 1 or -1. The value is the
sum over the stretches of that sign times the gain of `F`, which the exact values of `sin` and `cos` at each
end give. Each zero is certified by exact arithmetic on `pi_angle` and `whole_turn`, and no sign or zero is
read from a float.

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

## Any other ends

The ends may be zero, one fixed ordinary angle, or `whole_turn(k)`, when `F` is zero where the wave is. For
the sine that is when `F` has the factor `sin(t)`, as `sin(t)**2 / 2` has. For the cosine, every term has a
cosine. Then `F = wave * R`, and `|wave| * R` has no jump at the zeros and changes at the integrand away from
them. It is the antiderivative, so the value is `|wave(end)| R(end) - |wave(start)| R(start)`. A symbolic end
needs the atoms `sin(end)`, `cos(end)`, and the root for `|wave(end)|` before the integral.

```python totum
# cos u times the size of sin u, from any angle to a whole number of turns.
u, theta0, k = angle("u"), angle("theta0"), integer("k")
area = abs_wave_integral(
    sin(u) ** 2 / 2, [(u, 1)], by=u, wave=sin(u), start=theta0, end=whole_turn(k), factor=cos(u)
)
assert area == -sin(theta0) * abs(sin(theta0)) / 2
```

## A window

With `None` for `F`, the integral has no value. It is a window: the integral over some `[a, b]` of the same
integrand. The window rule says that if `factor` is a sum of even powers of waves, times numbers not below
zero, then the integrand is not below zero, and a window inside another has the smaller integral. It needs
the three orders `c <= a`, `a <= b`, and `b <= d` for the ends `c, d` of the outer window and `a, b` of the
inner, as given facts or as the same formula on both sides. Without all three the rule gives nothing, as an
integral over reversed ends has the other sign. This is how `integral from 0 to tau of |sin u| du <= 4` for
`0 <= tau <= 2 pi` is shown:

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

The rule is refused for a factor that may be below zero, such as `cos(t)`, as `cos(t) |sin(t)|` is negative
on part of a turn. A window has no value, and does not move with its ends or with an unknown of its factor.

## What it does not do

- A sign-split integral has no `t` in its factor or `F`, no other angle, and no wave of a sum. It does
  not split at a symbolic zero, so a symbolic end needs the closed form above. A symbolic end for `|sin|`
  alone, whose `F = -cos` is not zero where the sine is, has no value. Only a window may have it.
- `whole_turn(1)` and `2 * pi_angle` are two atoms. The language does not show them equal, so the
  integral from 0 to one and the integral from 0 to the other are different atoms. Pick one for a whole
  program, and use it in the orders of a window too.
- The value is not kept under a change of `F`. A constant added to `F` gives the same integrand, but not
  the closed form, as it makes `|wave| * R` jump at a zero. The checker refuses it.

## The five nearest parents

The full-turn integrals that `i01a`, `i06a`, `i07a`, `i08a`, and `i11a` need include

```text
integral from 0 to 2 pi of (1 + a cos u + b sin u) du = 2 pi.
```

The wave path of `integral` can check this identity, including its sign, and the quadratic and cubic
antiderivatives used by the K7 work. That alone does not close any parent theorem. Their other
proof obligations and joins remain separate. There is no `at_start` or `at_end` escape for them.
