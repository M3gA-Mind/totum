---
description: How by_parts splits an integral into an open one and a closed one, with the boundary term worked out exactly.
---

# Integration by parts

This page is part of [definite integrals](../integrals.md). Read it when an integral is of a product, one factor of
which is an unknown that changes along the integral, so that `integral` cannot take it alone. `by_parts` splits
such an integral in two, and works out the boundary term exactly. The rule is:

```text
integral from a to b of u v' dx = [u v] from a to b - integral from a to b of u' v dx.
```

## What it gives

`by_parts(u, v, rates, by=x, start=a, end=b, at_start=[(e, e_a)], at_end=[(e, e_b)])` gives the pair
`(A, B)`, with `A` the integral of `u v'` and `B` that of `u' v`. `A` is an open integral: no value is
worked out, and it is only a number. `B` is closed by `A`: its value is `F(b) - F(a) - A`, for `F = u v`.
So the rule is linearity, the product rule, and FTC part 2, and nothing is read from a table.

Here `u` and `v` are polynomials in unknowns, `sin(x)` and `cos(x)`. Along `rates` the parameter has the
rate 1. Each other unknown `e` named there is any continuously differentiable function, and its rate is one
other unknown `edot` that is not in `u` or `v`, is not any other rate, and is never differentiated. The
value of `e` at each end is a name that you give, such as `e_a`. All ends obey the wave rules of
[`integral`](../integrals.md): for `sin` and `cos`, zero, one fixed ordinary angle, or `whole_turn(k)`.
With no wave they are polynomials in fixed unknowns. The boundary term is worked out exactly:
`sin(whole_turn(k))` is 0, and `sin(a)` is the atom `sin(a)`. Nothing about the boundary is assumed to
vanish. For K7-I14, `e(theta0) = e0` is given, and it is that, with `sin(2 pi k) = 0`, that kills the
boundary term.

## An example

An unknown `e` changes along `t`, and the integral of `(e - e0) cos t` is tied to that of `edot sin t`:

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

## The ends must differ

If an unknown changes along the integral, `B` has its value only when `start` and `end` are known to differ,
as a given fact `end > start` or `start > end`. At one point `e` has one value, and `e_a` and `e_b` are two
names. Without that fact the rule would give `e_a = e_b` from `a = b`. A gap that is a number is known to
differ. The checker asks for the fact as the last part of the `integral` step, and refuses a step without it.
With no unknown that changes, nothing is asked.

## What the checker asks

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

## What it does not do

- It does not take `u` or `v` from a general function.
- It does not give `e` a second rate.
- It does not integrate `B` by parts again, since a rate is never differentiated. A second derivative is
  future work.
