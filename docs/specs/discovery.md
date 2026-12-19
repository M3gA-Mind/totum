---
description: Let Totum look for what a motion never changes, and for the reason that something stays true for ever.
---

# Finding what lasts

[`lasts`](every-case/lasts.md) shows that something stays true for ever, if you say why. These words look for the reason.

```python totum
# A body thrown straight up: its distance R from the centre grows at v,
# and gravity slows v.
R, v = unknown("R", "m", above=0), unknown("v", "m/s")
GM = unknown("G M", "m^3 s^-2", above=0)
fall = [(R, v), (v, -GM / R**2)]


@main
def what_lasts():
    """Print what never changes, and what never falls while the body goes up."""
    print(kept(fall))
    print(rising(fall, during=[v > 0 * v]))
```

It prints:

```text
[(R v^2 - 2 G M) / (R)]
[R]
```

The first never changes: it is twice the energy of something thrown straight up, for each kilogram. Nobody told
the program about energy. The second never falls while the body goes up.

| Write | What it gives |
| --- | --- |
| `kept(rates)` | formulas that never change, as a list |
| `rising(rates, during=[v > 0 * v])` | formulas that never fall while those claims are true, and that do change |
| `reasons(rates, always=[...], start=[(R, R0), (v, v0)])` | the claims that `lasts` needs in `never_falls`, so that `always` lasts |

`rates` is as for `lasts`. Each also takes these:

- `made_of=[v, GM, 1 / R]` names the parts that formulas are made of. Without it, they are the unknowns and roots in
  the rates, and one over what the rates divide by.
- `factors=4` is how many parts are multiplied at most. `rising` starts with 2, and `reasons` uses at most 2 for what
  rises.

## Why something lasts

A body that starts faster than `w`, with energy to spare, is faster than `w` for ever. `reasons` finds out why, and
`lasts` proves it:

```python totum
R, v = unknown("R", "m", above=0), unknown("v", "m/s")
GM, w = unknown("G M", "m^3 s^-2", above=0), unknown("w", "m/s", above=0)
R0, v0 = unknown("R0", "m", above=0), unknown("v0", "m/s")

# The same fall, from a start at R0 with the speed v0.
fall = [(R, v), (v, -GM / R**2)]


@theorem
def it_never_comes_back():
    """A body fast enough to escape stays faster than w, for a found reason."""
    with given(v0 > w, v0**2 - 2 * GM / R0 > w**2):
        # Find what must never fall for v > w to last, and give it to `lasts`.
        why = reasons(fall, always=[v > w], start=[(R, R0), (v, v0)])
        return lasts(fall, always=[v > w], never_falls=why)
```

`R0` and `v0` are names for what `R` and `v` are at the start, and what is true then is given about those. Here
`why` has two claims: that `R` is at least `R0`, and that the energy is at least what it was. `totum --evidence`
lists them, so you can write them down yourself, and then the search does not have to run again.

If it finds no reason, it stops with an error, and lists all that it found to last. Then name other parts, look at
what else has to be true at the start, or ask whether the claim is false.

[`find_what_lasts.totum.py`](../../examples/find_what_lasts.totum.py) does this, and finds all that a planet keeps:
its spin, its energy, and the vector of Laplace, which points along the long axis.

## How it works

Multiply the parts in every way, and sort the products by unit. The rate of a sum is the sum of the rates. So the
sums that never change are the solutions of linear equations, which are solved in whole fractions. For `rising`, the
rate has to be a sum of things that are not below zero, such as squares and what is given. That is a linear program.

The search is not trusted. The rate of each formula is worked out again before you get it. For `kept` it has to be
0 as a formula, so it is kept *wherever it has a value*: that it keeps having one is not checked. For `rising`, the
prover has to show that it is not below 0. And what you get is only data. It shows nothing until `lasts` or `show` does,
and those ask for a value too.

## What it found

From the law of motion alone, with the parts that it finds by itself if no others are named:

| Motion | What it found | Time |
| --- | --- | --- |
| a spring, `x'' = -k x` | the energy | 0.01 s |
| a body that turns freely, after Euler | energy and spin, as two sums of squares | 0.01 s |
| stars in a galaxy, after Henon and Heiles | the energy, with its cubes | 0.03 s |
| a planet and a sun, parts named | spin, energy, and both parts of the vector of Laplace | 1 s |
| three bodies in a plane, with any masses, 21 parts named | both momenta, the spin, and the energy | 43 s |
| Kerr geodesics with symbolic mass and spin, 5 parts named | Carter’s constant plus the square of axial angular momentum | 0.61 s |
| a spring with rubbing, `x'' = -x - x'` | that `x^2 + x'^2` never rises | 0.01 s |

For three bodies this is all that there is of this kind: Bruns showed in 1887 that nothing else that is algebraic in
places and speeds is kept. So what else lasts for three bodies has to come from `rising`, or from claims that last
only while others do.

For Kerr, [the Carter example](../../examples/carters_constant.totum.py) searches the affine
geodesic rates in Boyer–Lindquist coordinates with `u = cos(theta)`. Write `S` for the mass shell,
`E = -p_t` for energy, `L = p_phi` for axial angular momentum and `a` for the spin parameter.
The five parts are `p_r²`, `(1 - u²) p_u²`, `L² / (1 - u²)`, `a² u² E²` and `a² u² S`.
With `factors=1`, there are five products. On one run with Python 3.14, the call to `kept`
alone took 0.61 seconds with symbolic mass, spin, coordinates and momenta. The search assigned
the radial part coefficient zero and the other four coefficients `1, 1, -1, -1`, up to an
overall sign. Their sum with those weights is `Q + L²`, where `Q` is
[Carter’s convention](https://doi.org/10.1103/PhysRev.174.1559), also given in
[Misner, Thorne and Wheeler, §33.5, eq. 33.31d](https://djvu.online/file/9ZZdoEUsCSo9g). Here `p_theta² = (1 - u²) p_u²`
and the squared rest mass is `-S`. Totum proves `change(Q, rates) == 0` throughout the
[subextremal exterior chart](ranges.md).

At fixed coordinates, energy and axial angular momentum, the determinant of the derivatives
of `(S, Q)` with respect to `(p_r, p_u)` is `4 Δ (1 - u²) p_r p_u / Σ`, where
`Σ = r² + a² u²`. It is nonzero wherever both momenta are nonzero in the chart, so the
formula gives a fourth independent invariant there.

## Limits

- `kept` finds all sums of the products that it looks at, but for those that need two roots to be related, such as
  `sqrt(x) sqrt(y)` and `sqrt(x y)`. It cannot know of others, such as a logarithm. An empty list does not show
  that nothing is kept.
- `rising` does not find everything. It looks for one sum for each product, the shortest first. Its proofs multiply at
  most two of the claims that are known, and use at most 600 such products. Here too, an empty list shows nothing.
- `reasons` finds what keeps `always` true by itself. If that needs another claim with `>` that lasts only together
  with it, put that claim in `always` too.
- At most 3,000 products are looked at. More are refused.
- Saying that no reason was found can take half a minute, as it tries long proofs before it gives up.
- What depends on time needs a clock among the rates: `(t, 1)`.
