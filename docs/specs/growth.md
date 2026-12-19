---
description: Bound how far two nearby motions drift apart with Gronwall's inequality, for a motion that has no formula.
---

# How fast two motions drift apart

Two paths of one law, from starts that are near, do not stay as near. Gronwall's inequality (1919) says how far they
can get. If a number `g`, such as the squared gap between them, changes at most as `K g + c`, with `K` and `c` fixed,
then it is at most `g(0) e^(K t) + (c / K) (e^(K t) - 1)` after a time `t`. With `K = 0` that is `g(0) + c t`. It
is what makes a numerical path, or a path with an error, a proof about the real one. Lean has it as `gronwallBound`.

`gronwall` shows it for a motion that nobody has a formula for. The program
[`nearby_motions_drift_apart.totum.py`](../../examples/nearby_motions_drift_apart.totum.py) has the whole proof.

```python totum
# Two paths x and y, one pushed by d, with d^2 at most s.
# a, E, and W make up the bound.
x, y, push, small = unknown("x"), unknown("y"), unknown("d"), unknown("s")
start, growth, added = unknown("a"), unknown("E"), unknown("W")


@theorem
def two_paths_drift_apart_at_most_like_e():
    """The squared gap stays below a E + W, with E = e^(3 t)."""
    # The gap changes at most as 3 times itself, plus s.
    # The squares in `using` help to show it.
    return gronwall(
        (x - y) ** 2,
        [(x, x - x**3), (y, y - y**3 + push)],
        grows_by=3,
        adds=small,
        starts_below=start,
        growth=growth,
        total=added,
        throughout=[push**2 <= small],
        using=[(x - y + push) ** 2 >= 0, (x - y) ** 2 * (x**2 + x * y + y**2) >= 0],
    )
```

The gap is `g = (x - y)^2`. Its change is worked out from the rates, and the prover shows that it is at most
`3 g + s`, from `throughout` and the hints in `using`. So `K = 3` and `c = s`.

## What it says

If `g < a` at the start, then at every later time `g < a E + W`. It makes two unknowns, as it did before
[`exp` of an unknown](exp-log.md) was in the language: `E`, which has the rate `K E`, and `W`, which has the
rate `c E`. Start them at `E = 1` and `W = 0`, as `joined` can ask. Then `E` is `e^(K t)` and `W` is `(c / K) (e^(K t) - 1)`, or `c t` if `K` is 0. Nothing
divides by `K`. So that is the bound above, with `<` and not `<=`.

To use it with no exponential, keep `E` small for a while. With `K t <= 1/2`, `E (1 - K t)` never rises above 1, so
`E <= 2`, and then `W <= 2 c t`. The example has both as theorems, and `joined` puts them together: the gap
stays below `2 a + 2 s t` until `t = 1/6`. With the exponential, `exp(3 * t)` of the library has the number, with its
error, as the example prints.

## Why it is sound

`gronwall` is `lasts`, and nothing else is trusted. It gives `lasts` the rates `E' = K E` and `W' = c E`, the claim
`a E + W - g > 0`, and two claims that are kept, `c (E - 1) - K W >= 0` and its opposite, as that has the change 0.
Then the change of `p = a E + W - g` is `K p` plus `(K g + c - g') - (c (E - 1) - K W)`. The first part is the
share of [what never runs out](every-case/never-runs-out.md). The rest is at least 0, from `throughout` and
from what is kept. So `p` stays above 0. It is the proof of Gronwall, with `p e^(-K t)` as the thing that never falls.

The constructor is [`gronwall`](../../src/totum/prover_motions.py#L694). It passes the auxiliary unknowns and their rates
to `lasts`; the certificate contains those rates and the formula for `p`, not an exponential expression. The
independent checker verifies the changes of the formulas it is given, including `E' = K E` and `W' = c E`.
It does not derive `E = e^(K t)`: that equality would require showing the initial values and uniqueness of the
linear equation. The proved bound is therefore about the auxiliary `E` and `W` in the certificate. Calling them
the exponential and its integral describes their intended interpretation, not an equality checked by the
certificate.

## What it refuses

- `g' <= K g + c` that is not shown. It is not told to `gronwall`. `throughout` and `using` have to make it so
  for the rates, as for any other `lasts`. For `(x - y)^2` of two paths of `u' = u^3`, no `K` does, and it says so.
- A `K`, `c`, or `a` that changes, or one with an unknown in it that does. Then `E` would not be `e^(K t)`, and
  `W` not the sum of `c E`. Give `K` and `c` as numbers or unknowns without a rate.
- `E` and `W` that are not two unknowns of their own, that have a rate of their own in `rates`, or that are in
  the formula, in `K`, `c`, `a`, or in what is given.
- A `g` that moves in no way, as nothing is then shown.

It does not refuse a `K` below 0, a `c` below 0, or a `g` that may be below 0. Lean's version needs none of them
either, and the proof above does not use their signs. With `K < 0` the bound shrinks. The sum
`c E` is not in the way: `c (E - 1) - K W` has the change 0 for any `c`. The search is another matter. A `K` or `c`
that is a formula in unknowns may need a sign in `given` for the prover to find the rest.

## What it does not do

- A bound with `<=`. The claim is strict: `g < a` at the start gives `g < a E + W`. For `g <= a`, take any `a`
  a little above. The step from each margin to none is the one that [`settles`](../adr/0025-prove-that-something-settles.md)
  also leaves out.
- That `E` is `e^(K t)`. That rests on `E = 1` at the start, which `joined` asks for, and on the equation `E' = K E`
  having one answer. The second is not shown here. The prover never needs it: the bound is about `E` as it is defined.
- A `K` that changes with time. The bound would be of `e^(the sum of K)`, with `E' = K(t) E`, and the share would
  be a function. That is the next step, and it needs `K` as a formula of unknowns that move.
- A Lipschitz law. It shows a bound from one side, `(x - y) (f(x) - f(y)) <= L (x - y)^2`, which a Lipschitz `f` meets.
  Showing that `f` meets it is up to the prover: with a quotient, `u / (1 + u^2)`, it took 50 seconds, and so the example has a cubic.
- The step to a map. To bound where a path comes back to a section (a Poincare map) takes the time of return, and
  that it is near, and neither is here.
