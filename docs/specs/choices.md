---
description: How to say more of what same_for_all chooses: a field that is a polynomial with fractions for its coefficients.
---

# What is chosen, said more exactly

`same_for_all` says that there are numbers and fields, each made of its own list alone, with which a claim is so
([the claims page](language/claims.md#numbers-the-same-for-all)). This page shows how to say more of what is chosen.

## A field that is a polynomial

A chosen field prints "a field U ... defined at every point", which admits any smooth function, though the checker
takes only a polynomial witness ([ADR 121](../adr/0121-fields-known-to-exist.md)). Where the claim is about a
polynomial, say so with `polynomial=[U]`:

```python totum
x, v, E, k, q, y = (unknown(n) for n in ("x", "v", "E", "k", "q", "y"))
U = field("U", "1", of=[q], order=2)
spring = [(x, v), (v, -k * x - 4 * x**3)]


@theorem
def an_energy_is_kept_on_the_band():
    with given(k > 0):
        return same_for_all(
            [(U, k * q**2 / 2 + q**4)],
            of=[k],
            polynomial=[U],
            show=lambda: claimed_everywhere(
                [partial(U(y), y) - k * y - 4 * y**3 == 0],
                at=[y],
                where=[1 - y**2 > 0],
                show=lambda: lasts(
                    spring, [], throughout=[1 - x**2 > 0], never_falls=[E - v**2 / 2 - U(x) >= 0]
                ),
            ),
        )
```

With `--proofs`, the second checker prints:

```text
k never changes
given: k > 0
there is a polynomial U of (q) and (k), with fractions for its coefficients, with which at every point y with -y**2 + 1 > 0: -k * y - 4 * y**3 + U(y) [jet q=1] == 0, and all that follows is so
x changes at the rate v
v changes at the rate -x * k - 4 * x**3
E never changes
at every moment: -x**2 + 1 > 0
at first: -(1/2) * v**2 + E - U(x) >= 0
so, from then on: -(1/2) * v**2 + E - U(x) >= 0
```

- With no list it reads "a polynomial U of (q), with fractions for its coefficients"; with a list of two, "of (q)
  and (k, m)". The order of the field is not printed, as a polynomial has every derivative.
- Its witness is a polynomial in its coordinates and its list alone, with exact coefficients. It may be a polynomial
  in a whole number N of the list, but not hold `2 ** -N`, which an unmarked witness may
  ([ADR 123](../adr/0123-whole-numbers-in-premises.md)).
- Inside `stated`: `same_for_all([U], of=[], polynomial=[U], show=...)`. A proof must keep the mark, or it prints
  "a field", which is another text.
- Without the mark nothing changes. Use it only where the claim is about a polynomial: a field that only has to
  exist, as a threshold, may have no polynomial for it.

See [ADR 139](../adr/0139-a-chosen-field-said-to-be-a-polynomial.md).
