---
description: How to say more of what same_for_all chooses: a field that is a polynomial, and several claims under one choice.
---

# What is chosen, said more exactly

`same_for_all` says that there are numbers and fields, each made of its own list alone, with which a claim is so
([the claims page](language/claims.md#numbers-the-same-for-all)). This page shows how to say more of what is chosen:
that a field is a polynomial, and that one choice serves several claims.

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
- Without the mark nothing changes, but that `polynomial` and `coefficients`, like `claim` and `claims` of several
  claims, are words of the lines now, so a `let` with one of them as its name is refused: rename it. Use the mark
  only where the claim is about a polynomial: a field that only has to exist, as a threshold, may have no
  polynomial for it.

See [ADR 139](../adr/0139-a-chosen-field-said-to-be-a-polynomial.md).

## Several claims under one choice

`show` may give a list of claims, two to 32, and each is then so with the one choice: one bound C for the place of
every motion of a spring, and k C for its speed.

```python totum
x, v, x0, v0 = unknown("x"), unknown("v"), unknown("x0"), unknown("v0")
k = unknown("k", above=0)
C = unknown("C")
spring = [(x, v), (v, -k * x)]


@theorem
def it_keeps_its_energy():
    return lasts(spring, always=[], never_falls=[k * x0**2 + v0**2 - k * x**2 - v**2 >= 0])


@theorem
def one_bound_for_the_place_and_the_speed():
    return same_for_all(
        [(C, 1 + 1 / k)],
        of=[k],
        show=lambda: [
            joined(
                [it_keeps_its_energy],
                spring,
                start=[x == x0, v == v0],
                always=[C * (x0**2 + v0**2) - x**2 >= 0],
            ),
            joined(
                [it_keeps_its_energy],
                spring,
                start=[x == x0, v == v0],
                always=[C * k * (x0**2 + v0**2) - v**2 >= 0],
            ),
        ],
    )
```

With `--proofs`, the second checker prints:

```text
k never changes
given: k > 0
there is a number C, made of k alone, with which each of these 2 claims is so
claim 1 of 2:
x changes at the rate v
v changes at the rate -x * k
x0, v0 never change
at first: x - x0 == 0 and v - v0 == 0
so, from then on: -x**2 + x0**2 * C + v0**2 * C >= 0
claim 2 of 2:
x changes at the rate v
v changes at the rate -x * k
x0, v0 never change
at first: x - x0 == 0 and v - v0 == 0
so, from then on: -v**2 + k * x0**2 * C + k * v0**2 * C >= 0
```

- What is said once, above the claims: the whole numbers, the motions that define numbers, what the lists hold and
  what is given of them, and the line of what is chosen with all that is claimed of it.
- Each claim is checked as one claim of `same_for_all` is, and every claim must give each number the same formula,
  each field the same witness, and the lists the same givens.
- A number or field need be named by one claim only: a claim that does not name it is true whatever it is. So is
  one inside `stated`, and one that does not name what a number is made of.
- `claimed_everywhere(..., show=lambda: [A, B])` puts what it claims in both claims, and prints it once.
- The claims are of one rule, all with `exact` or none. Inside `stated`, the numbers and fields are alone, as for one
  claim.

See [ADR 140](../adr/0140-several-claims-under-one-choice.md).
