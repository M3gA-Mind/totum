# 114. Differentiate an identity that holds on an open set

**Status:** Implemented as the step `differentiated`.

An identity at every point gives more than its value: its derivatives. If the energy is `K(P(q, p))` at every point,
for fields K and P, then the rates `q' = H_p`, `p' = -H_q` are `K'(P) P_p` and `-K'(P) P_q`, and P is kept.

```python totum
@theorem
def an_action_is_kept_in_any_canonical_coordinates():
    q, p, J, s, a, b = (unknown(name) for name in ("q", "p", "J", "s", "a", "b"))
    H = field("H", "1", of=[a, b], order=2)
    K = field("K", "1", of=[s], order=2)
    P = field("P", "1", of=[a, b], order=2)
    rates = [(q, partial(H(q, p), p)), (p, -partial(H(q, p), q))]
    with everywhere(
        [H(a, b) == K(P(a, b))], at=[a, b], example=[(H, a**2 + b**2), (K, s), (P, a**2 + b**2)]
    ):
        return lasts(rates, [], never_falls=[J - P(q, p) >= 0, P(q, p) - J >= 0])
```

The checker says, beside the fields and the rates:

```text
at every point (a, b): H(a, b) - K(P(a, b)) == 0
so, from then on: J - P(q, p) >= 0 and -J + P(q, p) >= 0
```

## Decided

- **The step.** `differentiated` names an equation of a premise ([ADR 113](0113-what-holds-at-every-point.md)),
  a list of its points to differentiate by, and then, as `at_point`, a formula for each point and a fact for each
  claim of `where`. The checker works out the partial derivative of the equation by each point in turn with
  `_change` and the chain rule of ADR 105, and puts the formulas in. A jet needs one more order than it has for each
  derivative, as `_change` asks.
- **An open set.** Both sides are equal at every point of `where`. Their derivatives are equal there only if
  `where` is open. Each claim of `where` has to be `>` or `!=`. Its formulas are polynomials in unknowns and jets
  (ADR 113), which are continuous, so the set is open. Strict alone would not be enough with other atoms:
  `sqrt(-y^2) + 1 > 0` is true only at 0, and `floor(y) + floor(-y) + 1 > 0` only at whole numbers, and neither set
  is open. Such atoms cannot be in a premise at all. An empty `where` is every point.
- **Where it has a value.** A premise has no root, division or log, so its derivative has none, and asks no domain
  of where it is taken.
- **The prover** puts an equation in differentiated where a claim speaks of a jet of the same field with a higher
  index than the premise's jet, by the points of the slots that are higher, if `where` is open.

## Decided against

- **A sub-proof that each root, division and log of the identity has a value over all of `where`.** Premises have
  none of those, so there is nothing to show. If a premise takes one later, it needs that proof at fresh points, as
  `increases` has.

## What is not done

- A derivative of an inequality. Only an equation is differentiated.
- Differentiating in a direction that is not one of the points.
