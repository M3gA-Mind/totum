# 49. Lift the angle of a point that goes round the origin

- **Status:** Accepted
- **Date:** 2026-12-14

## Context

The three-body work has an obligation (K7-A17): a continuous point `(X, Z)` that never meets the origin has a
continuous angle `theta` with `(X, Z) = e (cos theta, sin theta)` and `e > 0`. It was left as a `sorry` in the
lifted-hit proof, for lack of a lift. ADR 34 gives exact waves at a symbolic angle with their rates and the circle.
`lasts` keeps a claim that does not fall.

Three earlier drafts of other rules (integrals and waves) accepted false statements, and review caught them. So this
change adds the least that is needed, and none of it is trusted.

## Decision

Add one word, `lift_angle(x, z, rates, theta, throughout=[...], ...)`. It is a thin wrapper over `lasts`, as
`gronwall` is. It has **no new atom, step, rule, or schema**, so `certificates.py` is unchanged and it checks the
result as it checks any `lasts`.

It gives the angle the rate `(x z' - z x') / (x^2 + z^2)`, and asks `lasts` to keep these, each both ways, in
`never_falls`, with `c = cos theta`, `s = sin theta`, `e = sqrt(x^2 + z^2)`:

```text
F = (x c + z s) / e - 1        G = (x s - z c) / e
```

and to show at every moment `x - e c >= 0` and `<= 0`, `z - e s >= 0` and `<= 0`, and `e > 0`.

`F` and `G` have the change 0 as a formula where `x^2 + z^2 > 0`. So `lasts` accepts them as claims that do not
fall, and nothing else is needed. The rate of the angle is forced: `F = G = 0` can hold only if it is that rate.

The wrapper refuses before it calls `lasts`:

- an angle that is not one plain unknown, that has a rate already, that is in the point, or that has a bound;
- a point whose two parts have different units;
- a `throughout` from which `x^2 + z^2 > 0` is not shown, where what is given of a moving unknown is left out.

It adds `x^2 + z^2 > 0` to `throughout` once shown, so that the theorem says it, and the prover finds the
definedness of one over `e` at once. That is a consequence of what the caller assumed, and it is listed as assumed.

## Why it is sound

The wrapper adds nothing to what is trusted. A theorem it writes is a `lasts` statement. The second checker reads
the rates, works out the change of each kept claim itself with the chain rule for the waves, and asks for the circle
and the square of the root. It refuses a changed rate, a missing `throughout`, a dropped start claim, and a changed
claim: the tests break each in the written file.

The start match is the hypothesis `at first` of the `lasts`, so it is stated and never trusted. `joined` with
`start=[x == e cos theta, z == e sin theta]` checks that the exact match gives all four. A start that is not exact
is refused in the same way, whether it lacks the sine part, turns the sign, swaps the waves, or has `>=` for `==`.

## What we decided against

- **A new rule and a certificate atom for a lift.** More to trust, with no gain: `lasts` already says all of it.
- **An angle found by search or a start angle made up.** Whether a start angle exists is K7-A16, not this.
- **`theta` from `atan2`.** There is no such function, and it would jump at a turn.
- **Events.** A jump could turn the point.
- **The invariants `x - e c`, `z - e s`.** Their change is a share of themselves, and `lasts` keeps only what does
  not fall. `F` and `G` are exactly kept, which it takes.

## Consequences and limits

K7-A17 is shown, for an exact match at the start and `x^2 + z^2 > 0` at every moment, as claims the theorem
lists. It does not show that a start angle exists (K7-A16), that the point stays off the origin (that is the
`throughout`), or that the motion exists. The `joined` that ties the start match to the claims is
checked, and nothing is read by hand but those three. The angle is one lift, not the principal one.
The tests are in `tests/test_angle_lift.py`. See [the specification](../specs/angle-lift.md).
