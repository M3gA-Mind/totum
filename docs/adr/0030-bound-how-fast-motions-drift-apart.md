# 30. Bound how fast two motions drift apart

- **Status:** Accepted
- **Date:** 2026-12-12

## Context

To show that a named start stays for ever, such as a periodic orbit of three bodies, one has to bound how far a
motion can go from another that is near it. That is Gronwall's inequality: if `g' <= K g + c` along a motion, with `K`
and `c` fixed, then `g(t) <= g(0) e^(K t) + (c / K) (e^(K t) - 1)`. Lean has it as `gronwallBound`. Chemlean had
nothing for it. The research on three bodies, in `fact_a_motion_exists.chem.py`, did a special case by hand: with
`repeats`, and with `h (1 + L) <= 1/2` in place of an exponential, it shows that two polygons stay close.

The prover has no exponential of an unknown ([ADR 18](0018-prove-every-case-in-python.md)). `functions.py` has
`exp` of a number that is known, with a bound on its error, and that cannot be used for a number that nobody has
chosen.

## Decision

- **A word `gronwall(formula, rates, grows_by=K, adds=c, starts_below=a, growth=E, total=W, throughout=[...])`.** If the
  formula `g` starts below `a`, it stays below `a E + W`, for as long as the motion goes on.
- **It is `lasts`, with the claim and the rates made for you.** `E` gets the rate `K E`, `W` the rate `c E`, and
  `lasts` is asked to show `a E + W - g > 0` with `c (E - 1) - K W >= 0` and its opposite kept (they change by 0).
  The change of `p = a E + W - g` is `K p + (K g + c - g') - (c (E - 1) - K W)`, so the rule 2a of
  [`lasts`](0024-prove-what-never-runs-out.md) applies with the share `K`, and the rest is not below 0 from
  `throughout`. That is the proof of Gronwall, with `p e^(-K t)` that does not fall.
- **The second checker is not changed.** It checks this as `lasts`, and works out the changes itself. A part of
  `certificates.py` would be the same proof of `lasts` over again. It prints the rates of `E` and `W`, so that the
  reader sees what they are. Tests change the written proof in 19 ways, and each is refused.
- **`E` and `W`, and not `exp`.** A bound that has `E` and `W` in it can be used as it is, with `E = 1` and `W = 0` from
  `joined`. Or `E` is kept small with `lasts`, as the example does: while `K t <= 1/2`, `E (1 - K t)` never rises above
  1, so `E <= 2`. That is the bound of the hand proof, with no exponential. It is not in the rule, so that the rule
  states what is true, and a reader may take either use.
- **`W` and not `c S` with `S` the sum of `E`.** With `S`, the change of `p` has `c (E - 1 - K S)`, which is a product of
  an unknown and what is kept. The search finds a product of two given things only if the sign of `c` is given, so the
  proof needed `c >= 0`. `W = c S` has no product, and the proof needs no sign. Nothing divides by `K`, so
  `K = 0` is the same proof, and `E = 1`, `W = c t`.
- **What it refuses:** a `K`, `c`, or `a` that has a rate or has an unknown that has one, as then `E` is not
  `e^(K t)`; an `E` or `W` that is not an unknown of its own, that has a rate in `rates`, or that is in anything else; and
  a bound on the rate that is not shown. The numbers of the proof are those of `lasts`.
- **It does not refuse `K < 0`, `c < 0`, or a `g` that may be below 0.** It may be thought that they should be. But the
  proof uses none of their signs, and the bound is true without them (Lean's `gronwallBound` has `K` and `ε` of
  any sign). To refuse them would lose true claims, with nothing gained. The tests show it for `K` of `0`, `1`, `-1`, and
  a `K` that is an unknown.
- **The claim is strict.** `g < a` at the start gives `g < a E + W`. A rule of `lasts` for `p >= 0` that changes in
  proportion to itself would give `<=`. It needs a part in `certificates.py` of its own, and is left for when something
  needs it. For `g <= a`, take `a` a little more.

## Consequences

- `nearby_motions_drift_apart.chem.py` bounds the gap of two paths of `u' = u - u^3`, one of them pushed by `d` with
  `d^2 <= s`, which is a polygon or an error of measure. Then `K = 3` and `c = s`. It uses `lasts` for `E <= 2` and
  `W <= 2 s t`, and `joined` puts three theorems together: the gap stays below `2 a + 2 s t` until `t = 1/6`.
- The hand proof of `two_polygons_stay_close` can be written with it, as one `gronwall` and one `lasts`, in place of
  `repeats` over a row of pieces. That is not done here, as the file is in another repository.
- Followed in small steps with the worst push, in 300 runs of 100 steps, none got above the bound. With `K = 2` a run
  does: so the test can fail.

## What it does not do

- A `K` that changes with time. `E' = K(t) E` with `E = e^(the sum of K)` has a share that is a function.
- That `E` is `e^(K t)`: one answer of a linear equation is not shown, and `E = 1` at the start is left to `joined`.
- A bound with `<=`, as said above.
- That the law is Lipschitz. The rule asks for one side, `(x - y) (f(x) - f(y)) <= L (x - y)^2`, shown as any
  other claim. A law with a quotient in it is slow to show: `u / (1 + u^2)` took 50 seconds.
- A Poincare map. It needs the time at which a path comes back, and what is near at that time.

## What we decided against

- **A new rule in `certificates.py`,** for a proof by `p e^(-K t)`. `lasts` has the proof already, and a second
  copy that shares ideas with the first is more to trust and not less.
- **An unknown `exp(K t)` with its own rules.** The prover would need to know its bounds and its rate, which is what
  `E` is. It would be a name that a claim can use before anything is shown of it.
- **To state only the bound without `exp`,** as `h (1 + L) <= 1/2`. It is a special case of this one, and the numbers
  of the hand proof are then a use of it, not the rule.
- **To make `E` and `W` for you.** The bound is about them, and a later theorem has to name them.
