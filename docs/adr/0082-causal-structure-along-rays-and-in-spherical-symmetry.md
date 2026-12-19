# 82. Causal structure: say it along rays and in spherical symmetry

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

The area theorem (Hawking, 1971) and the singularity theorems (Penrose, 1965; Hawking and Penrose, 1970)
are not about one event. They are about families of light rays, and about the whole of a spacetime. Gravity in
the library is local so far. [`einstein_equations`](../specs/world.md) gives the curvature at an event, and
[`rotating_black_holes`](../specs/world.md) has `edges_never_shrink` as a bare law with no range. Nothing in
Totum says "these light rays meet".

What the prover can do today decides what can be said. It was measured on 2026-12-19.

- **Every event.** With `change` as a partial derivative, Schwarzschild's `R_ab = 0` is proved for every
  `M`, every `r > 2M` and every `-1 < u < 1`, and [the second checker](../specs/certificates.md) re-checks it.
  A wrong metric is refused with a case where it fails. Curvature as formulas of the coordinates is a library
  change, not a prover change.
- **Every start of one motion.** `lasts`, `hits`, `happens` and `settles` speak about one motion with a
  rate for each unknown, from any start in a range. A claim about every ray of a family is a claim about
  every start, which is what [proofs for every case](../specs/every-case.md) do.
- **A first hit, and by when.** [`hits`](../specs/first-hits.md) shows that a level that starts below zero and
  rises at least at `c` comes to exactly zero, by a deadline, "if the motion goes on". The motion may end first.
- **Unknowns that vary.** An unknown with no rate may be another number at each moment, and what is
  assumed about it goes in `throughout`. `--evidence` lists that.
- **No more than that.** There are no PDEs yet ([#292](https://github.com/tinyhumansai/totum/issues/292)). `pi` and
  measured constants cannot enter a proof for every case ([#271](https://github.com/tinyhumansai/totum/issues/271)).

The same two prototypes show how far this goes. For radial light with `theta = 2 rdot / r` and `rdot' = 0`, the
prover shows `theta' == -theta^2 / 2` and rests on nothing. For `q = 1/theta` with `q' = 1/2 + q^2 (s + k)`,
`s >= 0` and `k >= 0` throughout, `hits` shows that `q` comes to zero by `lambda_0 - 2 q_0`, with the start
`q_0 < 0`. The second checker passes both. Without `k >= 0` the prover refuses with
`'q' may rise more slowly than '1/2'`.

Each classic theorem has a local half and a global half. The local half is focusing: with
`theta' <= -theta^2 / 2`, light that starts to converge meets within `2 / |theta_0|`. The global half is a fact
about the whole spacetime: a closed surface that traps light, a space that has no edge, a horizon whose rays never
end. Totum can prove the first. It cannot write the second, and has to say so each time.

## Decision

### 1. A congruence is one ray with an unknown start

A **null congruence** is a family of light rays, one through each point of a patch. Totum never holds it as a field
of rays or as a manifold. It holds **one ray, from a start that is an unknown in a range**. What is shown for
every start in the range is shown for every ray of the family. That is the form `lasts` and `hits` already have, and
no PDE is needed.

A congruence is written in one of two ways, and they meet in a derived law ([ADR 81](0081-state-core-laws-and-check-what-follows.md)).

- **As formulas.** A direction `k^a` is a formula of the coordinates of one chart. The leaf shows that it is
  null (`g_ab k^a k^b == 0`) and that it is affine (`k^b nabla_b k^a == 0`), both for every event in the box.
  Its expansion `theta = nabla_a k^a` and the rest are then formulas, and their rates along the ray come from
  `change`. In spherical symmetry the area of the sphere is `4 pi r^2`, so `theta = 2 rdot / r`. The area is
  never written: `theta` is the rate of its logarithm, so `pi` does not enter.
- **As rates.** `theta` is an unknown with the rate of Raychaudhuri's equation,
  `theta' = -theta^2 / 2 - sigma^2 + omega^2 - R_kk`. The shear `sigma^2` and the curvature along the ray
  `R_kk = R_ab k^a k^b` are unknowns with no rate. What nature gives about them goes in `throughout`. This is
  the form that the focusing theorem uses.

Raychaudhuri's equation for any metric is a **core law** with its source (Wald, section 9.2; Hawking and Ellis,
section 4.1) and its range. It is derived, and not stated, in the radial case: `theta` from the metric, its rate by
`change`, checked at every event of Schwarzschild. Deriving it for any congruence in any metric needs the Riemann
tensor's commutator, and that is not done here.

### 2. The claim is on the inverse expansion

At a focal point `theta` goes to minus infinity, and nothing in Totum is an infinite value. So a focusing claim is
about `q = 1/theta`. It has `q' = 1/2 + q^2 (sigma^2 - omega^2 + R_kk)`. Where there is no twist and `R_kk >= 0`, it
is `hits` on `q`, with a rise of `1/2`, a clock `lambda` that has rate 1, and a fixed deadline. `q` comes to zero by
`lambda_0 + 2 / |theta_0|`, and `theta = 1/q` is then not a value. The claim never needs it to be one.

The affine parameter has no unit of its own. Giving `k` another scale `c` turns `lambda` into `c lambda` and `theta_0`
into `theta_0 / c`. A theorem states that the product `theta_0 lambda` does not change, so that `2 / |theta_0|` means
the same in every scale.

### 3. What a global claim may say

A claim is global when it holds along the whole of a ray, or on the whole of a chart. Two kinds are allowed.

- **Along one congruence.** The claim is about every ray from a start in a box, as above. "Reaches in at most
  `2 / |theta_0|`" is such a claim. It is shown "if the motion goes on", as in `hits`: some ray may leave the
  spacetime first.
- **In spherical symmetry.** The chart is `(t, r)` with a sphere of radius `r` at each point. A radial ray has no
  shear and no twist, and its rate is an ordinary rate of `r` and `rdot`. Every claim in this ADR's list is
  of this kind, or of the first.

What a theorem needs that Totum cannot write is **a range, said in words**. It goes in the docstring, in
[`docs/specs/ranges.md`](../specs/ranges.md), and in `given` or `throughout`, so that `--evidence` lists it. It is
never dropped, and never made to look shown. These are the ones that we foresee:

- **The null energy condition**, `R_kk >= 0` for every null `k`. It is a fact of the matter, so it goes in
  `throughout`. A law that breaks it, such as Hawking's negative flux, gets a theorem that says so.
- **No twist.** The twist adds to `theta'`, so a congruence with twist is not covered. A radial congruence has none.
- **Time orientation.** Totum has no future of a spacetime. A ray is future directed because a component of `k`
  has a sign, written in the chart, and given. Inside `r < 2M` of Schwarzschild, `t` is not a time, so the sign is on
  `rdot`, and both radial families then have `rdot < 0`.
- **No end points.** The area theorem needs that the rays that make up a horizon have no future end. That is how an
  event horizon is made, so it is a range of the claim and not something that the prover shows. A theorem says that
  if `theta < 0` anywhere, a ray ends within `2 / |theta_0|`, and the range that no ray ends does the rest.

### 4. What is refused

- **Topology.** Compact, simply connected, a Cauchy surface, no closed timelike curves: none can be written
  with charts of coordinates. The Penrose theorem needs a non-compact Cauchy surface to turn a finite focal
  length into an incomplete spacetime. That step is not proved. The theorem proves what it can: no ray of the
  congruence goes on past `2 / |theta_0|` without a focal point, and in spherical symmetry the focal point is
  `r = 0`, where the curvature of Schwarzschild, `48 M^2 / r^6`, grows without limit. The docstring says how this reads
  against Penrose's, and does not call it his theorem.
- **A spacetime that one chart does not hold.** A claim is about the metric in a box of coordinates. It is true
  of the box and says nothing of what lies beyond. Two charts that have to be matched, with their
  transition maps, are not supported. If one chart covers the whole (Kruskal and Szekeres do for the
  maximal Schwarzschild), it is fine.
- **"Every spacetime".** No word is added for it. A claim for all metrics would need a type of metrics with a
  checker for it, and there is none. A theorem names its metric, or gives the form that the metric must have
  (`f(r)` in `-f dt^2 + dr^2 / f + r^2 d Omega^2`) with what is given about `f`.
- **A congruence that is not in spherical symmetry.** Kerr's trapped surfaces are not spheres and have no
  radial rays. They are not covered. Only the congruence as formulas (the first way above) could reach them
  later, and no leaf here depends on it.
- **A claim made true by a number that is only measured.** A proof for every case cannot hold `pi`, `G` or `hbar` as
  measured values. The leaves work in `G = c = 1`, or take the constants as unknowns, until
  [#271](https://github.com/tinyhumansai/totum/issues/271).

### 5. The claims that follow, each with its range

[#398](https://github.com/tinyhumansai/totum/issues/398) has the first three, and
[#399](https://github.com/tinyhumansai/totum/issues/399) the rest. Each is a derived law or a theorem in a new
program, `causal_structure`, and a range in `docs/specs/ranges.md` in the words of its docstring.

| Claim | Where it holds | What it needs |
| --- | --- | --- |
| Raychaudhuri for radial light in Schwarzschild: `theta' = -theta^2/2` | every event with `M > 0`, `r > 0`, either side of `2M`, rays that are radial | spherical symmetry; vacuum, so `R_kk = 0` |
| Focusing: if `theta_0 < 0`, `1/theta` rises at least at `1/2`, and reaches zero by `lambda_0 + 2/abs(theta_0)` | any `sigma^2 >= 0`, any `R_kk >= 0`, any start with `theta_0 < 0` | no twist; the null energy condition; "if the motion goes on" |
| Without the null energy condition, no focusing | a case with `R_kk < 0` along the ray | the theorem that the prover refuses the claim, and one that shows the rate failing |
| Both null expansions of a sphere are below zero | every `r < 2M` in Schwarzschild, every `r` between the horizons in Reissner and Nordstrom | `M > 0`, and `M^2 > Q^2` for the charged case; time orientation given |
| The inside of Reissner and Nordstrom, `r` below the inner horizon, is not trapped | every `r` below the inner horizon | the same range. This is how the charged hole escapes the theorem |
| A trapped sphere with the null energy condition: the outgoing rays focus by `2/abs(theta_0)` | the focusing claim with `theta_0` from the sphere | all of the above. The global half of Penrose's theorem is not proved |
| The area theorem: if `theta < 0` at a point of the generators of a horizon, they focus and leave it by `2/abs(theta_0)` | generators of a null surface that is given in the chart | the null energy condition; generators that have no future end |

`rotating_black_holes.edges_never_shrink` then has the area theorem in `from_=`, and the range text
of [#392](https://github.com/tinyhumansai/totum/issues/392) is replaced by that derivation. The collision
statement, that the area after is at least the sum before, also needs that the horizon after has every generator
that the horizon before had. That is a global range, and is written as one.

## What was decided against

- **A manifold library.** Atlases, transition maps, tensor fields and a topology, so that "every spacetime" can be a
  type. It is a large design, with a new thing for the checker to trust at each step, and it still has no way to
  prove a global theorem: the theorems that matter rest on topology, which a library of charts does not decide. It
  would give names to the claims and no proofs of them. The charts that the library already uses do the work.
- **A word for the whole spacetime, or for a theorem about every one.** Nothing could check it, and Totum
  would look as if it had shown what it had only said. An honest range is better than a type that hides one.
- **A congruence as a field, with PDEs.** Not needed: shear and twist are what neighbouring rays do, and
  one ray with an unknown start carries `theta` and its rate. When PDEs come
  ([#292](https://github.com/tinyhumansai/totum/issues/292)), a congruence as a field can be checked against this.
- **The singularity theorems in general.** The theorem of Hawking and Penrose needs conjugate points along any
  geodesic, an energy condition on every direction, and a chronology condition. That is beyond one chart. The epic
  leaves it out and says why in [#400](https://github.com/tinyhumansai/totum/issues/400).
- **A bound for `theta` and not for `1/theta`.** It would need a value at the focal point, and there is none.
- **Dropping the null energy condition, or the no-end-point range, so that the claim shows more.** A theorem
  that holds without them would be false. A law that breaks them is shown to fail, with a theorem.

## Consequences

- [#398](https://github.com/tinyhumansai/totum/issues/398) and
  [#399](https://github.com/tinyhumansai/totum/issues/399) have the claims, ranges and refusals above, and may not
  say more. The tests that [#398](https://github.com/tinyhumansai/totum/issues/398) names for focusing and for its refusal
  without the null energy condition are in the table.
- No new word of the language, and no change to the prover or the second checker. Everything here is `change`,
  `hits`, `show`, `joined` and core and derived laws. A word that is needed later gets its own change, with
  its part in `certificates.py`.
- A global range is not shown, so each claim that needs one says in `--evidence` that it is assumed.
  The audit of the coverage counts it as a premise.
- A reader can see where the line is: what Totum proves of a ray, and what it takes from the world.

## What it does not do

- It does not prove Penrose's theorem, the area theorem for an arbitrary spacetime, or any statement about
  incomplete geodesics in general. It proves focusing, and states the rest as ranges.
- It does not cover shear or twist for rays that are not radial, or a rotating hole.
- It does not derive Raychaudhuri's equation for every metric. It is a core law with its source, derived in the radial case.
