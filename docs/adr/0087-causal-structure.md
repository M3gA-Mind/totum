# 87. Causal structure along rays and in spherical symmetry

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

Raychaudhuri's equation gives a bound on how long a converging family of light rays can stay
regular. Penrose uses this focusing step for both families of null normals to a closed trapped
surface. Turning the bound into geodesic incompleteness requires a separate causal and topological
argument, including a noncompact Cauchy surface. The Hawking–Penrose theorem also uses hypotheses
on causality and curvature beyond the null focusing inequality. Hawking's area theorem uses
focusing to rule out negative expansion on a future horizon under additional causal hypotheses.
[Penrose, 1965](https://doi.org/10.1103/PhysRevLett.14.57),
[Hawking and Penrose, 1970](https://doi.org/10.1098/rspa.1970.0021),
[Wald, §9.2](https://press.uchicago.edu/ucp/books/book/chicago/G/bo5952261.html),
[Hawking and Ellis, chapters 4 and 8](https://www.cambridge.org/core/books/large-scale-structure-of-spacetime/573100C3129CB069B2488A40D562E2A9),
[Reall, §§4.10–4.12](https://www.damtp.cam.ac.uk/user/hsr1000/black_holes_lectures_2020.pdf),
[Hawking, 1971](https://doi.org/10.1103/PhysRevLett.26.1344).

Totum's existing proof words work with scalar formulas at one event or with rates along one
motion. The design uses those words for light rays and keeps the causal hypotheses visible.

## Decision

### Light cones and families of rays

Give a smooth four-dimensional Lorentzian metric in one coordinate patch, with signature
`(-,+,+,+)` and a chosen future orientation. A nonzero direction `k` is on the light cone
when `g(k, k) = 0`. Its future sign can be checked against a supplied future timelike direction
`u` by `g(k, u) < 0`. The time coordinate by itself need not distinguish future inside a hole.

A null congruence is a smooth family of null geodesics filling a patch before the rays cross.
Write a family by giving its tangent `k` as formulas in the chart, or by giving the geodesic
starts and their range. Use the chart's geodesic rates from
[#389](https://github.com/tinyhumansai/totum/issues/389) for each ray. A formula for `k` must
agree with those rates, with the null mass shell and with affine parametrization. A proof for
every admissible start then applies to every ray of the supplied family. The affine clock
`lam` has rate 1. Fix its normalization for the comparison of affine lengths.

The state along the ray can include expansion `theta` (relative change of transverse area),
shear `sigma` (distortion) and twist `omega` (rotation). In the scalar rate, `sigma2` and
`omega2` denote their squared norms on the two-dimensional transverse screen. Obtain them
from the supplied congruence when geometry is checked. In a comparison theorem they can be
unknowns along the motion with bounds in `throughout`. The optical rate in four dimensions is

```text
theta' = -theta^2 / 2 - sigma2 + omega2 - Rkk
Rkk = R_ab k^a k^b
```

Use the sourced Raychaudhuri identity as a geometric premise when the full tensor identity
is needed. In the radial Schwarzschild check, compute expansion from the metric and verify
its rate with `change` using the geodesic rates. For round spheres of areal radius `r > 0`,
the area is proportional to `r^2`, so `theta = 2 r' / r`. A radial spherical congruence has
zero shear and twist. The scalar comparison can also take nonzero shear as a supplied
nonnegative squared norm.

### The finite first hit

Use a regular unknown `q` whose value before the first zero is `1/theta`. On the negative
branch, differentiating that relation gives
`q' = 1/2 + q^2 (sigma2 - omega2 + Rkk)`. With twist zero and `Rkk >= 0`, the rate is at
least `1/2`. The curvature inequality is the null convergence condition along the ray.
Einstein's equation makes it follow from the null energy condition `T_ab k^a k^b >= 0`
since terms proportional to the metric vanish when contracted with `k` twice.

This program checks the scalar first hit with a fixed affine deadline. The starting value
`q0` is fixed, and the start has `q = q0 < 0` at `lam = lam0`. These values satisfy the
start conditions that a caller of the first-hit theorem must establish.

```python totum
q, lam = unknown("q"), unknown("lam")
q0, lam0 = unknown("q0"), unknown("lam0")
sigma2, ricci = unknown("sigma2"), unknown("ricci")


@theorem
def inverse_expansion_hits_zero():
    """The inverse expansion first reaches zero by the deadline if the motion continues."""
    return hits(
        q,
        [(q, 1 / 2 + q**2 * (sigma2 + ricci)), (lam, 1)],
        rising_by=1 / 2,
        clock=lam,
        deadline=lam0 - 2 * q0,
        throughout=[sigma2 >= 0, ricci >= 0],
    )
```

The certificate checks that `q` has a value at zero and gives a first zero at or before
`lam0 + 2 / abs(theta0)`, unless the motion ends first. To read this as `theta` tending to
minus infinity, the geometry must identify `q` with the reciprocal expansion up to that
endpoint. If the regular congruence ends before that, the bound excludes a regular
continuation through the deadline under the same hypotheses. A literal `1/theta` with finite `theta` cannot give a zero of the level.
[`hits`](../specs/first-hits.md) gives the deadline. [`settles`](0025-prove-that-something-settles.md)
gives approach to a finite limit within each positive margin and supplies no deadline.

The resulting optical statement bounds the length of the regular converging congruence.
The ray itself can continue through a caustic, where the ray family ceases to be regular.
It can also leave the chart before the deadline. Both facts matter when using focusing in
a claim about spacetime.

### Scope of claims beyond one event

- **Along one congruence.** Show what holds for each start in the stated range, for as long as
  the motion stays in its chart and obeys the hypotheses. Use the continuation condition in
  the first-hit result.
- **In spherical symmetry.** Use the radial and time coordinates of the symmetry reduction
  and the invariant areal radius. Show the signs of both future null expansions on a round
  sphere from their radial rates. A sphere is future trapped when both are strictly negative.
  These signs are unchanged by positive rescaling of either normal.
- **On a supplied horizon.** A smooth horizon generator with negative expansion would focus
  within the same bound. To infer nonnegative expansion, the range must ensure continuation
  as a horizon generator past the bound and exclude a focal point followed by a segment on
  the achronal horizon. Achronal means no two points of the horizon are joined by a timelike
  curve. State these causal premises explicitly. A comparison of total areas also needs a
  correspondence from earlier cross-sections to a later one along generators, with disjoint
  images for the different initial components of a merger.

Keep computable restrictions in the proof and law ranges. Record any geometric premises
outside the checker's vocabulary in the docstring and the range description, marking them
as assumed. A numeric check of area or expansion supplies no evidence for those premises.
[ADR 81](0081-state-core-laws-and-check-what-follows.md) governs derived law dependencies.

## What was decided against

- A general manifold library with chart transitions and topology would need proof rules for
  gluing charts, causal boundaries, and Cauchy surfaces. Those obligations are outside the
  scalar rate checker. A claim that requires more than one chart is outside this decision.
- Quantification over every spacetime would need a defined domain of metrics and a checker
  for its geometric and causal hypotheses. Use a given metric or a stated metric form with
  explicit conditions on its parameters and coordinates.
- A new field or PDE representation would require new checking rules. Supplying a tangent
  field as scalar formulas and checking the induced rates suffices for the claims below.
- Certifying a general singularity or area theorem would hide the global causal obligations
  described above. This includes claims about completeness, maximal extensions, the existence
  of an event horizon, and topology. A chart boundary or a focal point cannot certify any of
  these.

## Claims for the next changes

Use geometric units `G = c = 1`. In the charged case, `r_-` and `r_+` are the inner and
outer horizon radii.

| Issue | Claim | Range and premises |
| --- | --- | --- |
| [#398](https://github.com/tinyhumansai/totum/issues/398) | Radial Schwarzschild expansion obeys `theta' = -theta^2 / 2`. | `M > 0`, `r > 0`, radial affine null rays in a regular patch of the vacuum solution, with zero shear and twist. Cover each side of `2M`. A claim at the horizon requires a horizon-regular chart. |
| #398 | The negative inverse expansion reaches zero by the affine deadline. | `theta0 < 0`, zero twist, nonnegative squared shear and `Rkk >= 0` along the ray. The first zero is conditional on continuation of the inverse-expansion motion. |
| #398 | The focusing bound has a counterexample if the curvature restriction is dropped. | In the scalar equation with shear and twist zero, `theta = -1` and `Rkk = -1/2` solve the rate equation with `q = -1` forever. Other negative curvature terms can still allow focusing. |
| #398 | The negative flux used for evaporation is outside the classical area law's range. | A specified effective stress tensor with a negative null contraction on the relevant horizon generator. Use the flux evidence from [#395](https://github.com/tinyhumansai/totum/issues/395) if it supplies that contraction. A temperature or radiation spectrum on a fixed background alone does not establish it. |
| [#399](https://github.com/tinyhumansai/totum/issues/399) | Schwarzschild spheres in `0 < r < 2M` are future trapped. Subextremal Reissner–Nordström spheres are trapped in `r_- < r < r_+` and are untrapped in `0 < r < r_-`. | `M > 0`, `0 < abs(Q) < M` in the charged case, and the future black-hole patch with its time orientation supplied. The strict intervals exclude the horizons. The sign test conveys no conclusion about completeness. |
| #399 | Null normals from a trapped sphere satisfy the focusing bound, in particular the outgoing family. | Both initial expansions are negative, with the same congruence, curvature and continuation conditions as in #398. This is the spherical focusing step in Penrose's argument. |
| #399 | Expansion on a supplied future horizon is nonnegative and its transported area element cannot decrease. | Smooth affine generators with zero twist and null convergence, continuation past the prospective focal deadline and the causal restriction on focal points stated above. To derive `rotating_black_holes.edges_never_shrink`, also supply the generator-to-cut comparison and its range. Radial Schwarzschild calculations alone cannot establish the rotating merger claim. |

## Further decisions from the earlier record

An earlier record of the same issue, written on the gravity epic branch, was merged into this
one. It decided the following, which the sections above do not state.

- **One ray with an unknown start stands for the family.** Totum never holds a congruence as a
  field or a manifold. What is shown for every start in a range is shown for every ray of the
  family, which is the form `lasts` and `hits` already have, and needs no PDE
  ([#292](https://github.com/tinyhumansai/totum/issues/292)). Its area is never written: `theta`
  is the rate of the logarithm of the area, so `pi` does not enter.
- **The claim is on `1/theta`, never on `theta`.** At a focal point `theta` goes to minus
  infinity and nothing in Totum is an infinite value. A bound on `theta` would need a value
  there.
- **The affine scale has no unit.** Giving `k` another scale `c` turns `lam` into `c lam` and
  `theta0` into `theta0 / c`. A theorem states that the product `theta0 lam` does not change, so
  that `2 / abs(theta0)` means the same in every scale.
- **Time orientation inside `r < 2M`.** There `t` is not a time, so the future sign is put on
  `rdot` in the chart, and both radial families have `rdot < 0`.
- **Raychaudhuri's equation for any metric is a core law** with its source (Wald, section 9.2;
  Hawking and Ellis, section 4.1) and its range. It is derived, not stated, in the radial case.
  Deriving it for any congruence needs the commutator of the Riemann tensor, and is not done.
- **Not covered:** Kerr's trapped surfaces, which are not spheres and have no radial rays; and
  any claim that needs `pi`, `G` or `hbar` as measured values in a proof for every case
  ([#271](https://github.com/tinyhumansai/totum/issues/271)). The leaves work in `G = c = 1`.
- **Decided against:** dropping the null energy condition or the no-end-point range so that a
  claim shows more. A theorem that holds without them would be false, and a law that breaks them
  is shown to fail by a theorem. A word for "every spacetime" was also refused, since nothing
  could check it and Totum would seem to have shown what it only said.
- **Measured before deciding (2026-12-19).** For radial light with `theta = 2 rdot / r` and
  `rdot' = 0`, the prover shows `theta' == -theta^2 / 2` and the second checker passes it. For
  `q' = 1/2 + q^2 (s + k)` with `s >= 0` and `k >= 0` throughout, `hits` shows that `q` reaches
  zero by `lam0 - 2 q0`. Without `k >= 0` the prover refuses with
  `'q' may rise more slowly than '1/2'`.

## Consequences

The planned [world map entry](../specs/world/gaps.md#planned-programs) records
`causal_structure` before implementation. The implementation changes add the program
docstrings used by the site, enforce computable ranges and record each law's range in
[Shortcuts and ranges](../specs/ranges.md), with cases inside and outside. The first-hit
example uses the existing language and independent checker.

## Global argument for Penrose's theorem

The [#562](https://github.com/tinyhumansai/totum/issues/562) extension uses
[Reall, §4.12](https://www.damtp.cam.ac.uk/user/hsr1000/black_holes_lectures_2020.pdf)
for the geometry of the future boundary and its Cauchy projection. It represents
global properties by propositions with values 0 and 1. For example, the
continuation proposition says every normalized future null normal exists up to
a common finite affine span in the whole spacetime. A local chart exit supplies
no value for this proposition. The boundary is the boundary of the chronological
future of the same trapped surface whose normals are used in the motion.

The scalar checker proves the contradiction from separate geometric lemmas.
Continuation and coverage by the compact normal image imply compactness of the
boundary. Projection of a compact boundary onto the connected Cauchy slice is
compact and, by achronality and invariance of domain, open. The nonempty image
would be the entire slice. A slice given to be noncompact therefore forces an
uncovered boundary point under full continuation. Its normal segment, supplied
by global hyperbolicity, extends strictly past the span and has no focal point
through it. That makes the reciprocal expansion regular through the deadline
under the very hypothesis being ruled out. The joined proof reaches a first hit
and rules out full continuation. Normalizing the initial expansion to `-1` in both
directions preserves compactness of the normal bundle and gives the common affine
deadline `2`, including for nonspherical surfaces. The existing reciprocal rate
allows nonzero shear.

The geometric lemmas are documented premises. This keeps the proof usable with
the existing independent checker and avoids treating a finite causal graph as a
smooth spacetime. Deriving those premises from an atlas would require the manifold
and topology rules discussed above.
