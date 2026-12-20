---
description: Where the checked laws of gravity apply and what the null focusing proof assumes.
---

# Ranges for gravity

The [range catalog](../ranges.md) describes how Totum checks these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `schwarzschild_metric` | `curved_spacetime` | Radius is positive and strictly greater than twice the mass. |
| `gravity_slows_time` | `curved_spacetime` | The clock is at a positive distance strictly beyond the Schwarzschild radius. |
| `light_bends` | `curved_spacetime` | Light passes over 1000 times further out than pull / c^2. |
| `schwarzschild_null_ray` | `curved_spacetime` | The turn is outside the horizon and the inverse radius u is in (0, 1]. |
| `shapiro_time_density` | `curved_spacetime` | The mass is nonnegative, the turn is outside the photon sphere, and 0 < u < 1. |
| `shapiro_time_excess` | `curved_spacetime` | The mass is nonnegative, the turn is outside the photon sphere, and both endpoints are beyond the turn. |
| `orbits_turn` | `curved_spacetime` | The closest point of the orbit is over 1000 times further out than pull / c^2. |
| `null_raychaudhuri` | `causal_structure` | The squared shear and twist norms are both nonnegative. |
| `hawking_null_stress` | `causal_structure` | The radius is positive, the mass rate is negative, and the advanced-time rate is positive. |
| `integrated_horizon_focusing_bound` | `causal_structure` | Both cut areas and the finite focusing margin are positive. |
| `transported_horizon_area_never_shrinks` | `causal_structure` | Both cut areas and the margin are positive. If area fell, the margin is at most the loss. |

## Null focusing

The radial Schwarzschild proof uses the ingoing Eddington–Finkelstein chart at positive mass
and radius, away from the polar axis. It includes the future horizon. Spherical radial rays
have zero shear and twist.

The [first hit](../first-hits.md) starts with negative expansion and requires zero twist,
nonnegative squared shear and nonnegative null Ricci curvature throughout. Under Einstein's
equation the null energy condition gives the curvature sign. The affine deadline is
conditional on continuation of the reciprocal-expansion motion. The scalar example with
`theta = -1` and `Rkk = -1/2` stays at reciprocal expansion `-1` for all affine times.

The negative Hawking flux uses the effective ingoing Vaidya stress near a slowly evaporating
spherical horizon in the s-wave approximation. Its contraction on outgoing radial light
is negative, so the classical area law's null energy premise fails in this model.
[Matsuo, §2.2](https://doi.org/10.1007/JHEP12(2023)050)

For future-directed radial normals, both expansions are negative at `0 < r < 2M` in
Schwarzschild with `M > 0`, and at `r_- < r < r_+` in Reissner–Nordström with
`0 < |Q| < M`. Below `r_-` the outgoing expansion is positive. The strict intervals
exclude the horizons. In the maximal charged extension the inner horizon is a Cauchy
horizon, so the global hyperbolicity premise of Penrose's incompleteness theorem fails
even though trapped spheres exist between the horizons.

From either family of normals of a trapped sphere, the spherical Penrose focusing step
has affine deadline `2 / abs(theta0)`. The regular family ends by the deadline under the
conditions above. A ray may continue through a caustic.

## Future null incompleteness

`use("causal_structure")` checks
`penrose_trapped_sphere_implies_future_null_incompleteness` and
`penrose_trapped_surface_implies_future_null_incompleteness`. Both take a smooth,
connected, time-oriented, globally hyperbolic four-dimensional spacetime with a
noncompact Cauchy surface, a nonempty compact spacelike two-surface without
boundary, and null convergence. Both normalized future null expansions must be
strictly negative everywhere on the trapped surface. Rescaling each tangent to
initial expansion `-1` preserves compactness of the normalized normal bundle and
gives a common affine deadline of `2`. The nonspherical proof allows nonzero
squared shear and uses the twist-free rate along the normal congruence.

The global premises concern the boundary of the chronological future of the trapped
surface. Global hyperbolicity identifies it with the causal future minus the
chronological future and supplies normal segments from the surface. A focal point
strictly before an endpoint puts that endpoint inside the chronological future.
If every normal reached the common span, their bounded-parameter image would be
compact. If it covered the closed boundary, that boundary would be compact too.
A timelike projection of the achronal boundary onto the Cauchy surface is
continuous, injective and open. Compactness would also make its image closed.
The nonempty image would then be the entire connected slice, contradicting its
noncompactness.

The certificate checks those implications and joins them to the first hit. Under
full continuation, an uncovered point would lie on a boundary segment extending
past the span. Its focal-free segment through the span supplies the continuation
needed by the reciprocal-expansion proof, which forces a focal point there. Hence
some future null normal has maximal affine length at most the span in the supplied
spacetime.
The cited geometric lemmas are inputs to the model. It checks no atlas, causal
diagram, or maximal extension of a metric. See
[Reall, §4.12](https://www.damtp.cam.ac.uk/user/hsr1000/black_holes_lectures_2020.pdf)
and [Galloway, Proposition 1.21 and Theorem 3.1](https://www.math.miami.edu/~galloway/Cop.pdf).

## Horizon area

Assume smooth affine generators of an achronal future horizon with zero twist and the
null energy condition under Einstein's equation. Achronality means that no two points
on the horizon can be joined by a timelike curve. The generators have no future end
points and must continue through the prospective affine focusing interval as horizon
generators. A focal point followed by a segment on the same achronal horizon is excluded.
At any point with `theta < 0`, a lookahead of `-2/theta` would force just such a
focal point. Therefore `theta >= 0` and the local area density has rate `theta * J >= 0`.

With these assumptions, the checked finite focusing deadline implies
`theta > -2/L` when the congruence stays regular through an affine lookahead `L`. On
the strip between cuts, the area density `J` has rate `theta * J`. Integrating the
bound gives `carried - early > -margin`, where `margin` is twice the integral of `J`
over the strip divided by `L`. If the carried area fell, choose `L` large enough
that the margin is at most the supposed loss. The two inequalities are incompatible.

The finite focusing step and the comparisons of scalar areas are certified. The
integration over the supplied generator strip and the causal premises are geometric
inputs. The late cut is at or to the future along each transported generator. For a
merger, the images of the early components must be disjoint subsets of
the late cut. Newly entering generators can add area. Use
`edges_never_shrink(early_area, carried_area, late_area, margin)` with the same
normalization throughout. Settled Kerr masses and turns give the two total areas with
`area_over_8pi` at positive mass and `abs(turn) <= mass`. The declared law takes
exact scalars or symbolic formulas. Generic numeric Kerr roots carry bounds, so the
GW150914 check compares the bounded totals directly. The transported area and the
focusing margin require separate geometric inputs.
[Reall, §§4.9–4.11](https://www.damtp.cam.ac.uk/user/hsr1000/black_holes_lectures_2020.pdf)

## Blackbody evaporation

For a nonrotating hole of positive mass, the Schwarzschild Hawking temperature falls as
the inverse of the mass. The lifetime calculation treats the horizon as a blackbody
radiating into vacuum with no accretion. In this model, horizon area times the fourth
power of temperature is proportional to the inverse mass squared. The mass cubed
then falls at a constant rate, giving the lifetime
`5120 pi G^2 M^3 / (hbar c^4)`. The model omits exterior scattering, other particle
species and the breakdown of the semiclassical description near the endpoint.
