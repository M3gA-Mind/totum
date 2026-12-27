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
| `light_bends_by_gamma` | `curved_spacetime` | Light passes over 1000 times further out than pull / c^2. |
| `orbits_turn_by_gamma_and_beta` | `curved_spacetime` | The closest point of the orbit is over 1000 times further out than pull / c^2. |
| `null_raychaudhuri` | `causal_structure` | The squared shear and twist norms are both nonnegative. |
| `hawking_null_stress` | `causal_structure` | The radius is positive, the mass rate is negative, and the advanced-time rate is positive. |
| `integrated_horizon_focusing_bound` | `causal_structure` | Both cut areas and the finite focusing margin are positive. |
| `transported_horizon_area_never_shrinks` | `causal_structure` | Both cut areas and the margin are positive. If area fell, the margin is at most the loss. |
| `background_spectrum` | `gravitational_waves` | The frequency and the expansion rate are above zero, and the share and the strain are not below zero. |
| `memory_sits_on_the_sky` | `gravitational_waves` | Two views of one pair on a nearly circular orbit, from the same distance. |
| `memory_builds_as_the_meeting_nears` | `gravitational_waves` | A pair still spiralling in, seen twice, with less time left to the meeting at the second. |
| `vanishing_love_numbers` | `linear_gravity` | The hole does not spin, and the degree is a whole number from 2. |
| `komar_mass` | `einstein_equations` | A radius above zero where clocks at rest tick, A above zero, and r is a distance, F above zero: a static region of the metric. This is checked at r alone, so it does not tell the outside of every horizon from a static region within an inner one. |

## Linearised curvature

`linear_gravity` gives coefficients at ε = 0 for a symmetric ripple of the Minkowski
metric in Cartesian coordinates with G = c = 1. Curvature needs two continuous derivatives
and the Bianchi identity needs three. The identity holds in any gauge. The coefficients are
exact at ε = 0 and provide no finite-ε error bound.

The linear Riemann tensor equals the textbook second-derivative formula in all 256 entries,
and is antisymmetric in each pair and invariant under pair exchange. The exact tensor of
`Curvature` has the same symmetries: the proof reduces each entry to zero or plus or minus one
of 21 independent entries, on the negative-determinant domain containing ε = 0.

Three comparisons with the exact curvature are checked, and one is not.

- **Riemann in 21 entries of `Curvature` itself.** In the 21 independent entries,
  `first_order` of the formula that `Curvature(...).riemann` builds has value 0 and a
  coefficient of ε equal to `linear_curvature`'s. The exact inverse metric has the Minkowski
  value at ε = 0. The other 235 entries are not compared with `first_order` of their own
  formulas. They follow from the 21 and the exact symmetries, by an argument that Totum does not
  check.
- **Riemann in all 256 entries of the factored construction.** `Curvature` also has a
  factored form, `Curvature.values_and_first_coefficients(metric, event, eps)`. It runs the same
  functions on pairs of a value at ε = 0 and a coefficient of ε, and the checker replays the
  sum and product rules on each pair. In all 256 Riemann entries, the pair has value 0 and the
  coefficient of `linear_curvature`. In the 21 entries it equals `first_order` of the entry of
  `Curvature`.
- **Ricci, scalar and Einstein, in the factored construction.** Every Ricci and Einstein
  coefficient and the scalar coefficient equal those of `linear_curvature`. The factored
  trace term uses the flat metric.
- **Not checked: that those contraction pairs are the first-order parts of `Curvature`.** Nothing
  compares them with `first_order` of `Curvature(...).ricci`, `.scalar` or `.einstein`. They are
  built by the same code, but the identity is not a theorem. A direct proof of one exact Ricci
  entry for all ten arbitrary fields took about 150 seconds with its setup, so the ten entries,
  the scalar and the Einstein tensor are not compared directly. A test compares them for one
  closed-form diagonal ripple.

The divergence of the first-order Einstein tensor vanishes.

## Linearised gauge and waves

`linear_gravity.gauge_ripple(xi)` symmetrizes the derivative of four covariant coordinate-shift
fields in the Cartesian Minkowski chart. If the fields have three continuous derivatives, every
first-order Riemann component vanishes. A smooth profile of `t - k z` obeys `k ∂ₜ + ∂_z = 0`,
so for `k ≠ 0` it travels along the z axis at the signed coordinate speed `1/k`. The theorem
holds for an unknown `k`, so its first-order curvature is zero at every speed.
[Eddington, 1922](https://doi.org/10.1098/rspa.1922.0085)

Trace reversal subtracts half the flat trace times the flat metric from a twice continuously
differentiable ripple. Write `D_b = ∂^a h̄_ab` for the divergence of the trace-reversed ripple and
`□ = -∂ₜ² + ∂ₓ² + ∂ᵧ² + ∂𝓏²` in units with `G = c = 1`. What Totum checks for every ripple is
the identity `2 G¹_ab + □h̄_ab = ∂_a D_b + ∂_b D_a - η_ab ∂^c D_c`
(`einstein_tensor_and_wave_operator_differ_by_divergence_terms`), and the law
`D_b → D_b - □ξ_b` for the divergence after subtracting the gauge ripple of `ξ`
(`the_gauge_change_shifts_the_divergence_by_box_xi`).

The Lorenz reduction uses vanishing first derivatives of `D_b` at the event.
Each claim takes the derivatives that enter its component. These premises hold
when `D_b` vanishes on a neighborhood. Totum proves
`G¹_ab = -□h̄_ab/2` and, given the first-order field equation with source `T`,
`□h̄_ab = -16πT_ab`. In vacuum this gives `□h̄ = 0`. The characteristic speed is
the metric's light speed. The gauge theorem assumes a supplied shift satisfying
`□ξ_b = D_b` at the event and proves zero divergence of the shifted ripple there.
Totum does not show such a shift exists.
A C² shift whose transport residual has vanishing first derivatives at the event
gives a gauge ripple that satisfies the same transport equation there.

`linear_gravity.lorenz_wave_operator(h, event)` returns `□h̄` when the current
premises show that the divergence and its first derivatives vanish at the event.

The matter equation is checked in full for constant dust at rest, `h = diag(-ρx²/2, …)`. It is in
Lorenz gauge, its real Einstein tensor equals the scaled dust stress in all sixteen components,
and its wave operator `□h̄` equals `-16πT`. The perfect-fluid check uses density and pressure
scaled by `8π`, as required by `matter_tells_space_how_to_curve`.
[Carroll, Spacetime and Geometry, §§7.1–7.2 and 7.5](https://pierre.ag.gerard.web.ulb.be/textbooks/books/Carroll_GR.pdf#page=287)

## Vacuum plane waves

`linear_gravity.vacuum_plane_wave(amplitude, wave_vector)` takes a symmetric
trace-reversed amplitude and a four-component covector with constant exact real
entries. In the Cartesian Minkowski chart with c = 1, the Lorenz condition is
`k^a A_ab = 0`. The vacuum condition for nonzero amplitude requires a null
covector, so the phase speed is one. A zero covector gives a constant ripple.
The four Lorenz constraints and four residual gauge freedoms leave two physical
polarizations for every nonzero null covector.

The Brinkmann pull-back holds to first order in wave strength for any C³
profile F, with Brinkmann shape ε F″/2. The local chart is regular near ε = 0
at each event. The free-fall ring theorem uses a C² plus profile, infinitesimal
separations, and the initial data of the coordinate-rest congruence. The axial
fractional changes relative to the unperturbed ring are F/2 and −F/2 at first
order. These are exact coefficients at ε = 0.

## Source moments and quadrupole radiation

`linear_gravity` checks the pointwise mass, dipole and tensor virial balances for any
symmetric contravariant stress tensor with two continuous derivatives in Cartesian Minkowski
coordinates with c = 1. The conservation residual is `C^b = ∂_a T^ab`. To obtain the integrated
statements, require C = 0 throughout a fixed spatial box and T = 0 on its boundary throughout
the time interval. The fluxes, including the time derivative of the mass flux, then vanish on the
faces. Integrating gives constant total mass, zero mass-dipole acceleration and
`d²/dt² ∫x^i x^j T^00 = 2 ∫T^ij`. Totum checks the pointwise identities with the residuals
present. The arbitrary-field box integration and derivative premises are outside its current
integral and `given` rules. These results concern the linearised source, before accounting for
energy carried away by the waves.
[Maggiore, Gravitational Waves, vol. 1, chapter 3](https://academic.oup.com/book/41655/chapter-abstract/353713409)

`gravitational_waves.power_from_shape` uses the leading quadrupole power of an isolated,
slow source in weak gravity. Give six second mass moments with three time derivatives. The six
moments alone cannot establish the physical range. Conservation removes the mass monopole and
dipole as radiation terms at this order. The formula for the power uses the retarded field and
its energy flux, which are outside the moment proofs.
[Einstein, Über Gravitationswellen (1918)](https://echo.mpiwg-berlin.mpg.de/MPIWG:8HSP60BU)

`gravitational_waves.orbits_shrink` is a core law taken from Peters for a bound binary in weak
gravity with slow motion throughout the orbit. The period guard requires one orbit to take over
10,000 times G M / c^3. The Hulse–Taylor system exercises the law in range and the fast pair of
30-solar-mass black holes exercises the refusal outside it.
[Peters, Gravitational Radiation and the Motion of Two Point Masses (1964)](https://doi.org/10.1103/PhysRev.136.B1224)

## Metric pull-back

Metric pull-back uses one distinct real unknown per new coordinate and the domain conditions for the map and metric. Schwarzschild and ingoing Eddington–Finkelstein agree for `M > 0`, `r > 0`, `-1 < u < 1`, and either side of `r = 2M`. The ingoing chart is regular on the future horizon, where the Kretschmann scalar is `3/(4M^4)`. At fixed positive mass the scalar exceeds any positive bound `B` for `r < 1` and `r < 48 M^2/B`. The plane-wave charts overlap wherever `sin(u)` is nonzero. The first squared Rosen scale approaches zero at `u = 0`, where the Brinkmann metric still has constant Riemann entries and determinant −1.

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

## Stationary Killing horizons

The general check in `stationary_horizons` takes a smooth metric of (r, u) in a
regular chart with cyclic time and azimuth. The caller supplies the clock
normalization. On the candidate horizon the lowered generator must be a nonzero
multiple of dr and the cut must be spacelike. Constancy can be checked over a
patch by proving a single surface gravity for all values of u in the patch.

Kerr–Newman uses a regular ingoing chart at the outer radius R > 0, with
a² + Q² < R² and -1 < u < 1, and the time translation normalized at infinity.
The charged first law varies the radius, spin parameter, and charge independently
within that family.

## Blackbody evaporation

For a nonrotating hole of positive mass, the Schwarzschild Hawking temperature falls as
the inverse of the mass. The lifetime calculation treats the horizon as a blackbody
radiating into vacuum with no accretion. In this model, horizon area times the fourth
power of temperature is proportional to the inverse mass squared. The mass cubed
then falls at a constant rate, giving the lifetime
`5120 pi G^2 M^3 / (hbar c^4)`. The model omits exterior scattering, other particle
species and the breakdown of the semiclassical description near the endpoint.

## Bounded vacuum evolution

`use("kasner_evolution").check_expansion(s, nodes)` checks an expanding axisymmetric
Kasner evolution on a periodic three-torus. The time coordinate is proper time, with
unit lapse and zero shift. The initial scale factors are one and the exact initial
directional rates are `(-s/3, 2s/3, 2s/3)`, with `s > 0`. Homogeneity makes the
momentum constraints vanish and leaves no spatial derivatives or spatial boundary data.
The spatial scale factors of the reference solution are powers of `1 + st` with
exponents `(-1/3, 2/3, 2/3)`.
[Kasner solution and exponent relations](https://pure.mpg.de/rest/items/item_468321_2/component/file_622550/content#page=6)

Each input node gives time, the sum `S` of the directional logarithmic rates, and the
difference `D = Hy - Hx`. Give two or more nodes, with positive `S` and `D` at each
node and strictly increasing times starting at zero. Inputs are exact rationals.
The code connects successive values of each rate by straight lines. It bounds the
absolute residuals `S' + S²` and `D' + SD` and the absolute Hamiltonian constraint
`G_tt = (S² - D²)/3` over every step, including one-sided limits at nodes. For the diagonal
metric, the spatial Ricci components divided by the corresponding metric components
are `Hi' + S Hi`. Their sum and transverse-minus-longitudinal difference give the two
residuals. Each residual or constraint on a step is a quadratic in the fractional
step time. Its three Bernstein coefficients bound it because the weights
`(1-u)², 2u(1-u), u²` are nonnegative and sum to one for `0 <= u <= 1`.

The comparison observable is the final transverse expansion `Hy = (S + D)/3`.
The exact trace flow over a step of length `h` is `F(v) = v/(1 + hv)`. Two positive
starting values differ after the step by their original difference divided by
`(1 + hv)(1 + hw)`, so errors cannot grow under this flow. The numerical next
trace differs from the Euler prediction by `h abs(S' + S_left²)`. The Euler prediction
differs from the exact flow starting at that same node by at most `h² S_left³`.
Summing both contributions and the initial trace mismatch bounds the final trace
error. The observable error is at most two thirds of that sum plus the uniform
Hamiltonian bound divided by the final numerical `S + D`. The latter term follows
from factoring `S² - D²`; it accounts for departing from the constrained branch.
The shear residual is reported for auditing the evolution; the observable uses the
constraint directly to control its shear contribution.

For the single Euler step from `(0, 1, 1)` to `(1/4, 3/4, 3/4)`, the trace and shear
residual bounds are both `7/16`, the Hamiltonian bound is zero, and the expansion
`1/2` has error at most `1/24`. The exact expansion at the same proper time is
`8/15`. This check applies to the stated time reconstruction, symmetry and branch.
Spatially varying evolutions, binary waveforms and horizon transport require other
checks.
