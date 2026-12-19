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
