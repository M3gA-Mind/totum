---
description: Where the checked laws of effusion, reaction kinetics, barriers and catalysts apply.
---

# Ranges of rates in chemistry

The [range catalog](../ranges.md) describes how Totum checks these ranges. The rules here cover
effusion, reaction kinetics, energy barriers, and how enzymes and catalysts change rates.

The Brusselator model gives a periodic orbit at A = 1 and B = 11/5, and a local Hopf
bifurcation at A = 1 and B = 2. The finite-run `swing` function reports simulated extrema.
See [the return-map proof](../rounds.md#a-return-map-on-a-section).

| Law | Program | Holds when |
| --- | --- | --- |
| `maxwell_mean_speed` | `effusion` | Molecular mass, mean speed, outward flux, number density, and thermal scale are positive. |
| `flux_to_a_hole` | `effusion` | Molecular mass, mean speed, outward flux, number density, and thermal scale are positive. |
| `effusive_flux` | `effusion` | Molecular mass, mean speed, outward flux, number density, and thermal scale are positive. |
| `graham` | `effusion` | Both gases have positive masses, mean speeds and fluxes at one positive density and thermal scale. |
| `mass_action_loss` | `kinetics` | The concentration product is nonnegative and the rate constant positive. |
| `zero_order_integral` | `kinetics` | Concentration and elapsed time are nonnegative and the rate constant positive. |
| `first_order_integral` | `kinetics` | Concentration, rate constant and exponential factor are positive and time is nonnegative. |
| `second_order_integral` | `kinetics` | Concentration and rate constant are positive, time nonnegative, and the reciprocal is 1/C. |
| `third_order_integral` | `kinetics` | Concentration and rate constant are positive, time nonnegative, and the reciprocal is 1/C. |
| `pseudo_first_order_integral` | `kinetics` | Concentration, rate constant, exponential factor and fixed partner are positive, with nonnegative time. |
| `binding_balance` | `catalysts` | Relative activities are nonnegative and both active fractions lie between zero and one. |
| `binding_total` | `catalysts` | Relative activities are nonnegative and both active fractions lie between zero and one. |
| `inhibited_rate` | `catalysts` | Relative activities are nonnegative and both active fractions lie between zero and one. |
| `competitive_inhibition` | `catalysts` | Substrate and inhibitor activities are nonnegative and both active fractions lie in [0, 1]. |
| `pure_noncompetitive_inhibition` | `catalysts` | Substrate and inhibitor activities are nonnegative and both active fractions lie in [0, 1]. |
| `hill_occupancy` | `catalysts` | Activity is nonnegative and the free and bound fractions lie in [0, 1]. |
| `lineweaver_burk` | `catalysts` | Activity and relative rate are positive with their reciprocals, and the fractions lie in [0, 1]. |
| `eyring` | `barriers` | The barrier is over ten times the thermal energy, so few molecules are at the top. |
| `diffusion_limit` | `barriers` | At least one of the two is uncharged, so nothing pulls them together or pushes them apart. |
| `no_faster_than_meeting` | `catalysts` | At least one of the two is uncharged, so nothing pulls them together or pushes them apart. |
