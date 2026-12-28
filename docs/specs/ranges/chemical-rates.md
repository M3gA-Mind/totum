---
description: Where the checked laws of effusion, reaction kinetics, barriers and catalysts apply.
---

# Ranges of rates in chemistry

The [range catalog](../ranges.md) describes how Totum checks these ranges. The rules here cover
effusion, reaction and electrode kinetics, energy barriers, and how enzymes and catalysts change rates.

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
| `rrkm` | `barriers` | The open channels are not below zero and the density of levels is above zero, per joule. |
| `diffusion_limit` | `barriers` | At least one of the two is uncharged, so nothing pulls them together or pushes them apart. |
| `no_faster_than_meeting` | `catalysts` | At least one of the two is uncharged, so nothing pulls them together or pushes them apart. |

## Electrode kinetics

The current model uses one elementary electron transfer at fixed positive surface activities.
The current scale includes the cathodic exponential factor. The bias is measured from the
standard potential. At a positive temperature the unique zero of current gives the same
one-electron Nernst voltage as `electrochemistry.cell_voltage`.

| Law | Program | Holds when |
| --- | --- | --- |
| `butler_volmer` | `electrode_kinetics` | The current scale, surface activities and exponential bias are positive. |
| `nernst_zero_current` | `electrode_kinetics` | The current scale, surface activities and exponential bias are positive. |
| `current_at_balance` | `electrode_kinetics` | The positive activities balance at the given bias, with a positive scale. |
| `anodic_tafel` | `electrode_kinetics` | The positive cathodic branch is at most one hundredth of the anodic branch. |
| `cathodic_tafel` | `electrode_kinetics` | The positive anodic branch is at most one hundredth of the cathodic branch. |
| `limiting_tafel_slope` | `electrode_kinetics` | Temperature is positive and the directional transfer coefficient is between zero and one. |
| `marcus_surface` | `electrode_kinetics` | The reorganization free energy is positive. |
| `marcus_crossing` | `electrode_kinetics` | The reorganization free energy is positive. |
| `marcus_activation` | `electrode_kinetics` | The reorganization free energy is positive. |
| `marcus_inverted` | `electrode_kinetics` | At positive λ, both normalized driving energies are below -1 and strictly ordered. |
| `bell_evans_polanyi` | `electrode_kinetics` | The absolute driving energy is at most one fifth of the positive reorganization energy. |
| `bronsted` | `electrode_kinetics` | The acidity change expressed in energy units is at most one fifth of positive λ. |
| `hammond_endergonic` | `electrode_kinetics` | The endergonic driving energy is positive and no larger than the positive λ. |
| `hammond_exergonic` | `electrode_kinetics` | The exergonic driving energy is negative and no smaller than minus the positive λ. |

The Tafel current bounds are relative to the retained branch. The limiting slope is
RT ln(10)/(F times the directional transfer coefficient). The two linear Marcus limits
keep the exact quadratic correction. The Marcus surfaces have equal curvature and weak coupling. The Brønsted relation uses fixed temperature and rate prefactor. The Bell–Evans–Polanyi line underestimates the
barrier by at most λ/100. In the Brønsted line, RT ln(10) times the error in log10(k/k0)
has the same bound. These are model bounds with universal certificates.

## Excited-state decay

| Law | Program | Holds when |
| --- | --- | --- |
| `kasha_rule` | `glowing_molecules` | The lowest rung has positive fluorescence yield. Over upper rungs, total exit rate divided by downward rate sums to at most 1/2, and photon rate divided by downward rate sums to at most 1/200 of the lowest rung's fluorescence yield. |
| `el_sayed_rule` | `glowing_molecules` | The indicated singlet rung has a positive same-orbital triplet crossing rate and its orbital-changing triplet crossing rate is at least ten times as large. |
| `forster_transfer` | `glowing_molecules` | The Foerster radius and the distance are above zero, and the efficiency is from 0 to 1. |
| `exchange_transfer_falls_off_exponentially` | `glowing_molecules` | The strength and the sum of the radii are above zero, and the separation is above zero and no more than a nanometre, where the orbitals still reach. |
| `franck_condon_factor` | `glowing_molecules` | The Huang-Rhys factor is a number from 0, and the quanta a whole number from 0. |
