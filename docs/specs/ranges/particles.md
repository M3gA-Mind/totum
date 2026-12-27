---
description: Where the checked laws of particles, neutrino flight, and lepton decay hold.
---
# Particle ranges

These laws cover quarks, neutrino flight, and the decay of heavy leptons. The [range catalog](../ranges.md) describes how Totum checks their ranges. The conservation laws of `interactions` and `electroweak` have no narrower range: see [Laws with no narrower range: particles](../language/reasons/particles.md).

| Law | Program | Holds when |
| --- | --- | --- |
| `z_boson_pairs` | `electroweak` | The fermion mass is nonnegative and at most one twenty-fifth of the Z mass. |
| `nothing_is_lost` | `neutrino_oscillation` | The kind is electron, muon, or tau, the distance is not below zero, and the energy is above zero. |
| `antiparticles_freeze_out_by_the_square_of_the_fugacity` | `hadrons` | The hadron is listed, and the four fugacities are exact numbers above zero. |
| `quarks_give_a_hadron_its_charge` | `particles` | The particle lists its quarks. |
| `quarks_give_a_hadron_its_baryon_number` | `particles` | The particle lists its quarks. |
| `lepton_lifetime` | `weak_force` | The lifetime is above zero, the child is lighter than the parent, and the share is above 0 and at most 1. |
| `mass_from_the_scale` | `axions` | The mass and the scale are above zero. |
| `photon_coupling` | `axions` | The scale is above zero, and the ratio of the anomalies is not below zero. |

At one twenty-fifth of the Z mass, the axial tree-level width is over 99% of its massless value. The vector width is between the axial fraction and 100%, so any mixture of the two has a mass correction below 1%. The law still compares the supplied width to the prediction with the original 2% tolerance. [Baur et al., Eq. (A2)](https://arxiv.org/pdf/hep-ph/0108274#page=21)
