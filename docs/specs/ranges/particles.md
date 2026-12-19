---
description: Where the checked laws of particles, neutrino flight, and lepton decay hold.
---
# Particle ranges

These laws cover quarks, neutrino flight, and the decay of heavy leptons. The [range catalog](../ranges.md) describes how Totum checks their ranges. The conservation laws of `interactions` and `electroweak` have no narrower range: see [Laws with no narrower range: particles](../language/reasons/particles.md).

| Law | Program | Holds when |
| --- | --- | --- |
| `nothing_is_lost` | `neutrino_oscillation` | The kind is electron, muon, or tau, the distance is not below zero, and the energy is above zero. |
| `quarks_give_a_hadron_its_charge` | `particles` | The particle lists its quarks. |
| `quarks_give_a_hadron_its_baryon_number` | `particles` | The particle lists its quarks. |
| `lepton_lifetime` | `weak_force` | The lifetime is above zero, the child is lighter than the parent, and the share is above 0 and at most 1. |

## Laws that wait for a redesign

`z_boson_pairs` in `electroweak` is approximate "for particles much lighter" than the Z, but it takes only the weak spin, the charge, and the number of colours. It needs the mass of the particle as an argument, and a number for "much lighter" that its docstring does not give, before it can have a range.
