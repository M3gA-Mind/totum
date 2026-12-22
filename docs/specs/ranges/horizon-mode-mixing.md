---
description: Ranges for bosonic horizon mode mixing and thermal occupation.
---

# Ranges for horizon mode mixing

The [range catalog](../ranges.md) lists laws that check their inputs. The mixing weight is
the exponential of minus the mode frequency divided by the horizon temperature in natural
units. For the black-hole case, the mode is a positive-frequency mode measured in the horizon
frame, before exterior scattering. The field is free and the horizon is settled, with negligible
back-reaction. For the Unruh case, the observer has uniform proper acceleration in the vacuum.

| Law | Program | Holds when |
| --- | --- | --- |
| `mode_mixing` | `hawking_quanta` | The ratio y = omega / kappa and the Fourier frequency nu are both positive. |
| `unit_norm` | `hawking_quanta` | The beta square is nonnegative. |
| `entropy_is_bounded_by_energy_and_size` | `hawking_quanta` | The entropy is not below zero, the energy is above zero, and the radius is at least that of a black hole of the same energy, 2 G E / c^4. |
