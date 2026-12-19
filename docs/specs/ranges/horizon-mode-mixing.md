---
description: Ranges for bosonic horizon mode mixing and thermal occupation.
---

# Ranges for horizon mode mixing

The [range catalog](../ranges.md) lists laws that check their inputs. The weights below are
the exponential of minus the mode frequency divided by the horizon temperature in natural
units. For the black-hole case, the mode is a positive-frequency mode measured in the horizon
frame, before exterior scattering. The field is free and the horizon is settled, with negligible
back-reaction. For the Unruh case, the observer has uniform proper acceleration in the vacuum.

| Law | Program | Holds when |
| --- | --- | --- |
| `mode_mixing` | `hawking_quanta` | The weight is strictly between 0 and 1, the alpha square is positive, and the beta square is nonnegative. |
| `unit_norm` | `hawking_quanta` | The beta square is nonnegative. |
| `mixing_gives_the_number` | `hawking_quanta` | The weight is strictly between 0 and 1, the alpha square is positive, and the beta square is nonnegative. |
