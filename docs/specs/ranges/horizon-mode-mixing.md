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
| `anti_de_sitter_holes_have_a_coldest_size` | `hawking_quanta` | The horizon and the size of the space are above zero. With no horizon there is no hole, only the empty box. |
| `hawking_page_transition` | `hawking_quanta` | The hole is of the large kind: r_+ at least L / sqrt 3, where a hole warms as it grows and can sit in a bath. A smaller one cools as it grows; it cannot stay in balance with the box, and it is no phase to compare. |
| `a_three_dimensional_hole_has_the_lapse_banados_teitelboim_and_zanelli_found` | `hawking_quanta` | The hole is subextremal with a positive mass, and the radius, curvature radius and Newton's constant are all above zero. |
| `cardy_counts_the_entropy_the_horizon_carries` | `hawking_quanta` | The hole is subextremal with a positive mass, and the curvature radius and Newton's constant are above zero. |
| `a_smooth_euclidean_section_fixes_the_period_of_imaginary_time` | `hawking_quanta` | The pull is above zero and the circle constant is above three. |
