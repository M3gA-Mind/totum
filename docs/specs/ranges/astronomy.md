---
description: Where the laws of stars and compact stars hold.
---
# Astronomy ranges

These laws are about stars and their remains. The [range catalog](../ranges.md) describes how Totum checks their ranges. The structure of the star in each law, such as a round shape or hydrogen gas, is a model assumption that the arguments do not carry. Where a law depends on one that it cannot take as an argument, it waits for a redesign instead of stating a range that the code cannot check.

| Law | Program | Holds when |
| --- | --- | --- |
| `nothing_smaller_stands` | `compact_stars` | The mass and the radius are above zero. |
| `five_magnitudes_for_each_tenfold_distance` | `starlight` | The ratio of the distances is above zero. |
| `star_is_a_blackbody` | `stars` | The radius and the temperature are above zero. |
| `white_dwarfs_stay_below_the_limit` | `stars` | The mass is above zero, and each electron comes with 2 daltons, to a part in 1000. |

## Laws that wait for a redesign

`light_holds_gas_off` in `accretion` states the Eddington limit for hydrogen gas and light that goes out alike in every direction. Its arguments are only the power and the mass, so neither the composition of the gas nor the direction of the light can be checked. It needs both as arguments before it can have a range.
