---
description: Where the laws of stars, compact stars, and magnetospheres hold.
---
# Astronomy ranges

These laws are about stars and their remains, and about where a planet's field holds off the solar wind. The [range catalog](../ranges.md) describes how Totum checks their ranges. The structure of the star in each law, such as a round shape or hydrogen gas, is a model assumption that the arguments do not carry. Where a law depends on one that it cannot take as an argument, it waits for a redesign instead of stating a range that the code cannot check.

| Law | Program | Holds when |
| --- | --- | --- |
| `light_holds_gas_off` | `accretion` | The gas is fully ionized hydrogen (one free electron per nucleon) and the light is isotropic. |
| `diffusive_shock_index` | `shock_acceleration` | The shock compresses the gas, so the ratio is above one, and the index is above zero. |
| `nothing_smaller_stands` | `compact_stars` | The mass and the radius are above zero. |
| `nose_balances_the_wind` | `magnetospheres` | The field, the radius, the distance, and the wind's push are above zero. |
| `five_magnitudes_for_each_tenfold_distance` | `starlight` | The ratio of the distances is above zero. |
| `star_is_a_blackbody` | `stars` | The radius and the temperature are above zero. |
| `white_dwarfs_stay_below_the_limit` | `stars` | The mass is above zero, and each electron comes with 2 daltons, to a part in 1000. |
| `parker_spiral` | `solar_wind` | The wind and the turning are above zero, the colatitude is from 0 to pi, and the distance is at least 2.5 solar radii, past the source surface. |
