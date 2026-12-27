---
description: Where the laws of flow on a turning planet hold.
---
# Earth ranges

These laws are about the atmosphere and the ocean of a turning planet. The [range catalog](../ranges.md)
describes how Totum checks their ranges. Both laws here are exact within the balance they assume: what
they refuse is a place or a state where the balance has nothing to say, such as the equator, where the
turning of the planet drops out of the horizontal momentum. How good the balance itself is, is a
separate question, and `rotating_flow.rossby_number` is how to judge it.

| Law | Program | Holds when |
| --- | --- | --- |
| `geostrophic_balance` | `rotating_flow` | The speed, the pressure gradient, the density and f are all above zero, so the place is away from the equator and the pressure does change across the flow. |
| `thermal_wind` | `rotating_flow` | The shear, the temperature gradient, the temperature and f are all above zero. |
| `poincare_waves` | `rotating_flow` | The layer has water in it: its depth is above zero. |
| `rossby_waves` | `rotating_flow` | f grows northward, beta above zero, and the deformation radius is above zero. |
| `sverdrup_balance` | `ocean_gyres` | The transport is in kg/(m s), the curl in N/m^3 and beta in 1/(m s), and beta is above zero. |
| `stommel_layer` | `ocean_gyres` | The widths are lengths, the drag is per second, and the drag, beta and basin are above 0. |
| `munk_layer` | `ocean_gyres` | The widths are lengths, the viscosity is in m^2/s, and it, beta and the basin are above 0. |
| `unsaturated_air_cools_at_gravity_over_its_heat` | `greenhouse` | The heat a kilogram of the air carries per kelvin is above zero. |
| `moment_magnitude` | `earthquakes` | The moment is above zero: something slipped. |
| `circular_stress_drop` | `earthquakes` | The moment and the radius are above zero. |
| `gutenberg_richter` | `earthquakes` | The b-value is above zero and the count is not below zero. |
| `omori_utsu` | `earthquakes` | The c-value and p-value are above zero, the times are times, and t is not before the shock. |
