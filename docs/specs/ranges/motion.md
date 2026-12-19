---
description: Checked ranges for laws of mechanics, relative motion, and rigid bodies.
---

# Ranges for motion

These laws compute their own ranges. The main [range catalog](../ranges.md) also
lists ranges for particular systems such as stars and planets.

| Law | Program | Holds when |
| --- | --- | --- |
| `momentum_is_conserved` | `mechanics` | Every speed is below a tenth of the speed of light. |
| `boosted_light_frequency` | `relativity` | The boost is subluminal with its positive Lorentz factor, positive frequencies, and cosines in [-1, 1]. |
| `boosted_light_direction` | `relativity` | The boost is subluminal with its positive Lorentz factor, positive frequencies, and cosines in [-1, 1]. |
| `light_aberration` | `relativity` | The boost is subluminal with its positive Lorentz factor, positive frequencies, and cosines in [-1, 1]. |
| `transverse_doppler` | `relativity` | The ray is perpendicular to a subluminal boost in the observer frame. |
| `energy_of_motion` | `mechanics` | The speed is below a tenth of the speed of light. |
| `rocket_equation` | `mechanics` | Mass remains positive, cannot increase, and exhaust speed and gain are Newtonian. |
| `normal_collision_impulse` | `mechanics` | Positive masses and approach speed, with restitution between zero and one. |
| `oblique_collision` | `mechanics` | Positive masses, a unit normal, approach, Newtonian speeds, and restitution in [0, 1]. |
| `power_law_virial` | `mechanics` | Mean kinetic energy is nonnegative, all energies have matching units, and the degree is dimensionless. |
| `euler_axis` | `rigid_bodies` | The principal moments are positive and obey the triangle inequalities. |
| `rotational_energy_is_constant` | `rigid_bodies` | The principal moments are positive and obey the triangle inequalities. |
| `spatial_angular_momentum_is_constant` | `rigid_bodies` | The principal moments are positive and obey the triangle inequalities. |
| `transverse_slope_product` | `rigid_bodies` | The principal moments are positive, strictly increasing, and k ≤ i + j. Spin is nonzero. |
| `intermediate_axis_is_unstable` | `rigid_bodies` | The principal moments are positive, strictly increasing, and k ≤ i + j. Spin is nonzero. |
| `kepler_orbit_closes` | `orbital_closure` | The pull is positive, the specific angular momentum is nonzero, and 0 ≤ e < 1. |
| `harmonic_orbit_closes` | `orbital_closure` | The angular frequency is positive and the initial state has two planar coordinates. |
| `lagging_tide_moves_a_moon_out` | `tidal_friction` | The friction is above zero and the moon is at least 10 radii of the planet away. |
| `static_friction` | `rubbing` | The surfaces do not slide on each other. |
| `kinetic_friction` | `rubbing` | The surfaces slide on each other, at any speed above zero. |
| `resonance_peak` | `rubbing` | The damping is above zero and below sqrt(2 m k), so that the swing is widest at a frequency above zero. |
| `patches_keep_their_area` | `hamiltonian_motion` | Nothing rubs: the share of its momentum that a body loses each second is zero. |
