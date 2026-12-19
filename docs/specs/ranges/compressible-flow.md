---
description: Ranges checked by the laws of fluids, sound, nozzles, and shocks.
---

# Fluid and wave ranges

These ranges are part of the [library range catalog](../ranges.md).

| Law | Program | Holds when |
| --- | --- | --- |
| `euler_mass_flux` | `compressible_flow` | Both densities are positive. |
| `euler_momentum_flux` | `compressible_flow` | Both densities are positive and both pressures are nonnegative. |
| `euler_energy_flux` | `compressible_flow` | The heat capacity ratio is above one, both densities are positive, and both pressures are nonnegative. |
| `euler_equations` | `compressible_flow` | The local gas density is positive. |
| `euler_streamtube_energy` | `compressible_flow` | The mass flow through the streamtube is positive. |
| `bernoulli_head` | `compressible_flow` | The mass flow through the streamtube is positive. |
| `gas_bernoulli` | `compressible_flow` | The heat capacity ratio exceeds one, pressures and specific volumes are positive, and squared speeds are nonnegative. |
| `gas_sound_speed` | `compressible_flow` | The heat capacity ratio exceeds one, pressure and density are positive, and speed is nonnegative. |
| `stagnation_temperature_ratio` | `compressible_flow` | The heat capacity ratio exceeds one, Mach number is nonnegative, and the temperature ratio is positive. |
| `stagnation_ratios` | `compressible_flow` | The heat capacity ratio exceeds one, Mach number is nonnegative, and the temperature ratio is positive. |
| `area_mach` | `compressible_flow` | The heat capacity ratio exceeds one and the Mach number is positive. |
| `choked_mass_flow` | `compressible_flow` | The heat capacity ratio exceeds one and stagnation pressure, stagnation temperature, specific gas constant, and throat area are positive. |
| `prandtl_meyer` | `compressible_flow` | The heat capacity ratio exceeds one and the Mach number is at least one. |
| `shock_momentum` | `normal_shocks` | The index exceeds one, densities and speeds are positive, and pressures are nonnegative. |
| `shock_energy` | `normal_shocks` | The index exceeds one, densities and speeds are positive, and pressures are nonnegative. |
| `normal_shock_velocity` | `normal_shocks` | The flux range with gamma times upstream pressure below one and a change in speed. |
| `normal_shock_pressure` | `normal_shocks` | The flux range with gamma times upstream pressure below one and a change in speed. |
| `normal_shock_density` | `normal_shocks` | The flux range with gamma times upstream pressure below one and a change in speed. |
| `normal_shock_temperature` | `normal_shocks` | The normal-shock range with positive pressures and temperature ratio. |
| `_downstream_mach_definition` | `normal_shocks` | The normal-shock range with positive downstream pressure and Mach number squared. |
| `normal_shock_mach` | `normal_shocks` | The normal-shock range with positive downstream pressure and Mach number squared. |
| `normal_shock_entropy_rises` | `normal_shocks` | The index exceeds one and the nontrivial jump has positive pressure on both sides. |
| `bernoulli_specific_volume` | `fluids` | The constant specific volume is positive. |
| `front_keeps_everything` | `blast_waves` | The heat capacity ratio exceeds one, density is positive, lab speed lies strictly between zero and the front speed, and pressure is nonnegative. |

## Other fluid and wave laws

| Law | Program | Holds when |
| --- | --- | --- |
| `stokes_drag` | `viscous_flow` | The fluid must flow far more smoothly than in a tap: a Reynolds number below 0.1. |
| `euler_streamline_momentum` | `ideal_flow` | The density along the streamline is positive. |
| `isentropic_enthalpy_gradient` | `ideal_flow` | The density along the streamline is positive. |
| `bernoulli_streamline_differential` | `ideal_flow` | The density along the streamline is positive. |
| `brownian_motion` | `diffusion` | The time is over a thousand times as long as a grain remembers its last push. |
| `blast_wave` | `blast_waves` | The pressure behind the front is over 10 times the pressure `outside`, ahead of it. |
| `doppler` | `waves` | The source is slower than sound, and the listener does not run away faster than sound. |
| `mach_cone` | `waves` | The source moves faster than sound, which is above zero. |
| `shallow_water` | `waves` | The water is under a twentieth of a wavelength deep, and the waves are 25 cm or longer. |
| `deep_water` | `waves` | The water is deeper than half a wavelength, and the waves are 25 cm or longer. |
| `harmonic` | `waves` | The mode is a whole number from 1 up, and the lowest note is above zero. |
| `closed_pipe_harmonic` | `waves` | The mode is a whole number from 1 up, and the lowest note is above zero. |
| `green` | `shoaling_waves` | The same range as for `shoaled_height`: the end height is only what is being checked. |
| `laminar_plate` | `convection` | The flow stays smooth along the plate: a Reynolds number below 500,000 (from the length), and motion spreads in the fluid at least 0.6 times as fast as heat does: a Prandtl number of at least 0.6. |
| `zuber` | `convection` | The surface is at least ten times as wide as the capillary length, so the vapour leaves by waves and not by one bubble. The heat of boiling, the densities, and the tension are above zero, and the liquid is denser than its vapour. |
| `kutta_joukowski` | `ideal_flow` | The flow is below three tenths of the speed of sound, so air can be taken as not squeezed. |
| `d_alembert` | `ideal_flow` | The fluid has no friction (viscosity 0) and the flow is below 0.3 of the speed of sound. |
| `helmholtz_tube` | `ideal_flow` | Friction has spread the vorticity by under a tenth of the radius of the tube: 400 nu t < r^2. |
| `darcy` | `seeping_flow` | The Reynolds number of the grains is below 1, which is where flow between them is smooth. |
| `kozeny_carman` | `seeping_flow` | The pores are open: the share of the volume that is empty is above 0 and below 1. |
