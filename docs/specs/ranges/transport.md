---
description: Ranges of the Boltzmann relaxation model, dilute-gas transport, and electronic transport laws.
---

# Transport ranges

The [range catalog](../ranges.md) describes how Totum checks these ranges. The gas coefficients
use the first Sonine approximation for dilute classical hard spheres. The electronic model uses
the same relaxation time for charge and heat and the leading term of the Sommerfeld expansion.

| Law | Program | Holds when |
| --- | --- | --- |
| `drude_conductivity` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `sommerfeld_heat_transport` | `conduction` | Mass, density, time, temperature, and pi squared are positive, and k T < E_Fermi / 10. |
| `conductance_sums_the_modes` | `ballistic_transport` | The conductance is not below zero, and there is at least one mode, each with a chance of getting through from 0 to 1. |
| `wiedemann_franz_model` | `conduction` | Mass, density, time, temperature, and pi squared are positive, and k T < E_Fermi / 10. |
| `boltzmann_relaxation` | `transport` | The relaxation time is positive. |
| `matthiessen` | `transport` | The two independent channels and their combination have positive relaxation times. |
| `thermoelectric_reciprocity` | `transport` | In linear response at zero magnetic field, conductivity and temperature are positive. |
| `seebeck_effect` | `transport` | In linear response at zero magnetic field, conductivity and temperature are positive. |
| `peltier_effect` | `transport` | In linear response at zero magnetic field, conductivity and temperature are positive. |
| `kelvin_relation` | `transport` | In linear response at zero magnetic field, conductivity and temperature are positive. |
| `hard_sphere_encounters` | `transport` | Density, cross section and mean speeds are positive, with n^2 area^3 below 0.00028. |
| `distance_between_encounters` | `transport` | Density, cross section and mean speeds are positive, with n^2 area^3 below 0.00028. |
| `mean_free_path` | `transport` | Density, cross section and mean speeds are positive, with n^2 area^3 below 0.00028. |
| `hard_sphere_viscosity` | `transport` | Mass, thermal momentum, number density and diameter are positive, with n d^3 below 0.003. |
| `hard_sphere_thermal_conductivity` | `transport` | Mass, thermal momentum, number density and diameter are positive, with n d^3 below 0.003. |
| `eucken_factor` | `transport` | Mass, thermal momentum, number density and diameter are positive, with n d^3 below 0.003. |
| `finite_h_theorem` | `transport` | Equal-length normalized vectors have positive exact entries. Time is exact and positive. |

## Thermoelectricity

| Law | Program | Holds when |
| --- | --- | --- |
| `thermocouple_voltage` | `heat_to_voltage` | Observation is a voltage. Both references give voltages and cover the exact junction temperatures. Hot is above cold. |
| `mott` | `heat_to_voltage` | Coefficient is in V/K and exact temperature is positive. Filling energy exceeds 50 k T and scattering power is 1 or 3/2. |
| `ioffe_efficiency` | `heat_to_voltage` | Exact mean-temperature ZT is in (0, 10]. Exact temperatures satisfy 0 K < cold < hot and efficiency is dimensionless. |

## Charge, heat and mass transport

| Law | Program | Holds when |
| --- | --- | --- |
| `stokes_drag` | `viscous_flow` | The fluid must flow far more smoothly than in a tap: a Reynolds number below 0.1. |
| `brownian_motion` | `diffusion` | The time is over a thousand times as long as a grain remembers its last push. |
| `smoluchowski_flux` | `equilibrium_diffusion` | Density, mobility, and thermal energy are positive. |
| `boltzmann_density_gradient` | `equilibrium_diffusion` | Density, mobility, and thermal energy are positive. |
| `equilibrium_flux_balance` | `equilibrium_diffusion` | Positive density, mobility, and thermal energy, with zero flux and nonzero density gradient. |
| `einstein_diffusion` | `equilibrium_diffusion` | Positive density, mobility, and thermal energy, with zero flux and nonzero density gradient. |
| `fourier` | `heat_flow` | The slab is at least a micrometre thick: in a thinner film heat can fly across unhindered. |
| `drude` | `conduction` | The field turns by less than a tenth of a radian per collision: 2 pi f time < 1/10. |
| `relaxation_momentum` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `carrier_current` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `steady_drude_response` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `hall` | `conduction` | An electron turns by less than a tenth of a radian between collisions: e B time / mass. |
| `wiedemann_franz` | `conduction` | The temperature is within 1 K of 273 K, and k T < E_Fermi / 10. The 30% is the spread of the table that it is tested on, and predicts nothing for metals outside that table. |
| `quantum_hall` | `conduction` | The filling is a whole number, and the level spacing is over ten times k T. |
| `square_law` | `semiconductors` | The gate is above threshold by at least 10 kT/e, the drain is not below the source, and the most that the drain takes off the channel, V_D or V_G - V_T if less, is at most a twentieth of the voltage that the critical field E_c makes along the channel, E_c L: velocity saturation then changes the current by at most 5%, as `channel_with_velocity_limit` finds it. |
| `thermionic_emission_over_a_barrier` | `semiconductors` | A barrier at least 3 kT high, a temperature and a mass above zero, and a forward bias that leaves at least 3 kT of the barrier standing; the voltage is in volts. |
| `darcy` | `seeping_flow` | The Reynolds number of the grains is below 1, which is where flow between them is smooth. |
| `kozeny_carman` | `seeping_flow` | The pores are open: the share of the volume that is empty is above 0 and below 1. |
| `biot_consolidation` | `seeping_flow` | The permeability, viscosity and constrained modulus are above zero, the storativity is not below zero, and Biot's coefficient is above 0 and at most 1. |
| `swimmers_stir_as_force_dipoles` | `seeping_flow` | The viscosity, the swimmer's length and the distance are quantities above zero, the dipole is a force times a length, and the distance is at least ten lengths: a rule of thumb for far away, not a bound on the terms left out, which fall off as 1 / r^3 and are not set by the dipole. |
| `saffman_taylor` | `seeping_flow` | The speed, both viscosities, the gap, the surface tension and the wavenumber are above zero, and the growth is a rate in 1/s. |
