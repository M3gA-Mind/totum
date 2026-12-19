---
description: Ranges for viscous layers, sphere drag, turbulent flow, and related fluid laws.
---

# Viscous flow

The [range catalog](../ranges.md) lists the Prandtl pressure-gradient reduction. Its two numerical
trials compare local pressure gradients from the full and reduced momentum equations, on the same
independent velocity field. The 6% is a bound on those two comparisons. The range screens for
a thin attached layer. An error bound for the full boundary-layer solution remains open.

The Blasius theorem encloses a shot to similarity distance 7 and bounds its far-field velocity
using monotonicity. A scaling of that velocity gives the strict interval (0.3315, 0.3325) for
the unique wall curvature normalized to unit velocity at infinity.

| Law | Program | Holds when |
| --- | --- | --- |
| `prandtl_boundary_layer` | `boundary_layers` | The layer is steady, two-dimensional, laminar and attached, with thickness at most a tenth of the streamwise scale, a Reynolds number of at least 100, and y >= 0. |
| `blasius_equation` | `boundary_layers` | The dimensionless distance from the plate is nonnegative. |
| `oseen_sphere_drag` | `viscous_flow` | Steady continuum flow past an isolated rigid no-slip sphere at diameter Re above 0 and below 0.4. |
| `kolmogorov_four_fifths` | `turbulent_flow` | Homogeneous and isotropic incompressible turbulence in the stationary inertial limit. |
| `inertial_spectrum` | `turbulent_flow` | Mid-layer longitudinal spectra for the two wind-tunnel runs in Figures 12–13. |
| `cylinder_shedding` | `turbulent_flow` | The unheated circular-cylinder case in Hu and Koochesfahani (2011), nominal diameter Re 135. |
| `stokes_drag` | `viscous_flow` | The fluid must flow far more smoothly than in a tap: a Reynolds number below 0.1. |
| `faxen_force` | `uneven_flow` | The ball creeps: the Reynolds number of its speed against the fluid is below 0.1. |
| `faxen_torque` | `uneven_flow` | The ball turns slowly against the fluid: the Reynolds number of its rim is below 0.1. |
| `euler_streamline_momentum` | `ideal_flow` | The density along the streamline is positive. |
| `isentropic_enthalpy_gradient` | `ideal_flow` | The density along the streamline is positive. |
| `bernoulli_streamline_differential` | `ideal_flow` | The density along the streamline is positive. |
| `laplace` | `surfaces` | The smaller radius of the surface is at least 1 nm, and the tension is above zero. |
| `jurin` | `surfaces` | The tube is under two ninths of the capillary length wide, and the liquid wets it at an angle of at most 60 degrees. |
| `kelvin` | `surfaces` | The smallest radius of the surface is at least 9 nm, and the rest are above zero. |
| `film_pull` | `surfaces` | The tension and the length are above zero. |
| `rayleigh_plateau` | `surfaces` | The radius and the wavelength are above zero. |
| `vogel_fulcher_tammann` | `glasses` | The temperature gives a viscosity between the least and the most that the fit was made on. |
| `arrhenius_flow` | `glasses` | The temperature gives a viscosity between the least and the most that the fit was made on. |
| `kutta_joukowski` | `ideal_flow` | The flow is below three tenths of the speed of sound, so air can be taken as not squeezed. |
| `d_alembert` | `ideal_flow` | The fluid has no friction (viscosity 0) and the flow is below 0.3 of the speed of sound. |
| `helmholtz_tube` | `ideal_flow` | Friction has spread the vorticity by under a tenth of the radius of the tube: 400 nu t < r^2. |
| `darcy` | `seeping_flow` | The Reynolds number of the grains is below 1, which is where flow between them is smooth. |
| `kozeny_carman` | `seeping_flow` | The pores are open: the share of the volume that is empty is above 0 and below 1. |
