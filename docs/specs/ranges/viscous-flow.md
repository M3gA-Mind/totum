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
| `monin_obukhov` | `boundary_layers` | z / L is an exact number above -2 and below 1, where the 1971 fit holds. |
| `ekman_layer` | `boundary_layers` | The geostrophic speed, f and the viscosity are above zero, and the height is not below 0. |
| `scallop_theorem` | `viscous_flow` | The body has one angle to change, and the stroke ends in the shape it started from. |
| `oseen_sphere_drag` | `viscous_flow` | Steady continuum flow past an isolated rigid no-slip sphere at diameter Re above 0 and below 0.4. |
| `fahraeus_lindqvist` | `viscous_flow` | The tube is from 3.3 to 1978 microns across and red cells are from none to 90% of the flow: the measurements that the fit was made to, all at shear rates of 50 per second or more. |
| `colebrook` | `viscous_flow` | The friction factor is above zero, the Reynolds number is above 4000, and the roughness, as a share of the width, is not below zero. |
| `kolmogorov_four_fifths` | `turbulent_flow` | Homogeneous and isotropic incompressible turbulence in the stationary inertial limit. |
| `inertial_spectrum` | `turbulent_flow` | Mid-layer longitudinal spectra for the two wind-tunnel runs in Figures 12-13. |
| `cylinder_shedding` | `turbulent_flow` | The unheated circular-cylinder case in Hu and Koochesfahani (2011), nominal diameter Re 135. |
| `kolmogorov_scales` | `turbulent_flow` | The viscosity and the dissipation are above zero. |
| `critical_balance` | `turbulent_flow` | An Alfvénic cascade in the inertial limit, turning over no faster than the field carries it. |
| `iroshnikov_kraichnan_increment` | `turbulent_flow` | An Alfvénically slowed cascade taken to stay isotropic, in the inertial limit. |
| `mixing_length` | `turbulent_flow` | The flow is turbulent and sheared one way, as near a wall above its viscous sublayer; the density and the mixing length are above zero, the stress is in Pa and the shear in 1/s. |
