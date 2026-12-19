---
description: Checked ranges for monochromatic Maxwell fields, dielectric response, and prism optics.
---

# Material response and optics

These laws compute their own ranges. See the [other checked library ranges](../ranges.md).

| Law | Program | Holds when |
| --- | --- | --- |
| `lorentz_in_phase` | `dielectrics` | Nonnegative strength and loss, with detuning and loss not both zero. |
| `lorentz_in_quadrature` | `dielectrics` | Nonnegative strength and loss, with detuning and loss not both zero. |
| `lorentz_local_field` | `dielectrics` | Nonnegative N alpha/ε₀ below 3, on the finite, stable side of the local-field pole. |
| `nonmagnetic_wave_index` | `dielectrics` | Positive permittivity and index for a nonmagnetic propagating wave. |
| `clausius_mossotti` | `dielectrics` | Nonnegative N alpha/ε₀ below 3, on the finite, stable side of the local-field pole. |
| `lorentz_lorenz` | `dielectrics` | The stable Lorentz cavity and the positive-index transmission branch. |
| `sellmeier_band` | `dielectrics` | Wavelength and resonance are positive and distinct, and weight is nonnegative. |
| `sellmeier_normal_dispersion` | `dielectrics` | Positive increasing wavelengths on the same side of a positive pole, with B > 0. |
| `ac_drude_real` | `dielectrics` | Angular frequency, plasma angular frequency and collision time are positive. |
| `ac_drude_imaginary` | `dielectrics` | Angular frequency, plasma angular frequency and collision time are positive. |
| `debye_real` | `dielectrics` | Nonnegative angular frequency times relaxation time and nonnegative dielectric strength. |
| `debye_imaginary` | `dielectrics` | Nonnegative angular frequency times relaxation time and nonnegative dielectric strength. |
| `kramers_kronig` | `dielectrics` | A damped bound Lorentz oscillator at a nonnegative angular frequency. |
| `kramers_kronig_loss` | `dielectrics` | A damped bound Lorentz oscillator at a positive angular frequency. |
| `matter_maxwell` | `maxwell` | A single positive angular frequency in a homogeneous, isotropic, nonmagnetic medium. |
| `prism_minimum_deviation` | `optics` | The relative index is at least one, the apex is between zero and pi, and the symmetric ray must pass below grazing incidence. The deviation must give an external angle below grazing and at least zero. |
