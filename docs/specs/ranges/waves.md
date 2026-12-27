# Ranges for waves

These ranges apply to the linear wave equation, lossless interfaces, sound intensity,
traveling profiles, and fluid-interface growth. The [wave reductions](../ranges.md) retain
the bead string and gas-cell checks.

## D'Alembert's solution

The superposition `F(x - c*t) + G(x + c*t)` solves the homogeneous one-dimensional wave
equation for any two profiles with continuous second derivatives on the infinite line
and any positive constant speed `c`. The certificate checks the equation at every place
and time. With continuous first derivatives, zero slopes of both profiles at their
respective phases give zero time derivative there. If the slopes vanish on neighborhoods
of those phases, the wave is stationary for as long as both phases stay in those neighborhoods.

| Law | Program | Range |
| --- | --- | --- |
| `wave_equation` | `waves` | The wave speed is positive. |
| `linear_dispersion` | `waves` | Angular frequency, wavenumber and wave speed are positive. |
| `linear_phase_velocity` | `waves` | Angular frequency, wavenumber and wave speed are positive. |
| `interface_field_continuity` | `waves` | The ratio of transmitted-side to incident-side admittance is positive. |
| `interface_flux_continuity` | `waves` | The ratio of transmitted-side to incident-side admittance is positive. |
| `interface_reflection` | `waves` | The ratio of transmitted-side to incident-side admittance is positive. |
| `interface_transmission` | `waves` | The ratio of transmitted-side to incident-side admittance is positive. |
| `progressive_pressure` | `waves` | The characteristic impedance is positive. |
| `acoustic_power_flux` | `waves` | The RMS pressure and RMS particle speed are nonnegative. |
| `sound_intensity` | `waves` | The acoustic impedance is positive and the RMS pressure is nonnegative. |
| `water_dispersion_relation` | `waves` | Angular frequency, wavenumber, depth and gravity are positive. |
| `kdv_soliton` | `nonlinear_waves` | The dispersion coefficient and inverse width are positive. |
| `solitons_pass_through_with_a_phase_shift` | `nonlinear_waves` | The wavenumbers are exact numbers, and k1 > k2 > 0. |
| `burgers_shock` | `nonlinear_waves` | Viscosity is positive and the velocity on the left exceeds that on the right. |
| `nls_soliton` | `nonlinear_waves` | The amplitude is above zero. |
| `sine_gordon_kink` | `nonlinear_waves` | The kink runs slower than the waves of the same field, so its speed is under 1. |
| `modulational_instability` | `nonlinear_waves` | The background is above zero and the ripple's wave number lies between 0 and 2 a. |
| `interface_dispersion` | `nonlinear_waves` | Both densities and the wave number are positive, and gravity and growth are nonnegative. |
| `kelvin_helmholtz_growth` | `nonlinear_waves` | Both densities and the wave number are positive, growth is nonnegative, and speeds differ. |
| `rayleigh_taylor_growth` | `nonlinear_waves` | The upper density exceeds the positive lower density, gravity and wave number are positive, and growth is nonnegative. |
