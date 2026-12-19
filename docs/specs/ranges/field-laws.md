---
description: Where the checked laws of circuits, coils, optics, light, and the fields of Maxwell hold.
---
# Field law ranges

These laws cover charges in fields, coils, magnetic circuits, lasers, light at surfaces and slits, scattering, polarization, radiating charges, and matte surfaces. The [range catalog](../ranges.md) describes how Totum checks their ranges. Maxwell's equations, the Lorentz force, and the definitions of inductance and power have no narrower range: see [Laws with no narrower range: fields](../language/reasons/fields.md).

| Law | Program | Holds when |
| --- | --- | --- |
| `relativistic_cyclotron` | `charges_in_fields` | The mass and the field are above zero, and the charge is not zero. |
| `ideal_transformer` | `coils` | Both numbers of turns are above zero. |
| `wave_obeys_maxwell` | `electromagnetism` | The wave gives its wave number, its turning, and the peaks of its two fields. |
| `balance_with_heat` | `lasers` | The shares are from 0 to 1, and the glow rate, wavelength, and temperature are above zero. |
| `lasers_need_an_upside_down_gas` | `lasers` | The numbers of atoms in the high state and in the low state are not below zero. |
| `inductance_from_reluctance` | `magnetic_circuits` | The turns and the reluctance are above zero. |
| `empty_space` | `maxwell` | The argument is the fields of a potential at an event, made by `Fields`. |
| `energy_is_conserved` | `maxwell` | The argument is the fields of a potential at an event, and they need no current there. |
| `reflection` | `optics` | Each angle is from 0 to a right angle, measured from the line at right angles to the surface. |
| `snell` | `optics` | Both indices are above zero, and each angle is from 0 to a right angle from the normal. |
| `grating` | `optics` | The wavelength and the spacing are above zero, and the angle is within a right angle of straight ahead. |
| `compton` | `photon_scattering` | Both wavelengths are above zero, and the angle is from 0 to a half turn. |
| `filters_only_take_away` | `polarization` | The filter is a matrix of two by two, and the state is a column of two amplitudes. |
| `lienard` | `radiating_charges` | The velocity is below the speed of light, and it and the acceleration have three components. |
| `lambert_total` | `rough_surfaces` | The exitance and the radiance are numbers or quantities with the same unit, and the radiance is not below zero. |
| `lambert_ball` | `rough_surfaces` | The geometric albedo and the Bond albedo are plain numbers, and not below zero. |

## Laws that wait for a redesign

- `ohm` in `circuits` holds "for metals at a steady temperature, but not for diodes or lamps that heat up", and takes only voltage, current, and resistance. It needs an input that says the resistance does not change with the current before it can have a range.
- `shot_noise` in `noise` holds for "charges that arrive independently", and a metal wire has far less. It takes only the current and the band, so it needs an input for how far the charges are correlated, such as a Fano factor, before it can have a range.
