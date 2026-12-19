---
description: Why each law of the fields layer of the library has no narrower range.
---
# Laws with no narrower range: fields

These laws declare with `@law(always=...)` why their claim holds throughout the model they describe. The reason is explanatory, not a proof. See [Laws with no narrower range](../laws.md#laws-with-no-narrower-range).

- `inductance_from_flux` (`coils`): Inductance is defined as the flux through all the turns per amp, so the claim holds for every coil and every current.
- `coil_energy` (`coils`): Bringing a current up through a coil of fixed inductance stores half the inductance times the current squared, for every inductance and every current.
- `average_power` (`coils`): The power factor is defined as the average power over the volts times the amps, so the claim holds for any waveform.
- `force_on_wire` (`currents`): The force on a straight wire in an even field is the current times the wire's length vector crossed with the field, for every current, wire, and field.
- `magnetic_torque` (`currents`): In an even field the torque on a moment is the moment crossed with the field, for every moment and every field.
- `magnetic_energy` (`currents`): In an even field the energy of a moment is minus its dot product with the field, for every moment and every field.
- `gauss_law` (`electromagnetism`): Gauss's law holds for every closed surface and every charge inside it.
- `no_magnetic_charge` (`electromagnetism`): No magnetic pole has been found, so every closed surface has as much flux in as out.
- `faraday_integral` (`electromagnetism`): Faraday's law holds for every loop and every change of the flux linked with it.
- `faraday_law` (`electromagnetism`): Faraday's law holds for every loop and every rate of change of its linked flux.
- `ampere_maxwell_law` (`electromagnetism`): The law holds for every loop, counting all its current and all its electric flux.
- `lorentz_force` (`magnetism`): The Lorentz force is the force on a point charge, for every charge, velocity, and pair of fields.
- `no_magnetic_poles` (`maxwell`): The magnetic field is the curl of the potential, and a curl has no source, so it holds for every potential and every event.
- `faraday` (`maxwell`): Both fields are made from one potential, and Faraday's equation then holds for every potential and every event.
- `malus` (`polarization`): The angle is the one between the filter and light that shakes along one line, and the share is cos^2 of it at every angle.
