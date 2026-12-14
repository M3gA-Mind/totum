# fields

Electric and magnetic fields and light: Maxwell's equations, static fields, the fields of currents, charges that fields steer, circuits, coils, optics, polarization, lasers, light from charges that speed up, photon scattering, and noise. It builds on `foundations` (`calculus`, `constants`, `errors`, `matrices`, `probability`, `simulation`, `spacetime`), `quantum` (`angular_momentum`, `matter_waves`, `quantum_electrodynamics`, `spin`), `particles` (`interactions`, `particles`), `motion` (`mechanics`, `relativity`), `atoms` (`hydrogen`), `nuclei` (`isotopes`), and `bulk` (`diffusion`, `statistical_mechanics`). `bulk`, `nuclei`, and `quantum` in turn use `light` or `electromagnetism` from here.

| Program | What it claims |
| --- | --- |
| [`charges_in_fields`](charges_in_fields.totum.py) | Charges followed in time in electric and magnetic fields go round in 2 pi m / (q B) whatever their speed, drift at E / B across crossed fields, pass a filter only at E / B, and turn back in a magnetic bottle, as the formulas say. |
| [`circuits`](circuits.totum.py) | Voltage, current, resistance, and capacitance: Ohm's law and the balance of currents and voltages. |
| [`coils`](coils.totum.py) | A coil's inductance follows from its flux and its energy from its field, and in circuits it makes currents rise along an exponential, swing with a capacitor, resonate under alternating current, and (in pairs) step volts by the ratio of turns. |
| [`currents`](currents.totum.py) | The field of a steady current of any shape by adding short pieces (Biot and Savart), the push on a wire, and the torque and energy of a loop in a field. |
| [`electromagnetism`](electromagnetism.totum.py) | Electric and magnetic fields as Maxwell's equations describe them: Gauss, Faraday, and Ampere-Maxwell laws, and light as a wave. |
| [`electrostatics`](electrostatics.totum.py) | Electric charges at rest: Coulomb's law, and the field of charges and shells. |
| [`lasers`](lasers.totum.py) | How atoms glow and how light makes more light: balance with heat, and why lasers need an upside-down gas. |
| [`light`](light.totum.py) | Light and its energy: wave speed, and the photoelectric effect. |
| [`magnetism`](magnetism.totum.py) | Steady currents and their magnetic fields: the Lorentz force and induction. |
| [`maxwell`](maxwell.totum.py) | All of Maxwell's equations, checked by differentiating fields at points in space and time. |
| [`noise`](noise.totum.py) | What makes readings tremble: thermal noise, shot noise, the luck of counting, and hum, which is not noise. |
| [`optics`](optics.totum.py) | Light at surfaces, lenses, slits, and gratings: reflection, Snell's law, the thin lens, and gratings. |
| [`photon_scattering`](photon_scattering.totum.py) | A photon meets matter: Compton and Rayleigh scattering. |
| [`polarization`](polarization.totum.py) | Which way light shakes, and how filters and crystals change it: Malus's law, and filters only take away. |
| [`radiating_charges`](radiating_charges.totum.py) | A charge that accelerates radiates the power q^2 a^2 / (6 pi eps0 c^3) when slow and gamma^4 or gamma^6 times that when fast, which gives antennas, a classical atom that would collapse in 16 ps, synchrotron loss, and Thomson scattering. |

## How to check

```sh
uv run totum src/lib/fields
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
