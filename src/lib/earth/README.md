# earth

Global mean planetary energy balance, and idealized radiative greenhouse layers. The model uses
`constants` (`stefan_boltzmann`) and compares its Earth energy budget with independent CERES
observations. `rotating_flow` adds the balance that sets the large-scale wind on a turning planet.
`ocean_gyres` adds the wind-driven gyres of an ocean basin and their western boundary currents.
Together they still do not describe regional weather, clouds, or climate evolution.

| Program | What it covers |
| --- | --- |
| [`energy_balance`](energy_balance.totum.py) | Solar averaging over a sphere, albedo, blackbody emission, and the observed global mean budget. |
| [`rotating_flow`](rotating_flow.totum.py) | The turning of the planet with latitude, the wind that balances a pressure gradient, the Rossby number that says when to trust it, the thermal wind above a temperature contrast, Poincaré waves on a turning layer, and Rossby waves that move west. |
| [`ocean_gyres`](ocean_gyres.totum.py) | Sverdrup's balance between the wind stress curl and the northward transport of an ocean interior, and the width of the western boundary current that closes the gyre, with bottom drag (Stommel) or lateral viscosity (Munk). |
| [`greenhouse`](greenhouse.totum.py) | The grey one-layer bound and the exact n-layer flux recurrence for identical opaque longwave layers in a global radiative balance. Beside them, how fast a lifted parcel of air cools, dry or saturated, and when a column overturns. |
| [`earthquakes`](earthquakes.totum.py) | How big an earthquake is (the seismic moment and the moment magnitude), the stress it drops over a circular rupture, and the Coulomb stress change that brings the faults around it closer to slipping. Earthquakes are ten times fewer per magnitude (Gutenberg and Richter), and aftershocks die away as k (c + t)^-p (Omori and Utsu). |

## How to check

```sh
uv run totum src/lib/earth
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
