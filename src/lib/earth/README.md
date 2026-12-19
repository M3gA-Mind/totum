# earth

Global mean planetary energy balance, and idealized radiative greenhouse layers. The model uses
`constants` (`stefan_boltzmann`) and compares its Earth energy budget with independent CERES
observations. It does not describe regional weather, circulation, clouds, or climate evolution.

| Program | What it covers |
| --- | --- |
| [`energy_balance`](energy_balance.totum.py) | Solar averaging over a sphere, albedo, blackbody emission, and the observed global mean budget. |
| [`greenhouse`](greenhouse.totum.py) | The grey one-layer bound and the exact n-layer flux recurrence for identical opaque longwave layers in a global radiative balance. |

## How to check

```sh
uv run totum src/lib/earth
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
