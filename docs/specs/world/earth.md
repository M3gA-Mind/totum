---
description: The earth layer of the world map: what each program claims, where it holds, and what lies deeper.
---
# The world: earth

This page is part of [the world](../world.md), which says [how to read it](../world.md#how-to-read-it). The programs are in [`src/lib/earth/`](../../../src/lib/earth).

## Earth

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `energy_balance` | global mean sunlight, reflected light, and outgoing heat | spherical averaging, albedo, and blackbody emission temperature | global means, with no regional heat transport or storage | `constants`, `sources` | defined |
| `rotating_flow` | air or water moving over a turning planet | the turning of the planet with latitude; the wind that balances a pressure gradient; how fast a parcel turns next to the planet; the growth of that wind with height over a temperature gradient; Poincaré waves and the deformation radius; Rossby waves on a beta-plane | away from the equator, where the turning vanishes; the balance itself is assumed, not checked, and holds to about the Rossby number; no friction, no curvature of the flow, nothing that accelerates quickly; the waves are linear, the Rossby waves quasi-geostrophic on a fluid at rest | `constants`, `sources` | defined |
| `greenhouse` | global mean emission, idealized atmospheric layers, and a lifted parcel of air | the certified one-layer bound puts ground T^4 between emission T^4 and twice that value; n opaque longwave layers give ground flux (n + 1) times outgoing flux by exact radiative balance; a lifted parcel cools at g/c_p, more slowly once it saturates and condenses water, and a column is stable where the potential temperature rises with height | both models use isothermal radiative layers with prescribed sunlight absorption at the surface. The one-layer proof covers nonnegative emission T^4 and grey absorptivity from 0 to 1. The multilayer formula uses fully opaque longwave layers. The lapse rates are adiabatic, with the saturated one taking the saturation mixing ratio as given | `counting`, `energy_balance`, `constants` | defined |
