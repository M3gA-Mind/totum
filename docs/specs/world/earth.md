---
description: The earth layer of the world map: what each program claims, where it holds, and what lies deeper.
---
# The world: earth

This page is part of [the world](../world.md), which says [how to read it](../world.md#how-to-read-it). The programs are in [`src/lib/earth/`](../../../src/lib/earth).

## Earth

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `energy_balance` | global mean sunlight, reflected light, and outgoing heat | spherical averaging, albedo, and blackbody emission temperature | global means, with no regional heat transport or storage | `constants`, `sources` | defined |
| `greenhouse` | global mean emission and idealized atmospheric layers | the certified one-layer bound puts ground T^4 between emission T^4 and twice that value; n opaque longwave layers give ground flux (n + 1) times outgoing flux by exact radiative balance | both models use isothermal radiative layers with prescribed sunlight absorption at the surface. The one-layer proof covers nonnegative emission T^4 and grey absorptivity from 0 to 1. The multilayer formula uses fully opaque longwave layers | `counting`, `energy_balance` | defined |
