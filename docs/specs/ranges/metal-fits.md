# Metal fit ranges

The [range catalog](../ranges.md) describes how Totum checks these ranges.
The windows here belong to the alloys and tests named in the curves.

| Law | Program | Holds when |
| --- | --- | --- |
| `hollomon` | `bent_metals` | Positive stress and true strain from 0.05 to 0.25, on the AISI 321 tensile hardening curve. |
| `ludwik` | `bent_metals` | Positive stress and true strain from 0.05 to 0.25, on the AISI 321 tensile hardening curve. |
| `swift` | `bent_metals` | Positive stress and true strain from 0.05 to 0.25, on the AISI 321 tensile hardening curve. |
| `voce` | `bent_metals` | Positive stress and true strain from 0.05 to 0.25, on the AISI 321 tensile hardening curve. |
| `zener_hollomon` | `bent_metals` | Positive peak stress, 0.001 to 1 per second and 523.15 to 723.15 K, for 7050 aluminium. |
| `basquin` | `bent_metals` | Positive stress amplitude and 4000 to 10 million reversals, for plain 2024-T3 sheet. |
| `sae1015_hollomon` | `bent_metals` | Positive stress and the measured SAE 1015 plastic-strain window, about 0.00885 to 0.28399. |
| `sae1045_basquin` | `bent_metals` | Positive stress amplitude and 7364 to 348304 reversals for normalized SAE 1045. |
