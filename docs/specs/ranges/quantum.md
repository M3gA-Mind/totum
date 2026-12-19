# Relativistic quantum and resonance ranges

The [range catalog](../ranges.md) explains how Totum checks these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `schrodinger_limit` | `dirac` | Positive-energy free waves with momentum magnitude at most mc/10 and (E-mc²)/(mc²) ≥ 0. |
| `schrodinger_limit` | `klein_gordon` | Positive-energy free waves with momentum magnitude at most mc/10 and (E-mc²)/(mc²) ≥ 0. |
| `klein_paradox` | `dirac` | The outgoing-to-incident spinor ratio is positive for the two positive-current modes. |
| `breit_wigner` | `scattering` | Within one full width of the center, with other poles and thresholds at least two full widths from the center. Both detuning and separation are in half-widths. |
| `levinson_square_well` | `scattering` | The well depth k0 a / pi is a positive rational number, including half-integer thresholds. |
