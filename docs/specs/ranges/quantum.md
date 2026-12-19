# Quantum ranges

The [range catalog](../ranges.md) explains how Totum checks these ranges.

For two ideal pulses separated by 2 seconds, the central Ramsey fringe is 0.25 Hz wide
at half its height.

```python totum
atoms = use("driven_atoms")
print(atoms.ramsey_width(quantity("2 s")).show("Hz"))  # 0.25 Hz
```

| Law | Program | Holds when |
| --- | --- | --- |
| `hohenberg_kohn` | `density_and_potential` | An open chain has exact positive hopping strengths and at least one fermion. There must be fewer fermions than sites. |
| `schrodinger_limit` | `dirac` | Positive-energy free waves with momentum magnitude at most mc/10 and (E-mc²)/(mc²) ≥ 0. |
| `schrodinger_limit` | `klein_gordon` | Positive-energy free waves with momentum magnitude at most mc/10 and (E-mc²)/(mc²) ≥ 0. |
| `klein_paradox` | `dirac` | The outgoing-to-incident spinor ratio is positive for the two positive-current modes. |
| `breit_wigner` | `scattering` | Within one full width of the center, with other poles and thresholds at least two full widths from the center. Both detuning and separation are in half-widths. |
| `levinson_square_well` | `scattering` | The well depth k0 a / pi is a positive rational number, including half-integer thresholds. |
| `fermi_golden_rule` | `perturbation` | The state density per energy is positive and the proposed rate is nonnegative. |
| `dyson_remainder` | `time_evolution` | Give a nonempty list or tuple of pairs of a Hermitian energy matrix and duration, in chronological order. The matrices have the same size, the durations are nonnegative, and hbar is positive. The centre of each segment turns by at most 400 radians. |
| `follows_the_lower_level` | `time_evolution` | The link is positive, the sweep speed nonnegative, and the transition chance from zero to one. Use hbar = 1. |
| `landau_zener` | `time_evolution` | The link and sweep speed are positive and the transition chance is from zero to one. Use hbar = 1. |
| `optical_bloch` | `driven_atoms` | The Bloch vector has length at most one and the spontaneous decay rate is nonnegative. |
| `steady_scattering` | `driven_atoms` | The spontaneous decay rate is positive. |
| `power_broadening` | `driven_atoms` | The spontaneous decay rate is positive and the drive is nonzero. |
| `light_shift` | `driven_atoms` | The detuning is nonzero and the drive magnitude is at most the detuning magnitude. |
| `ramsey_fringe` | `driven_atoms` | The dark time is nonnegative. |
| `ramsey_linewidth` | `driven_atoms` | The dark time is positive. |

## Schwarzschild scalar waves

In [`black_hole_fields`](../world.md#the-cosmos), mass is positive, radius is strictly greater than twice the mass, and degree is nonnegative. The potential and peak bound also hold for real degrees. Separation uses one nonzero spherical harmonic of whole degree and a twice continuously differentiable radial profile, in the angular chart with the cosine of colatitude strictly between −1 and 1. The mode energy has a checked local flux balance. Conservation requires finite energy, passage of the time derivative through the integral, and flux tending to zero at both ends of the tortoise line. These conditions exclude exponential growth in energy for a nonzero mode. [The exponential-tail integral rule](../../adr/0093-check-exponential-tails-of-integrals.md) does not cover an arbitrary mode profile.
