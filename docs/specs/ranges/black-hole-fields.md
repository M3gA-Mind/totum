# Schwarzschild scalar waves and ringing

In [`black_hole_fields`](../world.md#the-cosmos), mass is positive, radius is strictly greater than twice the mass, and degree is nonnegative. The potential and peak bound also hold for real degrees. Separation uses one nonzero spherical harmonic of whole degree and a twice continuously differentiable radial profile, in the angular chart with the cosine of colatitude strictly between −1 and 1. The mode energy has a checked local flux balance. Conservation requires finite energy, passage of the time derivative through the integral, and flux tending to zero at both ends of the tortoise line. These conditions exclude exponential growth in energy for a nonzero mode. [The exponential-tail integral rule](../../adr/0093-check-exponential-tails-of-integrals.md) does not cover an arbitrary mode profile.

Schutz–Will ringing uses a smooth single barrier and large harmonic degree at fixed low overtone. The frequency calculator accepts positive mass, whole harmonic degree at least two, and overtone index zero or one. Zero is the least-damped fundamental and one is the first overtone. The low-degree GW150914 scalar benchmark uses degree two and has no finite-degree WKB error bound. Kerr gravitational modes require the Teukolsky equation.

| Law | Program | Holds when |
| --- | --- | --- |
| `schutz_will_peak_height` | `black_hole_fields` | The frequency, damping rate, peak height and barrier term are positive. |
| `schutz_will_damping_product` | `black_hole_fields` | The frequency, damping rate, peak height and barrier term are positive. |
| `schutz_will_frequency_quartic` | `black_hole_fields` | The frequency, damping rate, peak height and barrier term are positive. |
