# Scalar Hawking power at infinity

Use `use("hawking_scattering").transmission_bounds(1, exact("1/8"), 0)`
for a mass-one Schwarzschild black hole at angular frequency 1/8 and
harmonic degree zero. The lower bound is between 0.238 and 0.239 and the
upper bound is 1. Use `s_wave_band_power_bounds(1)` for the power in the
degree-zero band 1/8 ≤ Mω ≤ 1/4. The lower endpoint is about 0.00000166
and the upper endpoint about 0.000168, in units with G = c = ℏ = k = 1.

The calculation uses a free, real, massless scalar on a fixed, positive-mass
Schwarzschild metric. In the stationary Unruh state, incoming modes from past
null infinity are in their Killing-frequency vacuum. The outgoing horizon modes
are in the affine horizon vacuum and have the Hawking occupation in the
Killing-frequency basis. Back-reaction and transients are neglected. The
stationary real potential preserves frequency and scatters each spherical harmonic
independently. The power interval covers one angular mode and one frequency band.
A power bound summed over all angular modes and frequencies would need further estimates.

## Propagation from the horizon to infinity

Write x for tortoise radius and put the time dependence in exp(−iωt). The
[separated scalar equation](../../../src/lib/cosmos/black_hole_fields.totum.py)
then gives u″ = (V − ω²)u. At any positive ω, the
[scattering program](../../../src/lib/cosmos/hawking_scattering.totum.py)
checks the conserved current J = Im(conj(u) u′)/ω and the two rate bounds
−VE/ω ≤ E′ ≤ VE/ω for E = |u|² + |u′/ω|².

The program also checks the primitive of −V. At radius r the remaining integrated
potential on the infinity side is Q = l(l+1)/r + M/r². The integral on the
horizon side is I − Q, where I = Q(2M) = (2l(l+1)+1)/(4M). Both tails have
positive integrals at finite r and vanish at their respective limits.

The following continuum argument uses the ordinary mean value theorem and
convergence of the outgoing Volterra series. To impose unit outgoing amplitude
at infinity, solve

```text
u(x) = exp(iωx) + ∫[x,∞) sin(ω(t−x)) V(t) u(t) dt / ω.
```

The n-th iterated integral has magnitude at most (Q(x)/ω)ⁿ/n!, by ordering its
n integration variables. This gives a uniformly convergent series on the line.
Differentiation under the integral gives the radial equation and
u′/ω = i exp(iωx) + O(Q(x)/ω) at infinity. The same tail controls
u − exp(iωx). In particular E tends to 2 and J to 1 there.

At any x define a(x) = exp(−iωx)(u + u′/(iω))/2 and
b(x) = exp(iωx)(u − u′/(iω))/2. Their derivatives have magnitude
V|u|/(2ω), by substitution of the radial equation. The checked derivative
of E exp(−Q/ω) is nonnegative. Since the weighted norm tends to 2 at infinity,
E ≤ 2 exp(Q/ω) everywhere. Consequently each coefficient differs from
its horizon limit by at most sqrt(2 exp(I/ω)) (I − Q(x))/(2ω). The
corresponding infinity-side error bound uses Q(x) in place of I − Q(x).
This establishes the asymptotic coefficients on the full line without a radial
cutoff.

Call the horizon limits A and B, with A traveling toward infinity and B
traveling toward the horizon. The program checks the free-wave current and
norm in terms of A and B. Taking the limits yields |A|²−|B|² = 1 and
|A|²+|B|² ≤ exp(I/ω). Divide the whole mode by A to set the incident
amplitude to one. The greybody factor Γ = 1/|A|² then satisfies
2/(1 + exp(I/ω)) ≤ Γ ≤ 1, the final checked algebraic implication.
The known [Boonserm–Visser bound](https://arxiv.org/abs/0806.2209)
is sharper. Here the differential norm bound suffices for a band power interval.

## Band power

At future null infinity the degree-zero power per angular frequency is
ω Γ n/(2π), using the continuum mode density 1/(2π) and energy ω per
quantum. The thermal occupation is n = 1/(exp(8πMω)−1), from
[Hawking mode mixing](../../../src/lib/cosmos/hawking_quanta.totum.py)
at κ = 1/(4M). This use of transmission in the flux follows the mode
normalization in [Gray and Visser, equation (23)](https://www.mdpi.com/2218-1997/4/9/93).

The program checks the occupation bounds from the two band edges and that the
transmission lower bound within the band is at least 2/(1 + exp(2)). Integrating
the positive weight ω/(2π) gives 3/(256πM²). Multiply that weight by the lower
transmission and the upper-edge occupation for the lower power bound, and by
the lower-edge occupation for the upper power bound.
