# 99. Certify planar periodic orbits

- **Status:** Accepted
- **Date:** 2026-12-19

## Context

A finite simulation of the Brusselator can measure extrema on part of one trajectory. To prove
periodic motion, some solution must come back exactly at positive time. The exact-start rule in
[ADR 63](0063-a-motion-that-is-back-goes-round.md) can repeat a flight that returns. Here even the
starting point needs a proof.

## Decision

Reuse verified reachability tubes for an axis-aligned section. Require strict transversality both
at the start and in the final step. The bracketing crossing in that step gives a smooth return
map. Its derivative in the plane comes from the ratio of normal velocities and Liouville's
determinant formula. Replay bounds the divergence on each tube and integrates those bounds up to
the crossing. It bounds the midpoint's return using the same tubes with the original initial
coordinates set to zero. This allows one scalar Krawczyk check with no added differential
equations. [Kapela, Wilczak and Zgliczyński](https://arxiv.org/abs/2104.08046) describe validated
flow and return-map derivatives.

Use a distinct proof rule because the fixed point's orbit is existential. A named theorem can
extend the flight with `comes_back`. Universal motion composition requires a claim for every
allowed start, so existential returns cannot be used as its premises.

Check Hopf bifurcations locally in planar one-parameter polynomial families. An invertible
Jacobian gives a local equilibrium branch and its tangent. The trace derivative follows this
branch. A rational change of basis and a positive rescaling of the planar Lyapunov formula
let the checker test the coefficient sign with fractions. [Kuznetsov](https://www.scholarpedia.org/article/Andronov-Hopf_bifurcation)

## Alternatives

- A return estimated by numerical shooting leaves errors in the return and in its derivative
  unbounded. It can suggest a section interval for the checked method.
- Following the full variational equation supports higher-dimensional sections. The planar
  determinant formula reuses the two state tubes and keeps the certificate smaller.
- Hopf alone gives orbits sufficiently close to a bifurcation. The result gives no size for that
  neighborhood, so the library separately checks the return at B = 11/5.
