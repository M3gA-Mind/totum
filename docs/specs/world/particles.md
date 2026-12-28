---
description: The particles layer of the world map: what each program claims, where it holds, and what lies deeper.
---
# The world: particles

This page is part of [the world](../world.md), which says [how to read it](../world.md#how-to-read-it). The programs are in [`src/lib/particles/`](../../../src/lib/particles).

## Particles

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `particles` | quarks, leptons, force carriers, the Higgs boson, antiparticles, and common hadrons; mass, charge, spin, and lifetime; CODATA rest energies for the proton, neutron, and deuteron | a hadron's charge and baryon number come from its quarks | always | `sources` | defined |
| `interactions` | decays and collisions, as particles in and particles out | conservation of energy, momentum, charge, baryon number, and lepton number; a decay has two products or more, and they weigh less than what decays | always, as far as anyone has seen; each lepton family alone is not conserved by neutrinos | - | defined |
| `hadrons` | all 305 well established particles made of quarks, with masses and widths | charge, spin, and baryon number from quarks; the mass rules of Gell-Mann; thermal yields at chemical freeze-out, where an antihadron trails its hadron by e^(-2 mu / T) | well established particles only; yields in the Boltzmann limit of a grand canonical hadron gas | `strong_force`, `sources` | defined |
| `strong_force` | quarks and gluons in three colors | the algebra of color; the strength at each energy; counting colors; confinement as a string | two loops, so energies well above 1 GeV; the strength is solved between 0.01 and 1.5 and anything else is refused | `sources` | defined |
| `symmetries` | free scalar and Dirac fields, a radial quartic potential, and light hadrons | phase currents, the O(N) Hessian and its N - 1 massless directions, finite-mode energy signs, CPT, isospin ladders, and Gell-Mann–Nishijima | nonnegative free-field mass, positive mode frequencies, a global quartic with positive stiffness and vacuum radius, and light valence flavors in the isospin limit | `dirac`, `klein_gordon`, `matrices`, `hadrons`, `particles`, `counting` | defined |
| `weak_force` | left-handed particles, and how quarks mix | lifetimes of the muon and tau; the rare decay of the pion; a broken mirror; matter against antimatter | energies far below the mass of the W | `electroweak`, `sources` | defined |
| `electroweak` | the W, Z, photon, and the Higgs field | masses from the Higgs field; widths of the W and Z; charges that cancel | tree level, with the largest corrections; fermion mass at most one twenty-fifth of the Z mass for the pair-width comparison | `sources` | defined |
| `neutrino_oscillation` | three kinds of neutrino and three masses | change on the way, in empty space and in the Sun | they move at nearly the speed of light, as every neutrino seen so far did | `weak_force`, `sources` | defined |
| `massless_limits` | massless helicity states and elastic matrix elements | Weinberg–Witten bounds from exact rotation phases | finite helicity, covariant conserved current or stress tensor, and the spacelike forward normalization | - | defined |
| `axions` | the light boson that would keep the strong force even-handed, its scale, and its coupling to two photons | the mass times the scale is 5.70(7) micro-eV times 10^12 GeV; the coupling to photons is (alpha/2 pi f_a)(E/N - 1.92) | a scale above zero, and a ratio of anomalies not below zero; the leading-order relation it is held against is one order in the chiral expansion, about two parts in a hundred higher | `particles`, `strong_force`, `constants` | defined |
