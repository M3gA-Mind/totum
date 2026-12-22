---
description: The nuclei layer of the world map: what each program claims, where it holds, and what lies deeper.
---
# The world: nuclei

This page is part of [the world](../world.md), which says [how to read it](../world.md#how-to-read-it). The programs are in [`src/lib/nuclei/`](../../../src/lib/nuclei).

## Nuclei

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `isotopes` | nuclei, as protons, neutrons, and atomic mass | mass number; average atomic weight from abundance | always | `nuclides` | defined |
| `binding` | the energy that holds a nucleus together | mass defect; the empirically fitted mass formula and its surface and Coulomb terms; energy of fission and fusion | the formula suits nuclei of 40 nucleons and more, to 2% | `isotopes` | defined |
| `nuclear_force` | a neutron and a proton in a flat well, with the reach of the pion | the pion's reach, hbar / (m c); a well that binds the deuteron, and one that leaves two nucleons of opposite spin unbound; scattering length, effective range, and the binding energy they imply | slow nucleons in an s-wave; the range 2.1 fm and the depths were fitted, so the effective ranges are checks that are off by 2% and 15% | `schrodinger`, `scattering`, `sources` | defined |
| `nuclear_matter` | protons and neutrons with the same density everywhere, from soft to stiff | energy and pressure from five numbers measured on nuclei; neutrons alone never hold together; the share of protons; sound is slower than light | slow nucleons; measured near the density of nuclei, and a guess far above it | `binding`, `identical_particles`, `sources` | defined |
| `fission` | heavy nuclei that a neutron splits | the parts, and the energy at once and later; how many neutrons come out, and when; how likely nuclei of a reactor are to catch, split, or bounce one; the chance that a chain dies out; certified Bohr–Wheeler stiffness and inverse-speed absorption | small quadrupole distortions of a heavy drop; single s-wave absorption pole with denominator within 1% of threshold for inverse speed | `binding`, `sources` | defined |
| `stopping` | protons passing through liquid water | electronic Bethe–Bloch mass stopping power, compared with eight direct measurements | 4758 to 15243 keV inclusive; largest central difference 4.21%; general derivation open | `particles`, `constants`, `sources` | defined |
| `nuclides` | all 3340 known kinds of nuclei, with mass, half-life, spin, and decays | spins of paired nuclei; which elements have a stable form | as measured up to 2020 | `sources` | defined |
| `shell_model` | protons and neutrons on levels of their own | the magic numbers; spin and parity of a nucleus | one nucleon outside a closed or nearly closed shell | `wells` | defined |
| `decay` | unstable nuclei and particles, with a half-life | exponential survival halves after one half-life and obeys the first-order rate; alpha, beta, positron, capture, and double beta decay; energy released; chains | nonnegative time and positive half-life for the survival proof; there are many nuclei, or the answer is a chance | `interactions` | defined |
| `alpha_tunnelling` | an alpha particle behind a wall of charge | half-life from the energy | heavy nuclei, to a factor of about 100 | `semiclassical`, `wells` | defined |
| `beta_spectrum` | an electron and a neutrino that share energy | the shape of the spectrum; the lifetime of the neutron | allowed decays, with slow-electron corrections | `weak_force`, `sources` | defined |
| `gamma_decay` | excited nuclei that give out light | which waves are allowed; rates for each kind; recoil | one nucleon moves; real rates can differ greatly | `light`, `sources` | defined |
| `nuclear_reactions` | nuclei that collide, and the compound nucleus they can form | thresholds; fusion through the barrier; chain reactions; the Hauser–Feshbach share of each exit of a compound nucleus | energies near the Gamow peak; for the compound nucleus, an average over many resonances with no width fluctuations or direct reactions | `alpha_tunnelling` | defined |
| `gamma_decay` | excited nuclei that give out light | which waves are allowed; rates for each kind from a reduced strength B(EL); recoil; quadrupole deformation beta, intrinsic Q0 and first-2+ mean life from B(E2) | one nucleon moves for the Weisskopf rates, which real rates can exceed greatly; beta for even-even nuclei with a charge spread evenly to a surface at R0 = 1.2 A^(1/3) fm | `light`, `sources` | defined |
| `nuclear_reactions` | nuclei that collide | thresholds; fusion through the barrier; chain reactions | energies near the Gamow peak | `alpha_tunnelling` | defined |
