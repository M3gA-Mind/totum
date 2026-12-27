# particles

The Standard Model: quarks, leptons, force carriers, and the hadrons built from quarks, then the rules for what may turn into what, and the three forces. It builds on `foundations` (`calculus`, `constants`, `matrices`), `quantum` (`angular_momentum`, `dirac`, `magnetic_moments`, `quantum_electrodynamics`, `superposition`), and `nuclei` (`beta_spectrum`, used by `weak_force`).

| Program | What it claims |
| --- | --- |
| [`axions`](axions.totum.py) | The light boson that would settle why the strong force treats matter and its mirror alike: its mass against its scale, and how it turns into two photons. |
| [`electroweak`](electroweak.totum.py) | One force behind electricity and the weak force: charge as a mixture, masses from the Higgs field, and the widths of the W and Z. |
| [`hadrons`](hadrons.totum.py) | All 305 well-established particles made of quarks: charge from quarks, spin read from each particle's number and checked against the quark count, the mass rules of Gell-Mann, and how many antihadrons a hot hadron gas leaves at chemical freeze-out. |
| [`interactions`](interactions.totum.py) | What particles may turn into: charge, baryon number, lepton number, energy, and momentum are conserved. |
| [`massless_limits`](massless_limits.totum.py) | The Weinberg–Witten bounds on massless helicity, from exact rotations and covariant forward limits. |
| [`neutrino_oscillation`](neutrino_oscillation.totum.py) | Neutrinos that change kind as they fly: in empty space the three kinds always add up to one, and from the Sun the chance of arriving as made. |
| [`particles`](particles.totum.py) | The particles of the Standard Model with mass, charge, spin, and lifetime; a hadron's charge and baryon number come from its quarks, and CODATA's proton rest energy is shared with nuclear calculations. |
| [`strong_force`](strong_force.totum.py) | Quantum chromodynamics: the algebra of color, the strength at each energy, counting colors, and confinement. |
| [`symmetries`](symmetries.totum.py) | Free-field phase currents and CPT, Goldstone directions in a radial quartic, canonical mode energy signs, anomalies, and light-hadron isospin and charges. |
| [`weak_force`](weak_force.totum.py) | The force that changes one particle into another: lepton lifetimes, quark mixing, a broken mirror, and matter against antimatter. |

## How to check

```sh
uv run totum src/lib/particles
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.
