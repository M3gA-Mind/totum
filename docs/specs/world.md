# The world

- **Status:** Accepted. Defined rows describe library programs. Planned rows record [what is still missing](#what-is-still-missing).

This map describes the physical world in [`src/lib/`](../../src/lib). It lists what each theory claims, where it applies, and which deeper theory takes over. Add a proposed program to the [planned-program map](world/gaps.md#planned-programs) before writing it.

The [December coverage audit gaps](world-audit-gaps.md) list the textbook topics and the core laws each group would use.

Each law is core, empirical or derived; [law standing](law-standing.md) says how to choose.

The [law derivation graph](https://tinyhumansai.github.io/totum/derivations/) follows individual proofs. For example, in `effusion`, `maxwell_mean_speed` and `flux_to_a_hole` give `effusive_flux`, which gives `graham` when applied to two gases at the same temperature and density. The graph also lists laws still awaiting classification.

## How to read it

- **Things and state:** what exists at this level, and what you must know to describe it.
- **Laws:** what the program claims.
- **Holds when:** its range. "Always" means that no exception is known.
- **Deeper theory:** the program it should agree with inside that range. A dash means that the library has nothing deeper.
- **Status:** `defined` if the program holds everything in its row, `partial` if it exists but lacks some of it, and `planned` if it does not exist.

Each approximate theory has a theorem that builds on its deeper theory, where the library has both. A test checks that the two programs are linked. Where a range can be computed, using a law outside it is an error. [Shortcuts and ranges](ranges.md) lists those ranges, and the formulas that were compared with raw physics.

Each layer is a folder in `src/lib/`. Use a program by its unique name, as in `use("gases")`.

Use `use("constants").speed_of_light` for the SI value, `use("particles").electron.mass` for the CODATA electron mass, and `use("orbits").sun.temperature` for the IAU nominal solar temperature. The nominal Earth used in `orbits` has the IAU radius. For Earth's other radii, choose the mean, NASA equatorial or polar, WGS 84 equatorial, or IGRF reference radius in `constants` according to the model. `use("expansion")` supplies today's measured background temperature, Planck's redshift at last scattering, and Planck's fitted dark-energy equation of state. Published reference values can also check a calculation. For example, `hydrogen` compares its calculated Bohr radius with `use("constants").bohr_radius_codata`.

Pass counts, indices and integer charges as integers, such as `0` or `1`. Library calls refuse Boolean numbers with a named `ChemError`. Parameters declared to accept truth values still take `True` and `False`. See [the numeric limits](language/limits.md#numbers-and-amplitudes).

## Layers

Each layer of the library has its own page, from the foundations to the Earth. A test reads the tables of every page listed here, in this order, and the site's library page shows them the same way.

- [Foundations](world/foundations.md)
- [Particles](world/particles.md)
- [Quantum](world/quantum.md)
- [Quantum information](world/information.md)
- [Nuclei](world/nuclei.md)
- [Atoms](world/atoms.md)
- [Chemistry](world/chemistry.md)
- [Biochemistry](world/biochemistry.md)
- [Genetics](world/genetics.md)
- [Cells](world/cells.md)
- [Life](world/life.md)
- [Matter in bulk](world/bulk.md)
- [Fields](world/fields.md)
- [Motion](world/motion.md)
- [Astronomy](world/astronomy.md)
- [The cosmos](world/cosmos.md)
- [Earth](world/earth.md)

## Experiments

Each program in [`examples/experiments/`](../../examples/experiments) uses the programs listed
for it here. Tests require the programs in the library tables to be defined.

| Experiment | Needs |
| --- | --- |
| double slit | `decoherence`, `particles`, `superposition`, `matter_waves`, `probability` |
| photoelectric effect | `light`, `particles` |
| Stern-Gerlach | `spin`, `probability` |
| Bell test | `spin`, `probability`, `errors` |
| hydrogen spectrum | `hydrogen`, `light` |
| tunnelling | `wells`, `particles` |
| Rutherford scattering | `electrostatics`, `mechanics`, `isotopes` |
| radioactive decay | `decay`, `isotopes`, `probability` |
| blackbody radiation | `statistical_mechanics`, `stars` |
| muon lifetime | `particles`, `spacetime`, `decay` |
| orbit of Mercury | `orbits`, `curved_spacetime` |
| pendulum | `oscillations`, `mechanics` |
| mass and energy | `binding`, `relativity`, `isotopes`, `light`, `calculus`, `simulation` |
| Chicago pile | `fission`, `decay`, `nuclear_reactions`, `simulation` |
| Trinity test | `blast_waves`, `nuclear_reactions`, `simulation`, `fission`, `moving_gas` |
| Michelson Morley | `spacetime`, `orbits`, `simulation` |
| oil drop | `viscous_flow`, `fluids`, `simulation`, `diffusion` |
| weighing the Earth | `mechanics`, `oscillations`, `orbits`, `simulation` |
| eclipse of 1919 | `curved_spacetime`, `einstein_equations`, `orbits`, `simulation` |
| falling light | `curved_spacetime`, `light`, `relativity`, `simulation`, `noise` |
| Compton scattering | `photon_scattering`, `light`, `particles`, `simulation`, `interactions` |
| electron diffraction | `matter_waves`, `solids`, `optics`, `superposition`, `simulation` |
| Franck Hertz | `light`, `hydrogen`, `simulation` |
| Brownian motion | `diffusion`, `simulation` |
| burning mercury | `conservation`, `gases`, `matter`, `simulation`, `equilibrium` |
| first exoplanet | `exoplanets`, `orbits`, `simulation` |
| galaxies that flee | `distances`, `expansion`, `simulation` |
| star around our black hole | `curved_spacetime`, `orbits`, `expansion`, `simulation` |
| picture of a black hole | `black_hole_paths`, `rotating_black_holes`, `curved_spacetime`, `expansion`, `orbits`, `simulation` |
| glow of the universe | `oldest_light`, `expansion`, `errors` |
| turning nuclei | `magnetic_moments`, `physical_qubits` |
| two photons at a mirror | `quantum_light`, `constants` |
| hidden magnet | `geometric_phase`, `superconductivity`, `constants` |
| quantum eraser | `decoherence`, `matrices` |
| three photons | `entanglement`, `mixed_states`, `matrices`, `errors` |
| teleportation | `quantum_light`, `matrices`, `constants` |
| Keio glucose | `ecoli_core`, `sources` |

## What is still missing

The [planned-program map](world/gaps.md#planned-programs) lists proposals by layer and gives the theories they need. The [gaps in the library](world-gaps.md) explain the limits of existing programs. The [coverage audit](../research/coverage/README.md) proposes what to build first.

## What nobody knows

The library cannot define these, and does not guess:

- **Dark matter:** what makes up most of the mass in galaxies.
- **Dark energy:** why the expansion of the universe is speeding up.
- **Quantum gravity:** how gravity works where quantum effects matter, as inside black holes and at the very start of the universe.
- **Measurement:** why a quantum measurement has one outcome. The library uses the Born rule, which predicts the chances without explaining them.
- **More matter than antimatter:** how the early universe came to be lopsided.
- **Neutrino masses:** their values. Only the differences between their squares are measured.
- **Genotype to phenotype:** which trait, or which disease, a given genome produces. Over half of the variants in ClinVar are of uncertain clinical significance, even where an effect on a molecule is measured, and the methods that estimate a causal effect from genetics rest on assumptions that no data can test.
- **The glass transition:** whether a liquid that is cooled slowly enough would meet a true phase transition into an ideal glass at about the Kauzmann temperature, or whether it only freezes in and nothing happens below. The viscosity of many liquids fits a law that is infinite at a temperature T0, but the data stop 30 K or more above it, so it is not known that the viscosity ever diverges. Kauzmann's argument says the entropy of the liquid would meet the crystal's, and nobody can wait long enough to see what stops it.
- **Enzyme rates:** the turnover number of most enzymes. Even in *E. coli*, the best-studied organism, about nine in ten pairs of an enzyme and its reaction have never been measured.

## What cannot be computed

Known laws do not make everything computable. Describing many quantum particles exactly takes effort that grows exponentially with their number, so a glass of water cannot be simulated from its electrons. A full state of qubits stops at 12 here if every outcome can happen, and only circuits without an eighth of a turn go further. Large magnets without a simple pattern, and the states behind the fractional quantum Hall effect, are out of reach for the same reason. A theorem about qubits is checked for the number of them that it names, and its docstring says why a finite check covers every state, where it does.
Turbulent and chaotic motion loses its predictability over time.

Each experiment uses the level of theory that suits it. Whole-cell models list selected processes and often borrow constants from other organisms. They help identify gaps in understanding but have no computed range for prediction.

## Outside this map

The map covers specific models of living systems and the Earth. For a person's genome, the library covers variants with a measured effect on a molecule. See [ADR 51](../adr/0051-describe-the-chemistry-of-life.md) and [ADR 79](../adr/0079-map-life-earth-and-statistics.md). The [limits of cell models](cell-model-limits.md) explain what whole-cell and patient-level predictions would need.
