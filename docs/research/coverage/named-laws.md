# Named laws

- **Status:** Audit, part of [Coverage](README.md).
- **Date:** 2026-12-19

Wikipedia lists scientific laws
[named after people](https://en.wikipedia.org/wiki/List_of_scientific_laws_named_after_people). Of
these, 101 entries are about physics or chemistry: **99 are covered, 2 in part, and 0 not at all**.

The list is a yardstick that nobody here chose, and not a fair one. It leaves out laws without a
name on them, and counts Bernoulli and Umov alike. Left out of the count are mathematics, computing,
geology, weather, biology, rules of thumb, and fits to groups of galaxies or planets. Laws that share
one entry count once, and six fits for how metals bend and break count as one.

## Covered

The program named holds the law or a theorem that shows it.

| Law | Program |
| --- | --- |
| Ampère's circuital law | `electromagnetism` |
| Archimedes' principle | `fluids` |
| Arrhenius equation | `kinetics` |
| Avogadro's law | `gases` |
| BBGKY hierarchy | `crowd_correlations` |
| Beer-Lambert law | `solutions` |
| Bell's theorem | `spin` |
| Bernoulli's principle | `fluids` and `compressible_flow`, from the steady Euler energy balance |
| Biot-Savart law | `currents` |
| Bogoliubov transformation | `paired_excitations` |
| Born's law | `superposition` |
| Boyle's law | `gases` |
| Bragg's law | `solids` |
| Carnot's theorem | `thermodynamics` |
| Chandrasekhar limit | `stars` |
| Charles's law | `gases` |
| Coulomb's law | `electrostatics` |
| Curie's law | `magnetic_materials` |
| Curie-Weiss law | `magnetic_materials` |
| D'Alembert's paradox and principle | `ideal_flow` and `guided_motion` |
| Dalton's law | `gases` |
| Darcy's law | `seeping_flow` |
| Dirac equation | `dirac` |
| Doppler effect | `waves` |
| Ehrenfest's theorem | `time_evolution` |
| El-Sayed rule | `glowing_molecules` |
| Einstein's relativity | `einstein_equations` |
| Faraday's laws | `electromagnetism` |
| Faxén's law | `uneven_flow` |
| Fermat's principle | `least_time` |
| Fermi's golden rule | `perturbation`, `time_evolution` |
| Fick's law | `diffusion` |
| Fourier's law | `heat_flow` |
| Gauss's law | `electromagnetism` |
| Gay-Lussac's law | `gases` |
| Gibbs-Helmholtz equation | `heat_and_pressure` |
| Graham's law | `effusion` |
| Green's law | `shoaling_waves` |
| Haüy's law | `crystal_shapes`, with a universal rational-intercept certificate and a separate optical calcite check |
| Heisenberg's uncertainty principle | `matter_waves` |
| Hellmann-Feynman theorem | `energy_slopes` |
| Helmholtz's theorems | `ideal_flow` |
| Henry's law | `solutions` |
| Hess's law | `thermodynamics` |
| Hohenberg-Kohn theorem | `density_and_potential` for spinless fermions on an open chain |
| Hooke's law | `elasticity` and `solids` |
| Hollomon, Ludwik, Swift, Voce, Zener-Hollomon, and Basquin (fits for bending and breaking of metals) | `bent_metals` |
| Hopkinson's law | `magnetic_circuits` |
| Hubble's law | `expansion` |
| Hund's rules | `atomic_terms` |
| Huygens-Fresnel principle | `near_diffraction` |
| Joule's laws | `circuits`, `heat_and_pressure` |
| Jurin's law | `surfaces` |
| Kasha's rule | `glowing_molecules` |
| Kepler's laws | `orbits` |
| Kirchhoff's laws | `circuits`, `heat_flow` |
| Lagrangian points | `tides` |
| Lambert's cosine law | `rough_surfaces` |
| Langmuir equation | `catalysts` |
| Lamm equation | `settling` |
| Kopp's law | `heat_of_compounds` (elemental Debye range and residuals against measured solid heat capacities) |
| Larmor formula | `radiating_charges` |
| Le Chatelier's principle | `heat_and_pressure` |
| Leidenfrost effect | `hovering_drops` |
| Lenz's law | `electromagnetism` |
| Mach reflection | `leaning_shocks` |
| Maupertuis's principle | `fixed_energy_paths` |
| Maxwell's equations and relations | `electromagnetism`, `maxwell` (including monochromatic fields in matter), `fundamental_thermodynamics` |
| Mitscherlich's law | `crystal_shapes`, 12 of 13 same-anion pairs within 15% of the smaller cation radius share a form. RbCl/CsCl is the exception. The program also compares Vegard interpolation for cubic cells below 10% edge mismatch, within 0.5% of the mean. |
| MSW effect | `neutrino_oscillation` |
| Nernst equation | `electrochemistry` (thermodynamic voltage and kinetic proof), `electrode_kinetics` (zero-current balance) |
| Newton's laws | `mechanics`, `heat_flow` |
| Noether's theorem | `least_action` |
| Ohm's law | `circuits` |
| Ostwald dilution law | `acids` |
| Pascal's law | `fluids` |
| Pauli exclusion principle | `identical_particles` |
| Planck's law | `statistical_mechanics` |
| Poiseuille's law | `viscous_flow` |
| Raman scattering | `molecular_spectra` |
| Raoult's law | `solutions` |
| Saha equation | `statistical_mechanics`, `starlight`, `plasma`, `oldest_light` |
| Schrödinger equation | `schrodinger` |
| Seebeck effect | `transport`, `heat_to_voltage` |
| Sérsic's law | `galaxy_shapes` |
| Sommerfeld-Kossel law | `stripped_atoms` |
| Snell's law | `optics` |
| Sokolov-Ternov effect | `self_polarizing_beams` |
| Stefan-Boltzmann law | `statistical_mechanics` |
| Stokes' law | `viscous_flow` |
| Stoletov's law | `photocurrents` |
| Torricelli's law | `fluids` |
| Umov effect | `rough_surfaces` |
| Van der Waals equation | `gases` |
| Von Neumann entropy | `mixed_states` |
| Vlasov equation | `plasma_waves`, `charged_crowds` |
| Weinberg-Witten theorem | `massless_limits` |
| Wien's law | `statistical_mechanics` |
| Young-Laplace equation | `surfaces` |

### Measurement checks

- In `uneven_flow`, three measured lags in slow pipe flow exceed the wall-free curvature
  prediction by 2.56, 2.68, and 7.75 percentage points. The authors timed the moving sphere.
  The wall and possible settling affect the lag, so a direct force measurement that isolates
  the curvature term is still open.
  [Goldsmith and Mason (1962), Table II](https://www.scribd.com/document/741490563/1962-Goldsmith-Mason-The-flow-of-suspensions-through-tubes-I-single-spheres-rods-discs)
- In `shoaling_waves`, a free long wave in the Delft flume reached 25.9 mm where Green's depth
  scaling gives 19.5 mm. The two gauges imply an exponent near −0.50 versus −0.25. At the
  shallowest wet gauge the wave was 74% lower than the scaling predicts. The plotted wave
  exceeds the law's small-height limit. An exponent check within the range is still open.
  [Van Dongeren et al. (2007), Fig. 9](https://repository.tudelft.nl/file/File_7e9bfd27-f55d-47a7-8b1b-8b8f17000377#page=11)
- In `effusion`, the measured helium/argon conductance ratio through a 184 nm hole at about
  1 kPa and 296.30 K was 3.05 versus 3.16 predicted, 3.7% low. The ratio compares mass
  scaling in molecular flow through the same pore.
  [Ierardi et al. (2014), Tables 1 and 2](https://www.sciencedirect.com/science/article/pii/S0263224114003972)

## Limits of the light measurements

- **Fermat.** At 532 nm, the stationary path into water misses the five observed mean angles
  by −0.15°, −0.33°, +0.46°, +0.02°, and +0.12° at nominal incidence angles of 20° through
  60°. The angles come from a 1° protractor and the index comes from a separate interferometer
  on distilled water. The water temperature and purity of the angle experiment are unspecified,
  and the mirage still has no measured path. [Samuri et al., Table 1(b)](https://iopscience.iop.org/article/10.1088/1361-6552/ae2e73/pdf#page=7), [Chen et al., Table 1](https://opg.optica.org/ao/abstract.cfm?uri=ao-52-16-3655)
- **Umov.** The normal albedo and maximum polarization of two sites in Palus Somnii at 600 nm
  have products that differ by 1.9% of their mean. Between Mare Tranquillitatis and Proclus,
  albedo rises by a factor of 2.81 and polarization drops by 3.68. The products differ by 26.6%,
  outside the law's quarter-wide albedo range. Dollfus and Bowell's fit to the lunar observations
  has polarization proportional to albedo to the power −1.38, steeper than −1.
  [Dollfus and Bowell, Table 4 and Eq. 6](https://articles.adsabs.harvard.edu/pdf/1971A%26A....10...29D#page=15)
- **Asteroids.** Ivar was outside Cellino's 15-object fit. Its measured inversion slope gives
  0.246 on that line, 0.044 below the photometric/radar albedo of 0.29(3). Ivar's measurements
  do not reach the polarization peak. A direct comparison of peak polarization with albedo for
  comparable asteroid surfaces remains open. Ito et al. had measurements short of Phaethon's
  peak. Ishiguro et al. observed Icarus around its peak, but used the slope-albedo law for
  their quoted albedo. They also report a wide spread in independent albedo estimates.
  [Cellino et al., Table 2](https://arxiv.org/abs/1506.00554), [Selmi et al., Table 4](https://doi.org/10.3847/PSJ/ada563), [Ito et al., Figs. 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6021421/), [Ishiguro et al., §4.2](https://iopscience.iop.org/article/10.3847/1538-3881/aa8b1a/pdf#page=6)

## In part

| Law | What is there |
| --- | --- |
| Boltzmann equation | relaxation-time approximation in `transport` |
| Markovnikov's rule | propene, isobutene, 1-butene and 2-butene by sourced cation energies, with a measured ionic HBr split for 1-butene. Styrene is outside the energy comparison because the [open 2-phenylethyl cation has no local gas-phase minimum](https://noah.nrw/ubbihs/download/pdf/5105943#page=24). 2-Methyl-2-butene, methylenecyclohexane, 1-methylcyclohexene and 2-pentene lack complete sourced energy sets. Peroxide and CF3 cases are outside the law's range. |

## Missing


## Matter in fields

The library also covers these relations. This table is outside the named-law count above.

| Law | Program |
| --- | --- |
| Lorentz permittivity, Clausius–Mossotti and Lorentz–Lorenz, Sellmeier dispersion, AC Drude, Debye relaxation | `dielectrics` |
| Prism minimum deviation | `optics` (bounded calculation, general certificate open) |
| Lorentz Kramers–Kronig | `dielectrics` (both relations with supplied principal values, general certificate open) |
