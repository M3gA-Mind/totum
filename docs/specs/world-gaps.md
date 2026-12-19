# Gaps in the library

These are known to science and are not in the library yet, or only in part. An
[audit](../research/coverage/README.md) compares the library with outside lists, subject by subject,
and proposes an order for filling the gaps:

- **Quantum fields in general.** Electrodynamics has two processes at the lowest order and the
  magnetism of the electron, whose higher terms are quoted and not derived. The masses of
  hadrons are quoted too, as computing them takes a supercomputer.
- **Larger molecules.** Coupled clusters reach about 30 outer electrons, as in benzene. Orbitals
  alone reach 66, as in anthracene (`examples/anthracene.totum.py`), by leaving out the pushes
  between two pairs of orbitals that the bound of Schwarz puts under 1e-8 hartrees, and counting
  each left-out block in the bound of the energy. That took 80 seconds instead of 118, and the
  energy agrees with PySCF to 1e-8 hartrees, within a bound of 4e-6. A trial run (not kept) took
  the density functional PBE to anthracene in 47 more seconds, 1.2e-3 hartrees from PySCF, as
  the points are an estimate with no bound. The short cut saves under half of the time, as the
  rest goes on the steps that treat every push alike and on the search for orbitals. Far electrons
  hardly noticing each other is still missing as a way to add pushes up without making them
  (multipoles). So are coupled clusters with unpaired electrons, coupled clusters past benzene
  (what is left out grows their bound by a factor of about 10^4, so only far molecules gain), and
  molecules with atoms heavier than oxygen. Heavy atoms would also need relativity.
- **Many atoms that sway together.** `swaying_together` now keeps every swing at once for any number of
  atoms that are one charge on a spring each, with a certain bound on the energy. Pairs and triples
  are its first two orders, and are checked against it. Three argon atoms in a line pull 1.33 times what
  the triple formula says, and in a triangle push 0.90 times as much. An atom before a needle of four
  is pulled more than the pairs say, and before a square less, as Gatica and others find. Missing: a
  published number to hold the many-body energy against (only signs were read); atoms of molecules, with the
  sizes of `cloud_attraction`; crystals, which need a sum over a lattice and not a matrix; atoms that
  touch, where the model has no overlap or exchange; a different frequency for each direction; light taking time to cross.
- **Nuclear forces.** A flat well and the reach of the pion bind the deuteron and leave the singlet pair
  unbound, but the well was fitted, and its effective ranges are 2% and 15% off. Missing: the tensor force,
  so the quadrupole moment of the deuteron; the repulsion at short range; forces between three nucleons;
  and the force from the quarks. The shell model, the mass formula, and a formula for even matter that was
  fitted to nuclei still stand in for the force in larger nuclei.
- **Magnets.** Magnets that remember and their domains are in `remembering_magnets`, but a grain is
  one easy axis without heat, and many grains that talk to each other, and real coercive fields
  (Brown's paradox), are missing. Antiferromagnets are held only in mean field and for 4 neighbours
  (`opposite_spins`): the sublattice order below the Neel point, the susceptibility along the axis,
  and a Landau diamagnetism held against counted levels are not.
  Moving charges push each other only by Coulomb's law, as a magnetic force between two of them needs
  a field that carries momentum, and no field is followed in time.
- **Everyday mechanics.** Friction is Coulomb's, with two measured pairs of metals, and not the
  friction of wet, lubricated, or rolling contact. Swings with drag that grows with speed are there,
  but not drag that grows with the square of the speed, and a push that is not a single sine.
- **Alloys.** `alloys` has the regular solution (its gap, spinodal, and binodal), the lever rule, the lens of an
  ideal copper-nickel alloy, and eutectics of bismuth-cadmium and lead-tin, with the size rule of Hume-Rothery. Nature
  disagrees in three places, and the program says so: the ideal lens is 3 times narrower than the melting ranges quoted for
  two cupronickels (alloys with iron and manganese; the table has no uncertainty), the bismuth-cadmium eutectic is
  11 K colder than the assessed 146 C, and lead-tin 100 K too cold. No table of measured liquidus and solidus points of
  copper and nickel could be read at its source, so only those two quoted ranges and the melting points are compared.
  Missing: a heat of mixing worked out from the atoms (Omega is a number that is given); a liquid or a solid that is
  not ideal (Redlich-Kister, or Omega for each phase); solid solubility at a eutectic, compounds, peritectics, and the
  phase rule for three metals; an exact solution for the three-dimensional Ising critical point, which `order_in_three_dimensions` only brackets and estimates; and radii of lead, tin, and bismuth in the same table as the others.
- **Heat that flows.** `convection` works out when a layer between two free surfaces churns, exactly,
  and bounds it from above between two rigid plates, and it finds the cooling of a body in a flow
  and the largest heat flux of a boiling pool. Missing: the lower bound for rigid plates (the number
  1708 in `heat_flow` is still the published one), a Nusselt number worked out and not quoted, a
  comparison of the Nusselt number with measurements (no table of measured laminar flat-plate heat
  transfer could be read at its source), a comparison of Zuber's flux with a heater large enough for
  its range (one measured 12 mm heater is compared, outside the range, and passes 19% more than
  Zuber's number), heat carried by flow
  through a pipe, the rate of heat in bubbling boiling (Rohsenow), and the edges of Nukiyama's
  regimes, which are quoted.
- **Chemistry in water and on surfaces.** Ion pairs are covered for magnesium sulfate only (`ion_pairs`), at
  0.25 and 0.5 mol/kg; other salts that pair, and any salt stronger than 0.2 mol/kg that does not pair
  (sodium chloride past 0.5 mol/kg), are missing. Mixtures of acids are covered in `titrations`, but no
  measured mixture was held against it. Soaps are covered for the sodium alkyl sulfates in pure water: the
  critical micelle concentration and the tension above it, and not the size or shape of the micelle, the
  Krafft point, salt, or other heads. The strength of a hydrogen bond is covered for the water dimer by two
  dipoles, which miss the measured binding by a fifth; its repulsion, induction, and dispersion are missing.
  Reactions on metals
  are missing. Swings of molecules with more than two atoms are covered by
  `normal_modes` for four small molecules with few orbitals. Missing: more orbitals or dodging electrons
  for them (so that the 10 to 55% is not an error of the orbitals), molecules in a solvent, and the
  width of a swing, which makes the fundamentals measured lower than the harmonic ones found here.
- **Organic reactions.** Named kinds of reactions are covered, and which product wins where that was
  measured. What happens in any flask, and how much a reaction yields, are not. Missing too are the side
  that a group adds from, metals that join carbon atoms, and the planning of a synthesis.
- **Quantum computers that make mistakes.** Faulty readings and faulty gates are covered for one kind of code: a
  line of 3, 5, or 7 qubits against bit flips, whose loss is summed exactly over every fault, with the best
  decoder over all rounds, a circuit of controlled flips, and the decoder that mends each round (which makes
  longer lines worse). The size that a target loss asks for is worked out from the form of Fowler and others,
  which is quoted, with the thresholds that were read in the papers: Dennis and others (0.1094, repetition code,
  equal chances) and Fowler and others (0.57% per step, surface code, their circuit), and the experiments of
  Google Quantum AI (2023, 2024). A repetition-code threshold of about 3% and a circuit-level surface-code
  threshold of about 1% were looked for in those papers and not found, so they are not used. Missing are the
  surface code under faults (too many faults to sum), phase flips, the threshold itself (it needs lines and
  rounds that grow together, past 16 readings, so no crossing is shown here), and programs sent to real
  hardware.
- **Matter in bulk.** Bands in three dimensions are covered for silicon and germanium only, from a fitted potential (empirical pseudopotential method) with plane waves that are not yet converged; no band of another crystal, no tight binding, no spin-orbit coupling, and no band from a potential that is worked out and not fitted. Transistors are covered for the MOSFET in the square-law model only (`semiconductors`): no measured transistor is compared, weak inversion (below threshold), short channels beyond a speed limit, and bipolar transistors are missing. Germanium, silicon, and gallium arsenide have carriers from their gaps (silicon 18% under its lowest printed figure). Polymers are covered for one kind of chain only: branched, ring, and copolymer chains, chains in a melt that tangle, crystallising chains, and the flow of a polymer (viscoelasticity) are not. No
  plasma is followed charge by charge. Order is worked out exactly for spins on a line and a flat sheet. For
  a cube of spins (`order_in_three_dimensions`) it is bounded and estimated, not solved: the critical
  coupling lies between two proved walls, a series counted here finds it to 0.4% to 1.2%, and the
  exponents are quoted from the bootstrap and agree with Monte Carlo and with three fluids. Missing:
  a derivation of the exponents (the renormalization group), amplitudes, the specific heat, other lattices
  (only the quoted gamma of the body-centred one), and spins that are not Ising spins.
- **Glasses.** `glasses` has the two fits of viscosity, each tied to the range and the liquid it was made on
  (silica, glycerol, o-terphenyl), fragility, how the glass transition moves with the cooling rate, the
  Kauzmann temperature of o-terphenyl, and the time glass takes to flow (the cathedral-window myth). Nature
  disagrees in three places: the fit of glycerol puts its glass transition 9 K under the measured 190 K, and
  runs 25% and 49% high above its range; the two measurements of silica give barriers of 712 and 480 to 614
  kJ/mol; and the cooling-rate rule gives 2.4 K per decade for o-terphenyl against a general "3 to 5 K". Missing:
  a rate-by-rate measurement of the glass transition, the Kauzmann temperature of glycerol worked out from its
  heat capacity (it is quoted from a table), glass that has aged (non-equilibrium viscosity), metallic and
  polymer glasses, the heat capacity jump from a model, and a measured viscosity of any glass at room
  temperature (Vannoni's silica flats give 6e17 Pa s from a nanometre of sag; the medieval glass of
  Gulbiten gives 1e24 to 1e25 from a model, and no one has settled which).
- **Fluids with depth.** Fluid is followed as a flat sheet, so there is no turbulence, and nothing
  that floats pushes back on it.
- **Slow noise.** `flicker_noise` has 1/f noise from traps spread in log time, and Hooge's law. It
  does not explain why alpha_H is near 2e-3, which is not known in general, and it has no MOSFET
  or other device measurement: no source with a corner frequency and the sizes of the device was read.
  Its only comparison is the gold films of Hooge and Hoppenbrouwers (1969), taken from the review of
  1981. A world still follows no random kicks. Nor can a `Quantity` know that two errors have the same
  cause; `errors` takes that from the program.
- **The early universe.** Inflation and the heights of the peaks in the oldest light are missing. Light
  nuclei are followed up to beryllium-7, and atoms with two levels. The small corrections
  to the decay of neutrons, which add 1.84% to helium, are quoted and not worked out.
- **Giants, and how stars die.** Stars age until the hydrogen in their middle runs out. `giants`
  now burns the helium in the middle: the rate of three heliums making carbon is worked out from
  the masses of nuclei, and agrees to 11% with a fit; the core that cannot cool, so a flash must
  run away; and the lightest helium star that heats itself enough, 0.52 suns where models flash at
  0.48 to 0.50. The tip of the giants (the mass of the core, its light, and its magnitude in the
  I band, which agrees with the measured -4.05) and the horizontal branch are read from models, not
  worked out, and the white dwarf that each star leaves is read from clusters. Still missing: the
  flash itself, the shells that flash later and the loss of mass, burning of carbon and oxygen,
  which stars end as neutron stars and which as black holes, and stars lighter than 0.9 suns.
  `small_stars` has red dwarfs of 0.35 suns or less as balls that boil all through, with their size
  set by burning, and an edge for fusion at 0.07 to 0.083 suns, next to 0.070 to 0.077 in detailed
  models. Its sizes are rough: CM Draconis comes out 0.5% to 7% too large, and stars of 0.6 suns 18%
  too small. Missing there are why 0.35 suns is the edge of boiling (the cool gas of a red dwarf has
  no opacity here), atmospheres, spots, and how brown dwarfs cool. How fast gas boils near a surface
  and helium that sinks are missing too. The opacity of gas is read from tables. `dust` has the dimming and
  reddening of starlight by dust, from a measured gas per dust and a measured curve, with no grains
  worked out: what the grains are made of, their sizes, and the infrared and ultraviolet curves are
  missing. The shape of the dark matter around a galaxy is missing too.
- **How planets form and change.** They are given as they are today. `tidal_friction` has the time that
  a tide takes for the Moon and the Earth, for a lag of fixed angle, with its k2 / Q taken from laser
  ranging, so that the Moon's past is not predicted: today's friction puts it at the Earth 1.5 billion
  years ago, and the oceans of today are anomalously lossy. Missing are the seas themselves (basins,
  resonance, how the friction changed), the Sun's tide, the tilt and the eccentricity of the orbit,
  and friction in rings and in moons other than ours. So are air and weather.
- **Matter of neutron stars.** The force between neutrons is taken from nuclei and carried on to matter
  ten times denser, so the heaviest star is only known to lie between 1.5 and 2.1 suns. The crust,
  muons, and particles with strange quarks that may appear in the middle are missing.
- **Strong gravity in motion.** Merging black holes and the collapse of a star need a supercomputer.
  So do the jets of black holes, which need magnetic fields in moving gas.

## Six-area audit gaps (2026-12-19)

The [coverage audit](../research/coverage/README.md#six-area-audit-2026-12-19) records what
was checked and how. Each row names the core law that the proposed work would use.
The topic links lead to the leaf issues.

| Area | Likely core law | Gaps and partial coverage |
| --- | --- | --- |
| [Thermodynamic identities](https://github.com/tinyhumansai/totum/issues/352) | Fundamental thermodynamic relation | Gibbs–Duhem, all Maxwell relations, phase rule, Joule–Thomson, stability, and engines beyond Carnot. Zeroth and third laws, Clausius inequality, and Joule expansion are partial. |
| [Ensembles](https://github.com/tinyhumansai/totum/issues/353) | Partition function | Grand canonical ensemble, Sackur–Tetrode, Gibbs paradox, equipartition, virial expansion, and Sommerfeld heat capacity. Existing partition functions cover particular systems. |
| [Non-equilibrium](https://github.com/tinyhumansai/totum/issues/354) | Langevin and Fokker–Planck equations | Einstein relation, fluctuation–dissipation, Kramers escape, Onsager and Green–Kubo relations, and Jarzynski and Crooks fluctuation relations. |
| [Transport](https://github.com/tinyhumansai/totum/issues/355) | Boltzmann equation in relaxation time | Mean free path, viscosity, conduction, H-theorem, Drude transport, Wiedemann–Franz, Matthiessen, and thermoelectric relations. |
| [Phase transitions](https://github.com/tinyhumansai/totum/issues/356) | Landau and Ginzburg–Landau free energies | Mean-field exponents, scaling, type-I and type-II superconductivity, and one-dimensional renormalization. Critical exponents and universality are partial. Related gaps include the BCS derivation and XY, O(n), and Potts order. |
| [Elasticity](https://github.com/tinyhumansai/totum/issues/357) | Stress tensor and isotropic Hooke law | Moduli, beams, buckling, torsion, fracture, and P, S, Rayleigh, and Love waves. Elastic moduli and Maxwell viscoelasticity are partial. |
| [Compressible flow](https://github.com/tinyhumansai/totum/issues/358) | Euler equations | Bernoulli, sound speed, isentropic flow, nozzles and choking, normal shocks, Prandtl–Meyer expansion, Fanno flow, and Rayleigh flow. Strong shocks have a partial treatment. |
| [Viscous flow](https://github.com/tinyhumansai/totum/issues/359) | Navier–Stokes equations | Prandtl and Blasius boundary layers, Oseen drag, dimensionless numbers, Kolmogorov scaling and the cascade, vortex shedding, Marangoni flow, non-Newtonian flow, and the Magnus effect. |
| [Mechanics](https://github.com/tinyhumansai/totum/issues/360) | Newton and Lagrange equations | Euler rigid-body equations, the inertia tensor, intermediate-axis instability, rocket equation, collisions, virial theorem, and Bertrand's theorem. Hamilton–Jacobi, Poisson brackets, and orbital stability are partial. Other gaps include KAM, Poincaré sections, and nonlinear oscillators. |
| [Waves](https://github.com/tinyhumansai/totum/issues/361) | Wave equation and dispersion relation | Phase and group velocity, impedance and reflection, sound intensity and decibels, KdV solitons, Burgers equation, and Kelvin–Helmholtz and Rayleigh–Taylor instabilities. |
| [Matter in fields](https://github.com/tinyhumansai/totum/issues/362) | Maxwell equations and Lorentz oscillator | Dielectrics and permittivity, Clausius–Mossotti, Debye relaxation, Kramers–Kronig, Sellmeier and Cauchy dispersion, prisms, and AC Drude response. |
| [Interfaces](https://github.com/tinyhumansai/totum/issues/363) | Maxwell boundary conditions | Fresnel amplitudes, Brewster angles beyond the existing treatment, evanescent waves, Goos–Hänchen shifts, thin films and Fabry–Perot interference, skin depth, eddy currents, images, coherence length, multipoles, and Earnshaw's theorem. |
| [Waves in structures](https://github.com/tinyhumansai/totum/issues/364) | Telegrapher's equations and Maxwell equations | Line impedance and standing waves, waveguide cutoff, cavities, fibres, Gaussian beams, and Thévenin and Norton equivalents. |
| [Radiation and plasma](https://github.com/tinyhumansai/totum/issues/365) | Liénard–Wiechert fields, Vlasov equation, and MHD | Cherenkov and transition radiation, synchrotron spectra, radiation reaction, Maxwell stress, Mie scattering, plasma waves and damping, Bohm–Gross, Alfvén waves, and plasma transport. Bremsstrahlung and guiding-centre drifts are partial. |
| [Semiclassical mechanics](https://github.com/tinyhumansai/totum/issues/366) | Schrödinger equation | WKB beyond the Gamow case, Bohr–Sommerfeld quantization, general tunnelling, the quantum virial theorem, and soluble potentials such as Pöschl–Teller. |
| [Driven quantum systems](https://github.com/tinyhumansai/totum/issues/367) | Time-dependent Schrödinger equation | Dyson series, golden rule, adiabatic theorem, optical Bloch equations, Ramsey fringes, AC Stark shift, optical lattices, cooling, Purcell effect, and linewidth. |
| [Atomic structure](https://github.com/tinyhumansai/totum/issues/368) | Angular-momentum coupling | Term symbols and Hund's rules, Landé factors, LS and jj coupling, Paschen–Back, Moseley, quantum defects, Thomas–Fermi, Wigner–Eckart, Stark, and Thomas–Reiche–Kuhn. |
| [Relativistic quantum mechanics](https://github.com/tinyhumansai/totum/issues/369) | Klein–Gordon and Dirac equations | Nonrelativistic limits, the Klein paradox, Breit–Wigner and Levinson relations, and Franck–Condon factors. |
| [Field symmetries](https://github.com/tinyhumansai/totum/issues/370) | Free-field Lagrangians and Noether's theorem | Noether currents, Goldstone modes, spin–statistics and CPT for free fields, isospin, time reversal, and Kramers degeneracy. |
| [Quantum information](https://github.com/tinyhumansai/totum/issues/371) | Quantum states and channels | Holevo bound, strong subadditivity, Heisenberg limits, Lieb–Robinson bounds, area laws, phase-space distributions, quantum walks, and metrology. |
| [Cosmology](https://github.com/tinyhumansai/totum/issues/372) | Friedmann equation with curvature and radiation | Horizon and flatness problems, inflation and the power spectrum, Sachs–Wolfe effects, polarization, Silk damping, and the BAO ruler. Relic neutrinos and distance duality are partial. |
| [Relativity](https://github.com/tinyhumansai/totum/issues/373) | Lorentz composition and Schwarzschild geometry | Thomas precession, aberration, equivalence principle, Shapiro delay, Birkhoff's theorem, pulsar spin-down, and singularity theorems. |
| [Nuclei at low energy](https://github.com/tinyhumansai/totum/issues/374) | Nuclear mass formula and resonance laws | Fissility as a coverage topic, the inverse-speed law, resonances, and Bethe–Bloch stopping. Collective nuclear models and stellar nucleosynthesis remain separate gaps. |
| [Electrode kinetics](https://github.com/tinyhumansai/totum/issues/375) | Butler–Volmer and Marcus relations | Nernst in the zero-current limit, Tafel, Brønsted, Bell–Evans–Polanyi, and Hammond. |
| [Basic chemistry](https://github.com/tinyhumansai/totum/issues/376) | Kinetic theory, mass action, and binding | Graham diffusion, multiple proportions, integrated rate laws, Hill and inhibition equations, and Lineweaver–Burk. |

Unassigned topics include nonlinear optics, birefringence, piezoelectricity, ferroelectricity,
magnetoresistance, liquid crystals, polymer dynamics, defect and surface physics, phase growth,
Gross–Pitaevskii, Feshbach resonances, Born–Oppenheimer validity, Landau levels, particle structure,
and Kohlrausch, Stern–Volmer, van Deemter, BET, and Pourbaix relations.

The Earth and life proposals are tracked separately in
[#308](https://github.com/tinyhumansai/totum/issues/308),
[#309](https://github.com/tinyhumansai/totum/issues/309),
[#312](https://github.com/tinyhumansai/totum/issues/312), and
[#313](https://github.com/tinyhumansai/totum/issues/313).
