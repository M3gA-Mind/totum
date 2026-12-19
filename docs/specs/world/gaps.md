---
description: Planned library programs, open scientific questions, and limits outside the map.
---

# Gaps in the map

This page records proposed programs before they exist and describes questions the library cannot yet answer. A planned row is intent, not a law or guarantee.

## Planned programs

These rows are part of the map before their programs are written. They name an intended subject and
the programs or facts each will need. Library tests do not require planned programs to exist.

| Program | Things and state | Laws | Holds when | Deeper theory | Status |
| --- | --- | --- | --- | --- | --- |
| `quantum_field_corrections` | quantum fields and particles | higher corrections to magnetic moments and scattering | perturbation theory converges at stated energies | `quantum_electrodynamics` | planned |
| `multipole_interactions` | distant electrons, atoms, and orbitals | add interactions by multipole moments with a checked remainder | separation exceeds orbital size | `molecular_orbitals` | planned |
| `unpaired_electron_chemistry` | molecules with unpaired electrons | open-shell coupled-cluster energies and reactions | stated orbital basis and excitation order | `coupled_clusters` | planned |
| `many_body_dispersion` | atoms in molecules, crystals, and close contact | many-body attraction including overlap and exchange | stated geometry and material | `cloud_attraction` | planned |
| `nuclear_forces` | two and three nucleons and their quarks | tensor force, short-range repulsion, and three-nucleon terms | nonrelativistic nucleons below pion-production energies | `nuclear_force` | planned |
| `magnetic_domains` | interacting magnetic grains at finite temperature | coercive fields and antiferromagnetic order beyond mean field | stated lattice and temperature range | `remembering_magnets` | planned |
| `field_mediated_forces` | moving charges and electromagnetic fields | momentum exchange between fields and charges | fields on a stated spatial grid | `electroweak` | planned |
| `contact_mechanics` | wet, lubricated, and rolling contacts | measured friction and nonlinear drag | named materials and surface conditions | `mechanics` | planned |
| `alloy_phase_diagrams` | multicomponent solids and liquids | mixing energies and multicomponent phase rules | sourced phase boundaries and compositions | `alloys` | planned |
| `heat_transfer` | flow through pipes and boiling surfaces | heat transfer rates against measured data | stated geometry, flow, and heater size | `convection` | planned |
| `aqueous_chemistry` | salts, acids, soaps, and hydrogen bonds in water | ion pairing, micelles, and intermolecular forces | concentration, temperature, and solvent as measured | `ion_pairs` | planned |
| `organic_synthesis` | reactants, conditions, products, and yields | selectivity and synthesis planning | named solvent, temperature, and catalysts | `reaction_kinds` | planned |
| `fault_tolerant_surface_code` | surface-code qubits under phase and bit faults | logical failure rates and a threshold over growing codes | finite sizes that can be summed and checked | `faulty_mending` | planned |
| `bulk_electronic_structure` | crystals, carriers, and spin-orbit-coupled bands | converged band structures and transistor behavior | material parameters and measured devices | `semiconductors` | planned |
| `polymer_rheology` | branched, ring, copolymer, and tangled chains | crystallization and viscoelastic flow | stated polymer and temperature | `polymers` | planned |
| `spin_lattices` | spins on noncubic lattices and with more than two states | critical points, amplitudes, and exponents | stated lattice, spin, and dimension | `order_in_three_dimensions` | planned |
| `glass_aging` | glasses away from equilibrium | aging viscosity and heat capacity | stated glass, history, and temperature | `glasses` | planned |
| `turbulent_fluids` | three-dimensional flows and buoyant matter | turbulence and effects of floating bodies | bounded domains and stated fluid properties | `flowing_fluid` | planned |
| `random_worlds` | physical states subject to random kicks and correlated errors | stochastic motion and shared error sources | stated noise distribution and range | `errors` | planned |
| `early_universe_inflation` | expansion and density fluctuations in the early universe | inflation and peaks in the oldest light | stated cosmological model | `oldest_light` | planned |
| `late_stellar_evolution` | stars after helium burning and stars below 0.9 solar masses | shell flashes, mass loss, later burning, and remnants | stated mass and composition | `giants` | planned |
| `planetary_climate` | air, oceans, and planetary energy balance | greenhouse layers, weather, and climate evolution | stated atmosphere and forcing | `energy_balance` | planned |
| `neutron_star_crust` | nuclei, electrons, muons, and strange quarks in neutron-star matter | crust structure and dense-matter phases | densities found in neutron stars | `nuclear_matter` | planned |
| `relativistic_collapse` | collapsing stars, merging black holes, and magnetized jets | strong-gravity motion coupled to fields and matter | stated numerical model and scale | `curved_spacetime` | planned |
| `life_populations` | populations, births, deaths, and migration | population growth and equilibria | rates measured for a stated population | `probability` | planned |
| `life_epidemics` | hosts, infections, recovery, and immunity | epidemic motion and thresholds | stated pathogen and population assumptions | `life_populations` | planned |
| `life_physiology` | measurable flows and chemical processes in organisms | physiological balances and response laws | named species and measured conditions | `kinetics` | planned |
| `life_neurons` | neurons and measured electrical signals | membrane potentials and firing dynamics | stated cell model and measured parameters | `life_physiology` | planned |
| `earth_oceans` | ocean heat, salinity, and circulation | heat transport and mixing | stated basins and observed boundary conditions | `energy_balance` | planned |
| `earth_rocks` | rocks, layers, and seismic waves | geological structure and wave propagation | stated material properties and scale | `waves` | planned |

## What is still missing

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
  phase rule for three metals; the exact critical point of a three-dimensional lattice, where `order_in_three_dimensions` is
  bounded and estimated rather than solved; and radii of lead, tin, and bismuth in the same table as the others.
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

## What nobody knows

The library cannot define these, and does not guess:

- **Dark matter:** what makes up most of the mass in galaxies.
- **Dark energy:** why the expansion of the universe is speeding up.
- **Quantum gravity:** how gravity works where quantum effects matter, as inside black holes
  and at the very start of the universe.
- **Measurement:** why a quantum measurement has one outcome. The library uses the Born
  rule, which predicts the chances without explaining them.
- **More matter than antimatter:** how the early universe came to be lopsided.
- **Neutrino masses:** their values. Only the differences between their squares are measured.
- **Genotype to phenotype:** which trait, or which disease, a given genome produces. Over half of
  the variants in ClinVar are of uncertain clinical significance, even where an effect on a
  molecule is measured, and the methods that estimate a causal effect
  from genetics rest on assumptions that no data can test.
- **The glass transition:** whether a liquid that is cooled slowly enough would meet a true phase transition
  into an ideal glass at about the Kauzmann temperature, or whether it only freezes in and nothing happens
  below. The viscosity of many liquids fits a law that is infinite at a temperature T0, but the data stop 30
  K or more above it, so it is not known that the viscosity ever diverges. Kauzmann's argument says the entropy
  of the liquid would meet the crystal's, and nobody can wait long enough to see what stops it.
- **Enzyme rates:** the turnover number of most enzymes. Even in *E. coli*, the best-studied
  organism, about nine in ten pairs of an enzyme and its reaction have never been measured.

## What cannot be computed

Known laws do not make everything computable. Describing many quantum particles exactly takes
effort that grows exponentially with their number, so a glass of water cannot be simulated
from its electrons. A full state of qubits stops at 12 here if every outcome can happen, and only
circuits without an eighth of a turn go further. Large magnets without a simple pattern, and the
states behind the fractional quantum Hall effect, are out of reach for the same reason. A theorem
about qubits is checked for the number of them that it names, and its docstring says why a finite
check covers every state, where it does. Turbulent and chaotic motion loses its predictability over time. Each
experiment uses the level of theory that suits it.

A cell cannot be computed from its parts either. Whole-cell models exist, but each is a list of the
processes somebody wrote down, with constants borrowed from other organisms, and none has a range
that can be computed. They help to find where biology is misunderstood, not to predict.

## Outside this map

The planned life and Earth rows describe models of cells, organisms, populations, geology, and climate.
Claims about a person's diagnosis, treatment, or health prediction remain outside the map.
Its statements about a person's genome cover only measured molecular effects.
[ADR 51](../../adr/0051-describe-the-chemistry-of-life.md) and
[ADR 79](../../adr/0079-map-life-earth-and-statistics.md) give the boundary.

## Older issue lists

- **Astronomy.** The library now covers dust extinction and reddening against a measured mean curve.
  The stellar models cover part of the low-mass and giant stages, and the tidal model covers Moon–Earth
  evolution with fixed dissipation. Surface convection and settling, additional neutron-star matter,
  later stages of element formation, other CMB peaks, and planet formation remain open.
  [Issue 90](https://github.com/tinyhumansai/totum/issues/90)
- **Named laws.** Beer–Lambert, Gay-Lussac, Gibbs–Helmholtz, Joule, Le Chatelier, Maxwell relations,
  and Pascal are covered. The named-law audit lists four partial laws and the missing measurements.
  [Named laws audit](../../research/coverage/named-laws.md) and
  [issue 91](https://github.com/tinyhumansai/totum/issues/91)
- **Reaction heats and mixtures.** Methane's formation heat now uses ATcT, and the mixtures example
  has an electronic method for a specified list of candidate products. The swing-lag correction,
  larger molecules, computed shapes, and the carbon-dioxide hydrogenation discrepancy remain open.
  [Issue 92](https://github.com/tinyhumansai/totum/issues/92)
- **Quantum laws.** Finite wells, delta wells, Schmidt form, and Mott scattering are in the library.
  The faulty-measurement and gate model covers repetition codes against bit flips. Long-lived
  scattering resonances, interacting condensates, and OpenQASM export remain open.
  [Issue 93](https://github.com/tinyhumansai/totum/issues/93)
