# chemistry

Chemistry: matter and conservation, bonds and molecules (from simple rules down to the Schroedinger equation), then thermodynamic chemistry (equilibrium, acids, solutions, kinetics, barriers, catalysts, electrochemistry, titration curves), weak attractions, salts, metal complexes, and spectra. It builds on `foundations` (`calculus`, `columns`, `constants`, `matrices`, `simulation`, `tensors`, `variation`), `particles` (`interactions`, `particles`), `quantum` (`angular_momentum`, `identical_particles`, `magnetic_moments`, `schrodinger`), `nuclei` (`isotopes`), `atoms` (`far_atoms`, `hydrogen`, `many_electrons`, `periodic_trends`, `shells`), `bulk` (`diffusion`, `electron_gas`, `fluids`, `gases`, `phases`, `solids`, `statistical_mechanics`, `surfaces`, `thermodynamics`), `fields` (`electrostatics`), and `motion` (`interacting_bodies`, `oscillations`). `bulk` in turn uses `conjugation` and `matter` from here.

| Program | What it claims |
| --- | --- |
| [`acids`](acids.totum.py) | Acids, bases, and water in dilute solution: ionization of water, weak acids, and buffers. |
| [`barriers`](barriers.totum.py) | Rates from the top of a barrier: Eyring's equation and its link to Arrhenius, the isotope effect from zero-point energy, steady state and the slowest step in a chain, and the Smoluchowski limit. A single hot molecule reacts at RRKM's N / (h rho), the open doorways over its levels. |
| [`bond_angles`](bond_angles.totum.py) | Nuclei that settle into their own shape: water bent, ammonia a pyramid. Compared with the angles that counting electron pairs gives. |
| [`carbon_acids`](carbon_acids.totum.py) | Which way a proton goes between acids of one solvent, which hydrogen of a molecule leaves, and Hammett's relation from benzoic acids to phenols. |
| [`carbon_cations`](carbon_cations.totum.py) | Each carbon beside a positive carbon steadies it, which picks the end where H+ adds, orders substitution through a cation against the one-step road, and moves a hydride. |
| [`catalysts`](catalysts.totum.py) | A catalyst changes rates and never the balance or the equilibrium; Hill binding, enzyme inhibition, the Lineweaver–Burk line, the Michaelis–Menten curve proved monotone and saturating, with a 0.5% turnover error bound against mass action and numerical trials. Langmuir is compared with molecules landing and leaving by chance; carbonic anhydrase II against the meeting limit, and why yeast TIM is not shown to be perfect. The Brusselator has a certified periodic orbit and Hopf bifurcation. |
| [`closing_rings`](closing_rings.totum.py) | Which rings of overlapping orbitals are steady (Huckel and Mobius) and so which ring closings and cycloadditions go in the dark or in light, and the heat, rates, and turn-over temperature of butadiene + ethylene -> cyclohexene. |
| [`cloud_attraction`](cloud_attraction.totum.py) | Interaction energies with Tkatchenko-Scheffler pairs, D3(BJ), or coupled dipoles. |
| [`competing_products`](competing_products.totum.py) | Why one product wins: the ratio of products is exp(gap / RT) with the gap of barriers at first and the gap of energies at last, forms that swap fast give products by the tops of the barriers alone (Curtin and Hammett), shown on hydrogen bromide with 1,3-butadiene (adducts drawn by a mechanism) and on chlorine atoms with propane. |
| [`conjugation`](conjugation.totum.py) | Electrons shared along a chain or ring: Hueckel's rule, why benzene is stable, and the color of longer chains. |
| [`conservation`](conservation.totum.py) | What a reaction cannot change: atoms, charge, and mass. |
| [`coupled_clusters`](coupled_clusters.totum.py) | Electrons that dodge each other in larger molecules, such as benzene, and where that method fails. |
| [`covalent_bonds`](covalent_bonds.totum.py) | Why two hydrogen atoms bond, proved from the Schroedinger equation: bond length, vibration, and bond energy. |
| [`crystal_shapes`](crystal_shapes.totum.py) | Rational intercepts and angles of lattice planes in every crystal system, with X-ray cells checked against face angles. Of 13 like-salt pairs, 12 share a form. Vegard’s cubic interpolation is compared with measured solid solutions. |
| [`d3_dispersion`](d3_dispersion.totum.py) | D3(BJ) dispersion for finite H, C, N, and O geometries, with PBE and PBE0 parameters. |
| [`density_functionals`](density_functionals.totum.py) | Molecules from electron densities, with three rules for how electrons dodge each other and where these fail. See [the finite-chain density proof](../quantum/density_and_potential.totum.py). |
| [`dodging_pairs`](dodging_pairs.totum.py) | What electrons gain by dodging each other, one pair at a time: rough but quick, so that they can have many more orbitals. |
| [`effusion`](effusion.totum.py) | Graham's rate ratio and how far the hydrogen and oxygen measurements fall from it. |
| [`electrochemistry`](electrochemistry.totum.py) | Electrolysis and thermodynamic cell voltage, with the one-electron Nernst voltage proved from zero current. |
| [`electrode_kinetics`](electrode_kinetics.totum.py) | Butler–Volmer current, exchange current, Tafel limits, and the Marcus barrier with its inverted region, linear limits and Hammond comparison. |
| [`electron_correlation`](electron_correlation.totum.py) | How electrons in molecules dodge each other, and how that adds to the bond (nitrogen, oxygen). |
| [`equilibrium`](equilibrium.totum.py) | Where a reversible reaction settles: mass action, and equilibrium as the point where Gibbs energy stops falling. |
| [`flat_molecules`](flat_molecules.totum.py) | How the links or double bonds of a flat molecule limit how many levels lie above 1, between -1 and 1, or at zero, for all shapes at once. The proofs are by an AI, and nobody has checked them. |
| [`gaussian_orbitals`](gaussian_orbitals.totum.py) | Orbitals spread over several nuclei, and the integrals a molecule needs, with bounds; small pushes can be left out, and the bound grows to cover them. |
| [`glowing_molecules`](glowing_molecules.totum.py) | Exact fluorescence and triplet arrivals from excited-state ladders, with Kasha and El-Sayed rate bounds, event-by-event comparisons, and measured lifetimes and yields; Foerster transfer to an acceptor as one more exit, falling as the sixth power of the distance, and Dexter exchange transfer falling exponentially once the orbitals touch. The vibronic lines share the light as a Poisson spread, e^-S S^n / n!, set by the Huang-Rhys factor. |
| [`heat_of_compounds`](heat_of_compounds.totum.py) | Additive properties by formula, with Kopp's heat-capacity rule and its misses for 19 solid compounds. |
| [`heat_and_pressure`](heat_and_pressure.totum.py) | What temperature and pressure do to a balance and a heat: Kirchhoff's law from NIST-JANAF fits, van 't Hoff and Gibbs-Helmholtz, the Haber constant carried from 298 K to measurements at 1000 K and above, Le Chatelier for pressure, Maxwell's relations, Joule's law for a gas, a Debye solid at 0 K. |
| [`ion_pairs`](ion_pairs.totum.py) | Ions that pair (Bjerrum's distance and integral, and magnesium sulfate's measured coefficients reached once the pairs are taken out of Davies' law), the critical micelle concentration of sodium alkyl sulfates (Klevens' rule) with the tension of the soap above it, and two water dipoles held against the measured binding of the water dimer, which they miss by a fifth. |
| [`ionic_crystals`](ionic_crystals.totum.py) | A salt's energy by adding its ions: Madelung's sum, Born-Lande against the measured Born-Haber cycle (NaCl, KCl, NaF, AgCl), with its gap stated for each salt, and the radius-ratio rule with its exceptions. |
| [`kinetics`](kinetics.totum.py) | How fast reactions go: reversible mass-action rates, integrated loss through third order including a fixed second reactant, half-life, and the Arrhenius equation; first- and second-order solutions are proved for every positive start, rate constant, and time. |
| [`matter`](matter.totum.py) | Moles, molar masses, particle counts, and the laws of definite and multiple proportions. |
| [`metal_complexes`](metal_complexes.totum.py) | How point-charge ligands split the d orbitals, and what that says about colour, spin, magnetism, 18-electron counts and hydration energies. |
| [`molecular_grids`](molecular_grids.totum.py) | Points all over a molecule, so that sums can stand in for integrals that have no formula. |
| [`molecular_orbitals`](molecular_orbitals.totum.py) | Molecules from the Schroedinger equation: orbitals shared by several nuclei (hydrogen, water, nitrogen, oxygen, methane). The Jahn-Teller theorem: a degenerate pair of states bends the molecule away from its symmetric shape, by F² / (2 K). |
| [`molecule_vibrations`](molecule_vibrations.totum.py) | How whole molecules swing: the three ways of water, from electrons alone, and compared with nuclei that are followed in time. |
| [`molecular_spectra`](molecular_spectra.totum.py) | CO, HCl, and DCl turn and swing at the measured microwave lines and constants, with the selection rules, branches, Raman shifts, isotope scaling, Morse break, and chemical shift that follow. Fermi resonance: two close levels of one symmetry mix and repel, as carbon dioxide's 1285 and 1388 lines do. |
| [`molecules`](molecules.totum.py) | Atoms joined by bonds: the octet rule, shape, and heat of reaction from bond strengths. |
| [`moving_nuclei`](moving_nuclei.totum.py) | Molecules that find their own bond length and vibration from electrons alone, compared with measurements. |
| [`normal_modes`](normal_modes.totum.py) | Swings of molecules of any shape from electrons alone, with a bound on each eigenvalue, the count 3N - 6 (3N - 5 if straight) from exact slides and turns, and the symmetry of each swing; hydrogen cyanide, acetylene, formaldehyde, and ethylene against measured fundamentals. |
| [`oxidation`](oxidation.totum.py) | Oxidation numbers worked out from drawn molecules, half-reactions that add up to whole ones, and standard potentials that say which metal dissolves in which acid and which species disproportionates. |
| [`radical_chains`](radical_chains.totum.py) | A chain of one-electron steps (light splits X2, X takes H, R takes X) has measured heats for F, Cl, Br, I that say why iodine fails and fluorine runs away, product shares from hydrogen counts times reactivities set on other alkanes, and a rate that goes with the root of the light, checked against following every concentration. |
| [`reaction_heats`](reaction_heats.totum.py) | Gas reaction heats at 0 K from nuclei, electrons, and measured swings, with ten comparisons to measured heats across eleven supported molecules. |
| [`reaction_kinds`](reaction_kinds.totum.py) | Kinds of organic reactions as curly arrows, which find their own products; heavy oxygen and flipped hands tell one road from another. |
| [`solutions`](solutions.totum.py) | Solutes lower the chemical potential of water, which gives Raoult's law, boiling and freezing constants and osmotic pressure; gases follow Henry's law, sparingly soluble salts their solubility product, and dilute ions the Debye-Hueckel law. Light gets through by the law of Beer and Lambert. |
| [`titrations`](titrations.totum.py) | Several balances at once: the charge balance of an acid with up to three protons, or of a mixture of acids, solved as an enclosure; titration curves with their equivalence points (acetic, phosphoric, citric); phosphate and carbonate buffers at pH 6.865 and 10.012; and activity coefficients by Guentelberg and Davies against sodium chloride, with magnesium sulfate where they fail. |
| [`swaying_together`](swaying_together.totum.py) | All atoms swaying at once, as coupled dipoles with a certain bound on the energy: London's pairs and the triples of Axilrod and Teller as its first two orders, and what is left for argon in a line, a triangle, a needle, and a plane. Short-range damping is available for molecules. |
| [`weak_attractions`](weak_attractions.totum.py) | The weak pulls between molecules (dipole-dipole, Keesom, Debye, London) held against raw sums, with argon's pair, the Lennard-Jones shape, the proven closest approach in a least-energy Lennard-Jones cluster, and a crude comparison that leaves water boiling 100 K later than its weak pulls suggest. |

## Heat capacity of solid compounds

`additive_property` reads element counts from a species and scales each supplied quantity
by its count. For example, this adds two aluminium contributions and three oxygen contributions.

```python totum
heats = use("heat_of_compounds")
alumina = molecule(Al * 2 + O * 3)
assert heats.additive_property(alumina, heats.kopp_increments(alumina)) == quantity("103 J/mol/K")
```

The certificate checks the exact arithmetic for every formula length. To compare the result
with a measured solid heat capacity, call `neumann_kopp(compound, heat, increments, temperature,
debye)`. The Debye table must give a solid reference state for every element, in K, and the
temperature must be strictly above every listed cutoff. The leading Debye-model deficit from
the classical heat capacity is `(theta_D/T)^2/20`. Its value at the cutoff sets the 5% screen.
The cutoff describes the elemental models. The compound can have different vibrational modes,
and its measured heat is at fixed pressure.

The table gives signed differences relative to the solid's JANAF heat capacity at 298.15 K.
Bold entries miss the 5% screen. The Perry column uses increments fitted to compounds.
The measured-element column uses the separately tabulated solid-element heat capacities
for the three comparisons in the archive. The JANAF notes cite a secondary source for
Mg2Si without identifying the heat-capacity method, so its residual compares tabulations.
[Mg2Si source notes](https://janaf.nist.gov/pdf/JANAF-FourthEd-1998-Magnesium.pdf#page=34).

A dash indicates that this second comparison
was unavailable in the panel. Elemental reference states of O, Cl, and F are gases at this
temperature, and Br is liquid. A known cutoff can rule a compound out even when another
element's cutoff is missing. Heat capacity bounds cover tabulation rounding only.
The elemental Debye scales come from Kittel's table and the calorimetric sulfur scale cited
by Ma et al. The sources also describe the limitations of a single Debye scale for sulfur.
[Perry increments](https://pages.hmc.edu/spjut/E82/lec/EstimatingCpAndDHV.pdf),
[Kittel, chapter 5, table 1](https://kaf70.mephi.ru/content/public/uploads/files/pdf/kittel_eng.pdf#page=137),
[Ma et al., §3.2](https://publikationen.bibliothek.kit.edu/1000180604/158399983#page=3).

| Solid | JANAF Cp (J/mol/K) | Elemental Debye range | Perry increments | Measured elements |
| --- | ---: | --- | ---: | ---: |
| NaCl | [50.509](https://janaf.nist.gov/tables/Cl-053.html) | Undetermined (Cl) | +2.95% | — |
| KCl | [51.287](https://janaf.nist.gov/tables/Cl-036.html) | Undetermined (Cl) | +1.39% | — |
| CaF2 | [68.588](https://janaf.nist.gov/tables/Ca-014.html) | Undetermined (F) | −0.86% | — |
| MgO | [37.106](https://janaf.nist.gov/tables/Mg-008.html) | At or below cutoff (Mg, 400 K) | **+15.88%** | — |
| Al2O3 | [79.015](https://janaf.nist.gov/tables/Al-096.html) | At or below cutoff (Al, 428 K) | **+30.35%** | — |
| NaF | [46.852](https://janaf.nist.gov/tables/F-033.html) | Undetermined (F) | +0.32% | — |
| LiCl | [48.028](https://janaf.nist.gov/tables/Cl-041.html) | At or below cutoff (Li, 344 K) | **+8.27%** | — |
| LiF | [41.815](https://janaf.nist.gov/tables/F-021.html) | At or below cutoff (Li, 344 K) | **+12.40%** | — |
| MoS2 | [63.555](https://janaf.nist.gov/tables/Mo-018.html) | At or below cutoff (Mo, 450 K) | **+22.73%** | **+9.09%** |
| KBr | [52.379](https://janaf.nist.gov/tables/Br-015.html) | Undetermined (Br) | −0.72% | — |
| NaBr | [51.400](https://janaf.nist.gov/tables/Br-027.html) | Undetermined (Br) | +1.17% | — |
| PbS | [49.438](https://janaf.nist.gov/tables/Pb-008.html) | In range (highest is S, 250 K) | **+5.18%** | +0.19% |
| CsCl | [52.442](https://janaf.nist.gov/tables/Cl-005.html) | Undetermined (Cl) | −0.84% | — |
| CaO | [42.120](https://janaf.nist.gov/tables/Ca-027.html) | Undetermined (O) | +2.09% | — |
| CuO | [42.246](https://janaf.nist.gov/tables/Cu-015.html) | At or below cutoff (Cu, 343 K) | +1.78% | — |
| MgF2 | [61.547](https://janaf.nist.gov/tables/F-072.html) | At or below cutoff (Mg, 400 K) | **+10.48%** | — |
| SiO2 | [44.589](https://janaf.nist.gov/tables/O-037.html) | At or below cutoff (Si, 645 K) | **+12.14%** | — |
| FeS2 | [62.124](https://janaf.nist.gov/tables/Fe-028.html) | At or below cutoff (Fe, 470 K) | **+25.56%** | — |
| Mg2Si | [67.864](https://janaf.nist.gov/tables/Mg-034.html) | At or below cutoff (Si, 645 K) | +0.20% | +2.76% |

## Fluorescence yield

With assumed decay rates, `glowing_molecules` computes the exact photon yield of an excited state.

```python totum
glow = use("glowing_molecules")
rung = glow.state(quantity("0 s^-1"), quantity("2 s^-1"), quantity("1 s^-1"))
assert glow.fluorescence_yield(glow.ladder(rung)) == exact("2/3")
```

## How to check

```sh
uv run totum src/lib/chemistry
```

Library programs print nothing and have no `@main`. They are used by other programs with
`use("name")`, not run.

For the thermodynamic Nernst comparison at any electron count, use
`agrees(voltage, electrochemistry.cell_voltage(standard, electrons, quotient, temperature))`
in place of the old `electrochemistry.nernst` law. The kinetic derivation covers one elementary
electron transfer, with the quotient given by the reduced activity divided by the oxidized activity.
