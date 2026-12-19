# Gaps from the December 2026 coverage audit

The [coverage audit](../research/coverage/README.md#six-area-audit-2026-12-19) records what
was checked and how. Each row names the core law that the proposed work would use.
The topic links lead to the leaf issues.

| Area | Likely core law | Gaps and partial coverage |
| --- | --- | --- |
| [Thermodynamic identities](https://github.com/tinyhumansai/totum/issues/352) | Fundamental thermodynamic relation | Gibbs–Duhem, the phase rule with independent constraints, heat-capacity difference, stability, Joule–Thomson, Otto and Diesel efficiencies, and the refrigerator bound are covered. The four Maxwell relations can be checked on supplied energy formulas. A named proof over arbitrary formulas needs formula-valued law parameters tracked under [#321](https://github.com/tinyhumansai/totum/issues/321). Rankine, the general Clausius inequality, the zeroth and third laws, and Joule expansion remain gaps or partial. |
| [Ensembles](https://github.com/tinyhumansai/totum/issues/353) | Partition function | Finite canonical and grand-canonical ensembles, quadratic equipartition, Sackur–Tetrode entropy with the Gibbs correction, the Sommerfeld term, and the Lennard-Jones second virial coefficient are covered. The canonical entropy relation has a certificate. General indexed-level and continuum derivations still need derivatives through the indexed sums of [#286](https://github.com/tinyhumansai/totum/issues/286), Gaussian and Fermi integrals, and thermodynamic limits. |
| [Non-equilibrium](https://github.com/tinyhumansai/totum/issues/354) | Langevin and Fokker–Planck equations | Einstein relation, fluctuation–dissipation, Kramers escape, Onsager and Green–Kubo relations, and Jarzynski and Crooks fluctuation relations. |
| [Transport](https://github.com/tinyhumansai/totum/issues/355) | Boltzmann equation in relaxation time | Mean free path, viscosity, conduction, H-theorem, Drude transport, Wiedemann–Franz, Matthiessen, and thermoelectric relations. |
| [Phase transitions](https://github.com/tinyhumansai/totum/issues/356) | Landau and Ginzburg–Landau free energies | Covered in `landau_order`, `superconductivity`, and `order_in_three_dimensions`: mean-field exponents, tricritical order, exact chain decimation, Ginzburg–Landau lengths and fields, and the Rushbrooke and Widom equalities. The type boundary is stated and compared with niobium. A wall-minimization certificate, a three-dimensional renormalization flow, the BCS derivation, and XY, O(n), and Potts order remain open. |
| [Elasticity](https://github.com/tinyhumansai/totum/issues/357) | Stress tensor and isotropic Hooke law | Moduli, beams, buckling, torsion, fracture, and P, S, Rayleigh, and Love waves. Elastic moduli and Maxwell viscoelasticity are partial. |
| [Compressible flow](https://github.com/tinyhumansai/totum/issues/358) | Euler equations | The steady isentropic Bernoulli differential is proved in `ideal_flow`. Finite changes, sound speed, nozzles and choking, normal shocks of arbitrary strength, Prandtl–Meyer expansion, Fanno flow, and Rayleigh flow remain. |
| [Viscous flow](https://github.com/tinyhumansai/totum/issues/359) | Navier–Stokes equations | Prandtl and Blasius boundary layers, Oseen drag, dimensionless numbers, Kolmogorov scaling and the cascade, vortex shedding, Marangoni flow, non-Newtonian flow, and the Magnus effect. |
| [Mechanics](https://github.com/tinyhumansai/totum/issues/360) | Newton and Lagrange equations | Hamilton–Jacobi, Poisson brackets, and orbital stability are partial. Bertrand's converse is open. The library gives analytic derivations and concrete checks for the ideal rocket equation, the power-law virial theorem, and closure in Bertrand's two potentials. Certificates for those analytic steps are open. The free rigid-body equations, their conservation laws and intermediate-axis sign test have named-premise certificates, as does the normal collision impulse. Other gaps include KAM, Poincaré sections, and nonlinear oscillators. |
| [Waves](https://github.com/tinyhumansai/totum/issues/361) | Wave equation and dispersion relation | Phase and group velocity, impedance and reflection, sound intensity and decibels, KdV solitons, Burgers equation, and Kelvin–Helmholtz and Rayleigh–Taylor instabilities. |
| [Matter in fields](https://github.com/tinyhumansai/totum/issues/362) | Maxwell equations and Lorentz oscillator | Monochromatic Maxwell equations, Lorentz permittivity, local-field laws, Debye relaxation, Sellmeier dispersion, prism minimum deviation, and AC Drude response are covered. Cauchy dispersion and certification of the prism minimum and Lorentz Kramers–Kronig principal value remain open. |
| [Interfaces](https://github.com/tinyhumansai/totum/issues/363) | Maxwell boundary conditions | The real tangential Fresnel amplitudes and power balance are derived in `polarization`. Remaining gaps include evanescent waves, Goos–Hänchen shifts, thin films and Fabry–Perot interference, skin depth, eddy currents, images, coherence length, multipoles, and Earnshaw's theorem. |
| [Waves in structures](https://github.com/tinyhumansai/totum/issues/364) | Telegrapher's equations and Maxwell equations | Line impedance and standing waves, waveguide cutoff, cavities, fibres, Gaussian beams, and Thévenin and Norton equivalents. |
| [Radiation and plasma](https://github.com/tinyhumansai/totum/issues/365) | Liénard–Wiechert fields, Vlasov equation, and MHD | Cherenkov and transition radiation, synchrotron spectra, radiation reaction, Maxwell stress, Mie scattering, plasma waves and damping, Bohm–Gross, Alfvén waves, and plasma transport. Bremsstrahlung and guiding-centre drifts are partial. |
| [Semiclassical mechanics](https://github.com/tinyhumansai/totum/issues/366) | Schrödinger equation | `semiclassical` covers leading WKB transmission, Bohr–Sommerfeld quantization (harmonic and Morse wells), and the power-law quantum virial theorem. `energy_slopes` covers Hellmann–Feynman. Wave-function certificates from the stationary equation still need functional and asymptotic proof rules under [#321](https://github.com/tinyhumansai/totum/issues/321). Soluble potentials such as Pöschl–Teller remain open. |
| [Driven quantum systems](https://github.com/tinyhumansai/totum/issues/367) | Time-dependent Schrödinger equation | Dyson series, golden rule, adiabatic theorem, optical Bloch equations, Ramsey fringes, AC Stark shift, optical lattices, cooling, Purcell effect, and linewidth. |
| [Atomic structure](https://github.com/tinyhumansai/totum/issues/368) | Angular-momentum coupling and the central-field atom | `atomic_terms` counts LS and jj levels, gives LS term-symbol quantum numbers, and compares Hund ordering for H through Kr. `fine_structure` covers weak-field Landé splitting, the one-electron Paschen–Back crossover, and the linear n = 2 Stark effect. `atomic_spectra` covers Moseley Kα scaling and the sodium s-series quantum defect. `angular_momentum` evaluates Wigner–Eckart matrix elements. Certified operator projection and representation-theory derivations remain open under [#321](https://github.com/tinyhumansai/totum/issues/321). Thomas–Fermi and Thomas–Reiche–Kuhn also remain open. |
| [Relativistic quantum mechanics](https://github.com/tinyhumansai/totum/issues/369) | Klein–Gordon and Dirac equations | Nonrelativistic limits, the Klein paradox, Breit–Wigner and Levinson relations, and Franck–Condon factors. |
| [Field symmetries](https://github.com/tinyhumansai/totum/issues/370) | Free-field Lagrangians and Noether's theorem | Noether currents, Goldstone modes, spin–statistics and CPT for free fields, isospin, time reversal, and Kramers degeneracy. |
| [Quantum information](https://github.com/tinyhumansai/totum/issues/371) | Quantum states and channels | See [`limits`](world.md#quantum-information) for concrete Holevo and strong subadditivity checks, pure-state phase limits, and an open-chain Lieb–Robinson bound. Universal entropy and locality certificates remain open. Area laws, phase-space distributions, quantum walks, and metrology beyond noiseless phase encoding remain gaps. |
| [Cosmology](https://github.com/tinyhumansai/totum/issues/372) | Friedmann equations with curvature and radiation in `expansion`, and a hypothetical inflaton potential in `inflation` | The library covers the horizon and flatness problems, quadratic slow roll and e-folds, ordinary Sachs-Wolfe, the tight-coupling Silk scale, and a DESI BAO ruler comparison. The power spectrum, polarization observables, and integrated Sachs-Wolfe remain open. Relic neutrinos and distance duality remain partial. |
| [Relativity](https://github.com/tinyhumansai/totum/issues/373) | Lorentz composition and Schwarzschild geometry | The wavevector boost in `relativity` gives aberration and the observer-frame transverse Doppler shift. Thomas precession, the equivalence principle, Shapiro delay, Birkhoff’s theorem, pulsar spin-down, and singularity theorems remain. |
| [Nuclei at low energy](https://github.com/tinyhumansai/totum/issues/374) | Nuclear mass formula and resonance laws | Fissility as a coverage topic, the inverse-speed law, resonances, and Bethe–Bloch stopping. Collective nuclear models and stellar nucleosynthesis remain separate gaps. |
| [Electrode kinetics](https://github.com/tinyhumansai/totum/issues/375) | Butler–Volmer and Marcus relations | Nernst in the zero-current limit, Tafel, Brønsted, Bell–Evans–Polanyi, and Hammond. |
| [Basic chemistry](https://github.com/tinyhumansai/totum/issues/376) | Kinetic theory, mass action, and binding | Covered in `effusion`, `matter`, `kinetics`, and `catalysts` for the molecular-flow, fixed-partner, and two-state binding models. Graham’s effusion ratio does not describe bulk diffusion. |

## A phase measurement against the probe limits

For four ideal phase probes, the local per-trial standard deviation floors are 0.5 radians
for independent probes and 0.25 radians for arbitrary probes. Sun et al. reported
0.291 ± 0.001 radians for a four-photon twin-Fock interferometer near phase zero.
They inferred the precision from the fitted coincidence fringe and its slope, independently of the two
floors. Their result is 0.041 ± 0.001 radians above the Heisenberg floor and 0.209 ± 0.001
radians below the independent-probe floor. The comparison uses the paper's ideal-efficiency
normalization for four-photon coincidence events. [Sun et al., Figure 5 and discussion of efficiency](https://arxiv.org/html/0710.2922).

## Other gaps

Unassigned topics include nonlinear optics, birefringence, piezoelectricity, ferroelectricity,
magnetoresistance, liquid crystals, polymer dynamics, defect and surface physics, phase growth,
Gross–Pitaevskii, Feshbach resonances, Born–Oppenheimer validity, Landau levels, particle structure,
and Kohlrausch, Stern–Volmer, van Deemter, BET, and Pourbaix relations.

The Earth and life proposals are tracked separately in
[#308](https://github.com/tinyhumansai/totum/issues/308),
[#309](https://github.com/tinyhumansai/totum/issues/309),
[#312](https://github.com/tinyhumansai/totum/issues/312), and
[#313](https://github.com/tinyhumansai/totum/issues/313).
