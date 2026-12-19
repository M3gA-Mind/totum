---
description: How far each formula and law in the library can be trusted, and how each was compared with the physics it replaces.
---

# Shortcuts and ranges

The [map of the world](world.md) says what each program of the library claims. This page says how far two kinds of claims can be trusted: formulas compared with the physics they replace, and laws that refuse cases where they fail. For the hypotheses of the exact Gaussian and two-species Fourier-mode theorems, see [Matter in bulk](world.md#matter-in-bulk).

See [Reductions](reductions.md#shortcuts-that-were-compared) for the comparison table.

## Ranges that are checked

These laws compute their own ranges and refuse cases outside them. Tests check the wording and exercise both sides of each range. See also [phase-transition ranges](ranges/phase-transitions.md).

| Law | Program | Holds when |
| --- | --- | --- |
| `crystallographic_restriction` | `crystals` | The integer transform has determinant one and preserves a matching 2D or 3D positive definite rational Gram matrix. The proposed order is a positive integer. |
| `line_satisfies_normal_equations` | `statistics` | At least two points have different x values, so the least-squares line is unique. |
| `binomial_test_is_a_chance` | `statistics` | The observed and total counts are whole numbers with 0 ≤ observed ≤ total, the exact null chance is from 0 to 1, and the alternative is `less`, `greater`, or `two-sided`. The two-sided p-value sums outcomes no more likely than the observation, including ties. |
| `quarks_come_in_three_colors` | `strong_force` | The energy is between 5 and 40 GeV, well below the Z boson, so that only photons matter. |
| `flips_travel` | `spin_chains` | The ring has at least three spins, so each has two neighbours. |
| `copies_only_what_can_be_told_apart` | `quantum_information` | The circuit copies both states. |
| `box_levels` | `wells` | The particle's energy is below a thousandth of its rest energy. |
| `s_wave_binds` | `nuclear_force` | The depth, radius and mass are above zero, and the depth is under a tenth of m c^2. |
| `liquid_drop` | `binding` | The nucleus has at least 40 protons and neutrons. |
| `one_particle_sets_the_spin` | `shell_model` | One of the two numbers is magic, and the other is one more or one less than magic. |
| `decay_goes_downhill` | `decay` | This way to decay was measured, and so were the masses before and after. |
| `geiger_nuttall` | `alpha_tunnelling` | The numbers of protons and neutrons are both even, and it nearly always emits alphas. |
| `fermi_rule` | `beta_spectrum` | The nucleus has at most 10 protons, so that its pull on the electron is gentle. |
| `weisskopf_estimate` | `gamma_decay` | The photon has over 10 keV; below that, electrons of the atom take the energy. |
| `fine_structure_rule` | `fine_structure` | The nucleus has at most 10 protons. |
| `spin_projection` | `atomic_terms` | The angular momenta are nonnegative, with a positive allowed total. |
| `magnetic_projection` | `atomic_terms` | The angular momenta are nonnegative, with a positive allowed total. |
| `lande_relation` | `atomic_terms` | The angular momenta are nonnegative, with a positive allowed total. |
| `harder_to_ionize_to_the_right` | `periodic_trends` | The two atoms are in the same row of the table. |
| `smaller_to_the_right` | `periodic_trends` | The two atoms are in the same row of the table. |
| `larger_and_looser_below` | `periodic_trends` | The two atoms have the same number of outer electrons, in different rows. |
| `weak_acid` | `acids` | The acid makes at least a hundred times more H+ than water does. |
| `buffer` | `acids` | Both forms are at least a hundred times more common than H+ and OH-. |
| `dodging_is_found` | `coupled_clusters` | No two electrons leave their orbitals with an amount over 1/4, as in bonds at rest. |
| `gives_the_bond` | `density_functionals` | The rule is `sloped`, with rich orbitals, for a molecule of H, N, and O near its rest. That is where, for each spin, the lowest empty orbital is over 6 eV above the highest full one. |
| `pulls_as_measured` | `cloud_attraction` | The molecule has H, C, N, and O, and its empty orbitals are over 5 eV above the full ones. |
| `aromatic` | `conjugation` | The ring has an even number of atoms, so each electron can have a partner. |
| `one_high_level_takes_three_links` | `flat_molecules` | Every atom can be reached from every other along links. |
| `weak_levels_and_double_bonds_share_the_links` | `flat_molecules` | Every atom can be reached from every other along links. |
| `weak_levels_take_two_links` | `flat_molecules` | Every atom can be reached from every other along links, and has at most three. |
| `levels_at_zero_take_three_links` | `flat_molecules` | Every atom can be reached from every other along links, and has at most three. |
| `levels_at_zero_cost_double_bonds` | `flat_molecules` | Every atom can be reached from every other along links, and has at most three. |
| `outer_levels_need_double_bonds` | `flat_molecules` | No atom has more than three links, as for carbon in a flat molecule. |
| `one_ratio_for_all` | `superconductivity` | The attraction is weak: the gap is below 2 k T_c, which leaves out lead and mercury. |
| `landau_stationarity` | `landau_order` | The quartic coefficient is positive. |
| `critical_isotherm` | `landau_order` | The quartic coefficient is positive and the quadratic coefficient vanishes. |
| `ordered_zero_field` | `landau_order` | Positive quartic coefficient, zero field, and nonzero order. |
| `ising_pair_weight` | `landau_order` | The bond is between -1 and 1 and the end spins are +1 or -1. |
| `ising_decimation` | `landau_order` | The bond is between -1 and 1 and the end spins are +1 or -1. |
| `clausius_clapeyron` | `phases` | The temperature is within 5% of the boiling point at one atmosphere. |
| `heat_at_fixed_volume_or_pressure` | `thermodynamics` | The heat capacity is positive. |
| `ideal_gas_adiabatic_temperature` | `thermodynamics` | Temperatures and both volume factors are positive. |
| `otto_efficiency` | `thermodynamics` | The adiabatic compression temperature factor is greater than one. |
| `diesel_temperature_after_heat_input` | `thermodynamics` | Temperatures are positive, and the compression factor and cutoff ratio exceed one. |
| `diesel_temperature_after_expansion` | `thermodynamics` | Temperatures are positive, the cutoff ratio exceeds one, and the compression factor exceeds the cutoff factor, which exceeds one. |
| `diesel_heat_input` | `thermodynamics` | The thermal energy scale is positive, and compression, cutoff and gamma exceed one. |
| `diesel_heat_rejection` | `thermodynamics` | The thermal energy scale is positive, the cutoff ratio exceeds one, and the compression factor exceeds the cutoff factor, which exceeds one. |
| `diesel_efficiency` | `thermodynamics` | The cutoff ratio, cutoff volume factor and heat capacity ratio exceed one, and the compression volume factor exceeds the cutoff volume factor. |
| `reservoir_entropy` | `thermodynamics` | The reservoir temperature is positive. |
| `refrigerator_carnot_limit` | `thermodynamics` | COP is nonnegative, the hot reservoir is warmer than the cold one, and the cold reservoir is above 0 K. |
| `fundamental_differential` | `fundamental_thermodynamics` | Temperature, volume, and amount are positive. |
| `euler_energy` | `fundamental_thermodynamics` | Temperature, volume, and amount are positive. |
| `euler_differential` | `fundamental_thermodynamics` | Temperature, volume, and amount are positive. |
| `gibbs_duhem` | `fundamental_thermodynamics` | Temperature, volume, and amount are positive. |
| `phase_field_count` | `fundamental_thermodynamics` | At least one component and at least one phase coexist. |
| `one_constraint_per_phase` | `fundamental_thermodynamics` | At least one component and at least one phase coexist. |
| `freedom_after_constraints` | `fundamental_thermodynamics` | At least one component and at least one phase coexist. |
| `gibbs_phase_rule` | `fundamental_thermodynamics` | At least one component and at least one phase coexist. |
| `maxwell_internal_energy` | `fundamental_thermodynamics` | A twice continuously differentiable energy formula at positive amount. |
| `maxwell_enthalpy` | `fundamental_thermodynamics` | A smooth energy formula at positive amount with P_V nonzero at fixed S. |
| `maxwell_helmholtz` | `fundamental_thermodynamics` | A smooth energy formula at positive amount with T_S nonzero at fixed V. |
| `maxwell_gibbs` | `fundamental_thermodynamics` | A twice continuously differentiable energy formula at positive amount with a nonsingular (T, P) Jacobian. |
| `constant_volume_response` | `fundamental_thermodynamics` | Positive temperature. |
| `constant_pressure_response` | `fundamental_thermodynamics` | Positive temperature. |
| `heat_capacity_difference` | `fundamental_thermodynamics` | Positive temperature, nonzero U_SS, and a nonsingular fixed-amount energy Hessian. |
| `thermal_stability` | `fundamental_thermodynamics` | Positive temperature and positive entropy curvature at fixed volume and amount. |
| `mechanical_stability` | `fundamental_thermodynamics` | Positive volume and a positive definite fixed-amount energy Hessian. |
| `isothermal_enthalpy_response` | `fundamental_thermodynamics` | Positive volume, amount, and temperature. |
| `joule_thomson_coefficient` | `fundamental_thermodynamics` | Positive volume, amount, temperature, and isobaric heat capacity. |
| `ideal_gas_throttling` | `fundamental_thermodynamics` | Positive pressure, volume, amount, temperature, heat capacity, and isobaric volume slope. |
| `van_der_waals_inversion_numerator` | `fundamental_thermodynamics` | Positive T, a and b, and molar density from zero up to but below 1/b. |
| `dilute_van_der_waals_inversion` | `fundamental_thermodynamics` | Positive temperature and positive van der Waals constants a and b. |
| `van_t_hoff` | `heat_and_pressure` | The change in heat capacity times the temperature span is under a tenth of the heat. |
| `ideal_mixture_balance` | `heat_and_pressure` | The total pressure is at most 100 bar. |
| `hooke` | `solids` | The solid stretches by less than a thousandth. |
| `dulong_petit` | `solids` | The solid is warmer than its Einstein temperature. |
| `matches_simulation` | `electron_gas` | The spacing is at most 100 Bohr radii. At about that, electrons settle into a crystal. |
| `canonical_mean_energy` | `canonical_ensemble` | Positive absolute temperature and a nonempty list or tuple of microstate energies. |
| `canonical_pressure` | `canonical_ensemble` | Positive absolute temperature and a nonempty list or tuple of differentiable levels. |
| `canonical_free_energy` | `canonical_ensemble` | The absolute temperature is positive. |
| `helmholtz_entropy` | `canonical_ensemble` | The absolute temperature is positive. |
| `canonical_entropy` | `canonical_ensemble` | The absolute temperature is positive. |
| `quadratic_equipartition` | `statistical_mechanics` | Positive stiffness in energy units and positive absolute temperature. |
| `monatomic_entropy` | `statistical_mechanics` | Positive amount, volume, particle mass and temperature, with fewer than one particle per 100 thermal cells. |
| `identical_gas_mixing` | `statistical_mechanics` | Both amounts are positive, at the same temperature and molar volume, and have fewer than one particle per 100 thermal cells. |
| `sommerfeld_heat_capacity` | `electron_gas` | Positive electron amount and Fermi energy, with positive kT at most one hundredth of the Fermi energy. |
| `lennard_jones_virial_bounds` | `virial_coefficients` | Absolute temperature, minimum separation, and well depth are positive. The well depth is at most 60000 k T for the bounded exponential. |
| `stokes_drag` | `viscous_flow` | The fluid must flow far more smoothly than in a tap: a Reynolds number below 0.1. |
| `helmholtz_ideal_pressure` | `gases` | Pressure, volume, amount, and temperature are positive. |
| `ideal_gas` | `gases` | Pressure, volume, amount, and temperature are positive. |
| `boyle` | `gases` | The pressures and volumes of both states are positive. |
| `charles` | `gases` | The volumes and absolute temperatures of both states are positive. |
| `faxen_force` | `uneven_flow` | The ball creeps: the Reynolds number of its speed against the fluid is below 0.1. |
| `faxen_torque` | `uneven_flow` | The ball turns slowly against the fluid: the Reynolds number of its rim is below 0.1. |
| `euler_streamline_momentum` | `ideal_flow` | The density along the streamline is positive. |
| `isentropic_enthalpy_gradient` | `ideal_flow` | The density along the streamline is positive. |
| `bernoulli_streamline_differential` | `ideal_flow` | The density along the streamline is positive. |
| `brownian_motion` | `diffusion` | The time is over a thousand times as long as a grain remembers its last push. |
| `smoluchowski_flux` | `equilibrium_diffusion` | Density, mobility, and thermal energy are positive. |
| `boltzmann_density_gradient` | `equilibrium_diffusion` | Density, mobility, and thermal energy are positive. |
| `equilibrium_flux_balance` | `equilibrium_diffusion` | Positive density, mobility, and thermal energy, with zero flux and nonzero density gradient. |
| `einstein_diffusion` | `equilibrium_diffusion` | Positive density, mobility, and thermal energy, with zero flux and nonzero density gradient. |
| `blast_wave` | `blast_waves` | The pressure behind the front is over 10 times the pressure `outside`, ahead of it. |
| `currents_balance` | `circuits` | The circuit is at most a tenth as long as the waves its signals would make. |
| `voltages_balance` | `circuits` | The circuit is at most a tenth as long as the waves its signals would make. |
| `johnson_nyquist` | `noise` | The highest frequency is so low that h f is below a fiftieth of k T. |
| `hooge` | `flicker_noise` | The frequency is from 10 Hz to 30 kHz, and the sample has carriers (more than none). |
| `rayleigh` | `photon_scattering` | The particle is at most a tenth of a wavelength across. |
| `thin_lens` | `optics` | The opening is over 100 wavelengths wide, so light can be drawn as rays. |
| `coulomb_law` | `electrostatics` | Two point charges are at a positive separation. |
| `wave_speed` | `light` | A vacuum wave has positive wavelength and frequency. |
| `photoelectric` | `light` | One photon has enough energy to free an electron from a metal with positive work function. |
| `tangential_electric_is_continuous` | `polarization` | Both wave admittances are positive. |
| `tangential_magnetic_is_continuous` | `polarization` | Both wave admittances are positive. |
| `fresnel_reflection` | `polarization` | Both wave admittances are positive. |
| `fresnel_transmission` | `polarization` | Both wave admittances are positive. |
| `fresnel_preserves_power` | `polarization` | Both wave admittances are positive. |
| `fermat` | `least_time` | The nearest the light comes to a surface or an edge is over 100 wavelengths. |
| `equal_times` | `least_time` | The nearest the light comes to a surface or an edge is over 100 wavelengths. |
| `stoletov` | `photocurrents` | The current is below the Child and Langmuir limit of a flat gap, so no cloud forms. |
| `wkb_transmission` | `semiclassical` | The barrier action is in units of angular momentum and exceeds hbar. |
| `bohr_sommerfeld` | `semiclassical` | The level is a nonnegative integer and the one-way action is positive, in J s. |
| `quantum_virial` | `semiclassical` | Rational power and energy averages in J or exact atomic units, with T >= 0. |
| `hellmann_feynman` | `energy_slopes` | H and dH are real symmetric matrices of one size at x, `index` counts a level of H from 0 at the bottom, and no other level touches it at x or a thousandth to either side. |
| `mean_field_closure` | `crowd_correlations` | Every other particle is distributed as a product with the particles in `who`, so each distribution of `who` with one more is the product of the two. |
| `momentum_is_conserved` | `mechanics` | Every speed is below a tenth of the speed of light. |
| `boosted_light_frequency` | `relativity` | The boost is subluminal with its positive Lorentz factor, positive frequencies, and cosines in [-1, 1]. |
| `boosted_light_direction` | `relativity` | The boost is subluminal with its positive Lorentz factor, positive frequencies, and cosines in [-1, 1]. |
| `light_aberration` | `relativity` | The boost is subluminal with its positive Lorentz factor, positive frequencies, and cosines in [-1, 1]. |
| `transverse_doppler` | `relativity` | The ray is perpendicular to a subluminal boost in the observer frame. |
| `energy_of_motion` | `mechanics` | The speed is below a tenth of the speed of light. |
| `rocket_equation` | `mechanics` | Mass remains positive, cannot increase, and exhaust speed and gain are Newtonian. |
| `normal_collision_impulse` | `mechanics` | Positive masses and approach speed, with restitution between zero and one. |
| `oblique_collision` | `mechanics` | Positive masses, a unit normal, approach, Newtonian speeds, and restitution in [0, 1]. |
| `power_law_virial` | `mechanics` | Mean kinetic energy is nonnegative, all energies have matching units, and the degree is dimensionless. |
| `euler_axis` | `rigid_bodies` | The principal moments are positive and obey the triangle inequalities. |
| `rotational_energy_is_constant` | `rigid_bodies` | The principal moments are positive and obey the triangle inequalities. |
| `spatial_angular_momentum_is_constant` | `rigid_bodies` | The principal moments are positive and obey the triangle inequalities. |
| `transverse_slope_product` | `rigid_bodies` | The principal moments are positive, strictly increasing, and k ≤ i + j. Spin is nonzero. |
| `intermediate_axis_is_unstable` | `rigid_bodies` | The principal moments are positive, strictly increasing, and k ≤ i + j. Spin is nonzero. |
| `kepler_orbit_closes` | `orbital_closure` | The pull is positive, the specific angular momentum is nonzero, and 0 ≤ e < 1. |
| `harmonic_orbit_closes` | `orbital_closure` | The angular frequency is positive and the initial state has two planar coordinates. |
| `small_pendulum` | `oscillations` | The pendulum swings less than 0.1 radians, about 6 degrees, to each side. |
| `lagging_tide_moves_a_moon_out` | `tidal_friction` | The friction is above zero and the moon is at least 10 radii of the planet away. |
| `dust_follows_the_gas` | `dust` | The column is above zero and at most 3e21 cm^-2, so E(B-V) is at most 0.5. |
| `dust_dims_by_the_mean_curve` | `dust` | The light is from 0.303 to 0.909 micrometres, and R_V is from 2.5 to 6. |
| `static_friction` | `rubbing` | The surfaces do not slide on each other. |
| `kinetic_friction` | `rubbing` | The surfaces slide on each other, at any speed above zero. |
| `resonance_peak` | `rubbing` | The damping is above zero and below sqrt(2 m k), so that the swing is widest at a frequency above zero. |
| `patches_keep_their_area` | `hamiltonian_motion` | Nothing rubs: the share of its momentum that a body loses each second is zero. |
| `kepler_third` | `orbits` | Gravity is weak: the orbit is over 1000 times larger than pull / c^2. |
| `collinear_balance` | `collinear_orbits` | The three masses and the ratio are all above zero. |
| `pressure_holds_the_weight` | `star_interiors` | Gravity is weak: the layer is over 1000 times further out than G M / c^2. |
| `a_boiling_star_is_lit_by_protons` | `small_stars` | The star has 0.35 suns or less, and the electrons in its middle are not far above ideal. |
| `a_planet_hides_its_share_of_the_star` | `exoplanets` | The planet is smaller than the star. |
| `light_bends` | `curved_spacetime` | Light passes over 1000 times further out than pull / c^2. |
| `orbits_turn` | `curved_spacetime` | The closest point of the orbit is over 1000 times further out than pull / c^2. |
| `edges_never_shrink` | `rotating_black_holes` | Every hole has a mass above zero and a turn of at most its mass. |
| `orbits_shrink` | `gravitational_waves` | The masses move slowly: one orbit takes over 10,000 times G M / c^3. |
| `friedmann_constraint` | `expansion` | The scale factor is positive, and matter and radiation shares are nonnegative. |
| `friedmann_acceleration` | `expansion` | The scale factor is positive, and matter and radiation shares are nonnegative. |
| `curvature_growth` | `expansion` | Expansion decelerates at a positive scale factor with nonnegative matter and radiation. |
| `radiation_bounds_expansion` | `expansion` | The scale factor and radiation share are positive, and matter and vacuum are nonnegative. |
| `flat_friedmann` | `expansion` | Distances exceed a hundredth of today's, and the matter share is nonnegative. |
| `quadratic_potential` | `inflation` | The squared inflaton mass is positive. |
| `potential_eta` | `inflation` | The potential energy density is positive. |
| `quadratic_slow_roll` | `inflation` | The field is nonzero and its squared mass is positive. |
| `slow_roll_friedmann` | `inflation` | The universe expands and the potential energy density is positive. |
| `slow_roll_friction` | `inflation` | The universe expands. |
| `quadratic_roll_rate` | `inflation` | The universe expands on the positive-field branch with positive squared mass. |
| `efolds` | `inflation` | The positive field rolls downhill and both diagnostics stay within the stated tolerance. |
| `superhorizon_matter` | `cmb_perturbations` | The dimensionless gravitational potential has magnitude under one hundredth. |
| `adiabatic_photons` | `cmb_perturbations` | The dimensionless gravitational potential has magnitude under one hundredth. |
| `emission_temperature` | `cmb_perturbations` | The dimensionless gravitational potential has magnitude under one hundredth. |
| `sachs_wolfe` | `cmb_perturbations` | The dimensionless gravitational potential has magnitude under one hundredth. |
| `causally_disconnected` | `cmb_perturbations` | The comoving separation and particle-horizon radius are positive lengths. |
| `silk_damping` | `cmb_perturbations` | The length is positive and redshift is between 1000 and 1500 inclusive. |
| `bao_ruler` | `cmb_perturbations` | The length is positive and the drag redshift is above zero and below ten million. |
| `friedmann` | `expansion` | Distances were over a hundredth of what they are today. |
| `hubble_law` | `expansion` | The galaxy moves away at less than a tenth of the speed of light. |
| `rolling_acceleration` | `turning_bodies` | The friction needed to keep the body from slipping is no more than the ground can give. |
| `top_precession` | `turning_bodies` | The top spins over 100 times faster than it precesses, and its sideways inertia is small. |
| `foucault_turn` | `turning_bodies` | The pendulum swings less than 0.1 radians, and its own turn is under 1% of the Earth's. |
| `clairaut` | `turning_bodies` | The outward acceleration at the equator is above zero, under a two-hundredth of gravity. |
| `doppler` | `waves` | The source is slower than sound, and the listener does not run away faster than sound. |
| `mach_cone` | `waves` | The source moves faster than sound, which is above zero. |
| `shallow_water` | `waves` | The water is under a twentieth of a wavelength deep, and the waves are 25 cm or longer. |
| `deep_water` | `waves` | The water is deeper than half a wavelength, and the waves are 25 cm or longer. |
| `harmonic` | `waves` | The mode is a whole number from 1 up, and the lowest note is above zero. |
| `closed_pipe_harmonic` | `waves` | The mode is a whole number from 1 up, and the lowest note is above zero. |
| `green` | `shoaling_waves` | The same range as for `shoaled_height`: the end height is only what is being checked. |
| `d_alembert` | `guided_motion` | The shift is not zero, and no constraint changes along it. |
| `feigenbaum_scaling` | `chaos` | The last gap, between the second and third values, is below a two-hundredth. |
| `full_map_exponent` | `chaos` | r is 4, and k is between 0 and 2^length - 1. |
| `grows_exponentially` | `chaos` | The first gap is above zero, the later one below a hundredth of a radian, and time is not negative. |
| `fourier` | `heat_flow` | The slab is at least a micrometre thick: in a thinner film heat can fly across unhindered. |
| `newton_cooling` | `heat_flow` | The body is within a sixtieth of its surroundings' absolute temperature of them, and the time constant is above zero and the time is not negative. |
| `linear_expansion` | `heat_flow` | The temperature changes by at most 30 K: a metal's coefficient then moves by under 5%. |
| `kirchhoff` | `heat_flow` | Both are for the same wavelength of light (and the same direction and polarization). |
| `convection_onset` | `heat_flow` | The layer is warmer below and at least ten times wider than deep, so sides hardly matter. |
| `counterflow_effectiveness` | `stream_exchange` | The exchanger has positive length and conductance, so its NTU is positive. |
| `laminar_plate` | `convection` | The flow stays smooth along the plate: a Reynolds number below 500,000 (from the length), and motion spreads in the fluid at least 0.6 times as fast as heat does: a Prandtl number of at least 0.6. |
| `zuber` | `convection` | The surface is at least ten times as wide as the capillary length, so the vapour leaves by waves and not by one bubble. The heat of boiling, the densities, and the tension are above zero, and the liquid is denser than its vapour. |
| `laplace` | `surfaces` | The smaller radius of the surface is at least 1 nm, and the tension is above zero. |
| `jurin` | `surfaces` | The tube is under two ninths of the capillary length wide, and the liquid wets it at an angle of at most 60 degrees. |
| `kelvin` | `surfaces` | The smallest radius of the surface is at least 9 nm, and the rest are above zero. |
| `film_pull` | `surfaces` | The tension and the length are above zero. |
| `rayleigh_plateau` | `surfaces` | The radius and the wavelength are above zero. |
| `biot_savart` | `currents` | The piece is shorter than a tenth of the distance from it to the place. |
| `cyclotron_law` | `charges_in_fields` | The speed is above zero and below a tenth of light's, and mass and field are above zero. |
| `drift_law` | `charges_in_fields` | The electric field is across the magnetic one, and E / B is below a tenth of light's. |
| `velocity_filter` | `charges_in_fields` | The speed is below a tenth of the speed of light, and the magnetic field is not zero. |
| `magnetic_mirror` | `charges_in_fields` | The circle is under a twentieth of the bottle, and the pitch sine is 3/5 up to below 1. |
| `induction` | `magnetism` | The number of turns and the elapsed time are positive. |
| `long_coil` | `coils` | The coil is at least ten times as long as it is wide. |
| `curie_law` | `magnetic_materials` | The magnetic energy g mu_B S B is below a tenth of k T. |
| `curie_weiss` | `magnetic_materials` | The Weiss temperature is above zero, and the sample is at 3/2 of it or warmer. |
| `langevin_diamagnetism` | `magnetic_materials` | The atom has no net angular momentum, so only the diamagnetic part is left. |
| `stoner_wohlfarth_switching` | `remembering_magnets` | The anisotropy and the saturation are above zero, and the angle is from 0 to a quarter turn. |
| `bloch_wall_width` | `remembering_magnets` | The exchange stiffness and the anisotropy are above zero. |
| `bloch_wall_energy` | `remembering_magnets` | The exchange stiffness and the anisotropy are above zero. |
| `mean_field_neel_point` | `opposite_spins` | The coupling is above zero, there is a neighbour, and the spin is 1/2, 1, 3/2, ... |
| `curie_weiss_antiferromagnet` | `opposite_spins` | The Weiss temperature is above zero, and the sample is at five times it or warmer. |
| `pauli_paramagnetism` | `opposite_spins` | The electrons are degenerate: kT is at most a hundredth of the Fermi energy. |
| `landau_diamagnetism_of_free_electrons` | `opposite_spins` | The electrons are degenerate: kT is at most a hundredth of the Fermi energy. |
| `lever_rule` | `alloys` | The overall composition lies strictly between those of the two phases, the first below. |
| `miscibility_gap` | `alloys` | The heat of mixing and the temperature are above zero. |
| `on_the_ideal_lens` | `alloys` | The metals are listed, the first melts lower, and T is between their melting points. |
| `hume_rothery_size` | `alloys` | Radii are listed for both metals. |
| `spontaneous_magnetization` | `lined_up_spins` | Yang's formula needs a temperature below the critical one: sinh(2J/kT) above 1. |
| `order_at_least_peierls_floor` | `peierls_order` | The sheet is cold: u = e^(-2J/kT) is at most 1/5, so kT is at most 1.24 J. |
| `mean_field_magnetization` | `lined_up_spins` | Mean field has a magnetic solution only when zJ is above kT. |
| `drude` | `conduction` | The field changes less than once in a tenth of a turn per collision: 2 pi f time < 1/10. |
| `relaxation_momentum` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `carrier_current` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `steady_drude_response` | `conduction` | Carrier mass, number density, and relaxation time are positive. |
| `hall` | `conduction` | An electron turns by less than a tenth of a radian between collisions: e B time / mass. |
| `wiedemann_franz` | `conduction` | The temperature is within 1 K of 273 K, and k T < E_Fermi / 10. The 30% is the spread of the table that it is tested on, and predicts nothing for metals outside that table. |
| `quantum_hall` | `conduction` | The filling is a whole number, and the level spacing is over ten times k T. |
| `balance_of_neutrons_and_protons` | `first_minutes` | The weak reactions are at least 20 times faster than the expansion. |
| `photons_hold_deuterium_back` | `first_minutes` | The temperature and baryons per photon are above zero, the deuterons are not negative, and the temperature is under a tenth of the rest energy of a nucleon. |
| `neutrons_end_up_in_helium` | `first_minutes` | The temperature and baryons per photon are above zero, neutrons per proton are not negative, and fewer than one photon per baryon can split a deuteron. |
| `saha` | `oldest_light` | The share is between 0 and 1, the temperature and atoms are above zero, and helium is under a hundredth ionised, so hydrogen gives nearly all the electrons. |
| `acoustic_angle` | `oldest_light` | The angle, horizon, and distance are above zero, and the angle is under a tenth of a radian, where an angle and its sine agree. |
| `tully_fisher` | `galaxies` | The mass is above zero, the flat speed is 50 km/s or more, or its bounds reach it, and those bounds stay above zero. |
| `einstein_ring` | `galaxies` | The angle and the distances are above zero, and the ring is under a hundredth of a radian across from its centre. |
| `tight_binding` | `bands` | The wave number is within pi / a of zero, where each state is listed once. |
| `effective_mass` | `bands` | The wave number is less than a quarter of one over the spacing. |
| `counting` | `bands` | The cell holds 1 to 4 electrons, both hops are above zero, and the cell has an odd number of electrons or the two hops differ by more than 2%. |
| `mass_action` | `bands` | Electrons are fewer than a twentieth of the states of the conduction band, and holes fewer than a twentieth of those of the valence band. |
| `junction_voltage` | `bands` | Both sides hold more than 500 n_i dopants, and the donors are fewer than a twentieth of the states of the conduction band and the acceptors of the valence band. |
| `shockley` | `bands` | The forward voltage is below the built-in step, so a barrier is left. |
| `square_law` | `semiconductors` | The gate is above threshold by at least 10 kT/e, the drain is not below the source, and the most that the drain takes off the channel, V_D or V_G - V_T if less, is at most a twentieth of the voltage that the critical field E_c makes along the channel, E_c L: velocity saturation then changes the current by at most 5%, as `channel_with_velocity_limit` finds it. |
| `dispersion` | `waves_of_atoms` | The wave is longer than two spacings: the wavenumber is at most pi over the spacing. |
| `sound_speed` | `waves_of_atoms` | The wave is more than 60 spacings long: the wavenumber times the spacing is below 1/10. |
| `gap_between_branches` | `waves_of_atoms` | The two masses differ. |
| `cold_solid` | `waves_of_atoms` | The temperature is below a fortieth of the Debye temperature. |
| `debye` | `waves_of_atoms` | The temperature is at least a quarter of the Debye temperature. |
| `debye_shielding` | `plasma` | The shielding sphere holds at least ten electrons, and an electron in the potential has less energy than k T. |
| `saha_equation` | `plasma` | The Debye sphere of the freed electrons holds at least ten of them. |
| `frozen_in_field` | `plasma` | The field takes 100 times longer to seep through the matter than the matter to move. |
| `lawson_criterion` | `plasma` | Bremsstrahlung is under a fifth of the helium heat, and the temperature is at most 100 keV, where the table of reactivities ends. |
| `low_energy_area` | `scattering` | The wave is slow: k times the scattering length is below 1/20 and k times the reach is below 1/10, and the length is not far below the reach: at least 50 k^2 reach^3. |
| `born_shift` | `scattering` | The well is shallow: k0 a is below 1/2. |
| `rutherford` | `scattering` | The two particles differ, the screen is wide (q L above 20), and Born holds: C / (hbar v) is below 1/10. |
| `mott` | `scattering` | The spin is 0, 1/2, 1, ...; the speed is under a fifth of light; both screens are wide (q L above 20, for the angle and for pi - angle); and Born holds: C / (hbar v) is below 1/10. |
| `trap_condensate_fraction` | `cold_atoms` | The temperature is at or below the transition temperature that counting gives, which is `transition_temperature` and not the large-N `critical_temperature`, and there are at least 10,000 atoms. |
| `doppler_floor` | `cold_atoms` | The atom has two levels: one ground state, so that `ground_sublevels` is 1. |
| `quantized_whirls` | `cold_atoms` | The phase of the condensate turns a whole number of times around the loop. |
| `larmor` | `radiating_charges` | The charge moves at under a fortieth of the speed of light. |
| `raoult` | `solutions` | The solvent is more than nine tenths of the molecules, and at most all of them. |
| `henry` | `solutions` | The dissolved gas is under 0.1 mol/L, which is under 0.2% of the molecules. |
| `solubility_product` | `solutions` | Concentrations stand in for activities to a fifth, by the law of Debye and Hueckel. |
| `common_ion_effect` | `solutions` | Concentrations stand in for activities to a tenth, by the law of Debye and Hueckel. |
| `debye_hueckel` | `solutions` | Charges multiply to at most 2, and that times the ionic strength is at most 0.006 mol/kg. |
| `extended_debye_hueckel` | `titrations` | The ions are single charges and the strength is at most 0.1 mol/kg. |
| `davies` | `titrations` | The ions are single charges and the strength is at most 0.2 mol/kg. |
| `ion_pairing` | `ion_pairs` | Ions of charge two, and a salt of 0.25 to 0.5 mol/kg, the span of the two measurements. |
| `klevens` | `ion_pairs` | An even chain of 8 to 14 carbon atoms, the lengths between the octyl and tetradecyl. |
| `oxidation_number_of` | `oxidation` | The species is drawn (or is one atom), and no bond in it is a close call. |
| `numbers_add_up_to_the_charge` | `oxidation` | There is one number for each atom of the species. |
| `electrons_lost_equal_electrons_gained` | `oxidation` | Every species in the reaction is drawn (or one atom), and no bond is a close call. |
| `half_reactions_add_up` | `oxidation` | The first half-reaction gives off electrons and the second takes them up. |
| `dissolves_in` | `oxidation` | The first couple is a metal and its ion, and the second takes up hydrogen ions. |
| `gibbs_energy_adds` | `oxidation` | The steps' half-reactions, added up, make the whole half-reaction, or several of it. |
| `disproportionates` | `oxidation` | The first half-reaction makes the species, and the second uses it up. |
| `formula_mass_ratio` | `matter` | The two atom counts and the reference mass scale are positive. |
| `multiple_proportions` | `matter` | Both elements occur in both formulas and the reference mass scale is positive. |
| `maxwell_mean_speed` | `effusion` | Molecular mass, mean speed, outward flux, number density, and thermal scale are positive. |
| `flux_to_a_hole` | `effusion` | Molecular mass, mean speed, outward flux, number density, and thermal scale are positive. |
| `effusive_flux` | `effusion` | Molecular mass, mean speed, outward flux, number density, and thermal scale are positive. |
| `graham` | `effusion` | Both gases have positive masses, mean speeds and fluxes at one positive density and thermal scale. |
| `mass_action_loss` | `kinetics` | The concentration product is nonnegative and the rate constant positive. |
| `zero_order_integral` | `kinetics` | Concentration and elapsed time are nonnegative and the rate constant positive. |
| `first_order_integral` | `kinetics` | Concentration, rate constant and exponential factor are positive and time is nonnegative. |
| `second_order_integral` | `kinetics` | Concentration and rate constant are positive, time nonnegative, and the reciprocal is 1/C. |
| `third_order_integral` | `kinetics` | Concentration and rate constant are positive, time nonnegative, and the reciprocal is 1/C. |
| `pseudo_first_order_integral` | `kinetics` | Concentration, rate constant, exponential factor and fixed partner are positive, with nonnegative time. |
| `binding_balance` | `catalysts` | Relative activities are nonnegative and both active fractions lie between zero and one. |
| `binding_total` | `catalysts` | Relative activities are nonnegative and both active fractions lie between zero and one. |
| `inhibited_rate` | `catalysts` | Relative activities are nonnegative and both active fractions lie between zero and one. |
| `competitive_inhibition` | `catalysts` | Substrate and inhibitor activities are nonnegative and both active fractions lie in [0, 1]. |
| `pure_noncompetitive_inhibition` | `catalysts` | Substrate and inhibitor activities are nonnegative and both active fractions lie in [0, 1]. |
| `hill_occupancy` | `catalysts` | Activity is nonnegative and the free and bound fractions lie in [0, 1]. |
| `lineweaver_burk` | `catalysts` | Activity and relative rate are positive with their reciprocals, and the fractions lie in [0, 1]. |
| `eyring` | `barriers` | The barrier is over ten times the thermal energy, so few molecules are at the top. |
| `diffusion_limit` | `barriers` | At least one of the two is uncharged, so nothing pulls them together or pushes them apart. |
| `sustained_swing` | `catalysts` | A is from 1/2 to 2, and B is from 10% to 20% above 1 plus A squared, as was compared. |
| `no_faster_than_meeting` | `catalysts` | At least one of the two is uncharged, so nothing pulls them together or pushes them apart. |
| `encodes` | `genetic_code` | The gene is whole codons, begins with a start codon, and ends with its only stop. |
| `melts_within` | `dna_melting` | The salt is 1 M NaCl, for which the parameters were measured. |
| `carries` | `variants` | The file is on a reference genome on the list, and reads two of the listed bases there. |
| `born_lande` | `ionic_crystals` | Both elements are listed and differ in electronegativity by more than 1.7, and the Born exponent is from 5 to 12. |
| `spin_follows_the_gap` | `metal_complexes` | The ion is octahedral with 4 to 7 d electrons, the only counts that can fill either way, and its gap is not within 10% of the pairing energy, which is no test. |
| `spin_only` | `metal_complexes` | The ion is octahedral and its t_2g set is empty, half full, or full. |
| `eighteen_electrons` | `metal_complexes` | Every ligand is a pi acid, carbon monoxide, cyclopentadienyl, or cyanide, around a d-block metal: the rule is a tendency, and V(CO)6, ferrocenium and flat [Ni(CN)4]2- break it. |
| `rotation_lines_are_two_b_apart` | `molecular_spectra` | J is a whole number from 0, and the next turning term is under a millionth of the line. |
| `zaitsev` | `reaction_kinds` | An open-chain bromide with one Br, no carbon joined to four others, and ethoxide. |
| `proton_transfer` | `carbon_acids` | Both acids were measured in one solvent, water or DMSO, where their pKa share a scale. |
| `lowest_pka_leaves` | `carbon_acids` | All were measured in one solvent, and one has a pKa at least two units below every other. |
| `hammett` | `carbon_acids` | A meta group, or para with sigma from -0.25 to 0.3, in water, with an anchor above 0.3. |
| `more_carbons_steady_the_cation` | `carbon_cations` | Both are plain alkyl cations (no double bond beside the charge); `more` has more carbons. |
| `markovnikov` | `carbon_cations` | The alkene is drawn, and a measured energy is listed for every cation a proton can make. |
| `the_roads_run_in_opposite_orders` | `carbon_cations` | Both alkyl groups have a rate on both roads, and `more` has more carbons by the carbon. |
| `a_hydride_shift_goes_to_the_steadier_cation` | `carbon_cations` | A measured energy is listed for both cations. |
| `huckel_and_mobius` | `closing_rings` | The ring has 3 or more atoms, and an even number of electrons, no more than the atoms. |
| `light_swaps_the_rule` | `closing_rings` | The ring has 3 or more atoms, and an even number of electrons, no more than the atoms. |
| `suprafacial_cycloaddition` | `closing_rings` | Two flat chains of pi electrons, each with a pair or more, in a ring of up to 16 atoms. |
| `electrocyclic_closing` | `closing_rings` | The chain has an even number of atoms, from 4 to 16. |
| `a_rate_carries_to_another_temperature` | `closing_rings` | The rates, the barrier and the temperatures are above zero, and the new temperature is within a fifth of the known one. |
| `share_follows_count_times_reactivity` | `radical_chains` | The share is at least 10%, and the temperature is above zero and within 20 K of the one the reactivities were set at. |
| `product_ratio` | `competing_products` | The temperature is above zero. |
| `a_beat_grows_as_the_sideways_push_says` | `invented_forces` | The sideways push has only parts with `w` and `uw`, and not exactly 2 of `uw`. |
| `a_mirror_leaves_no_rhythm` | `invented_forces` | The force is the same in a mirror, and its sideways push has not exactly 2 of `uw`. |
| `freely_rotating_chain` | `polymers` | The cosine of the angle between one bond and the next is above -1 and below 1. |
| `flory_size` | `polymers` | The dimension is a whole number from 1 to 4, and the chain is swollen beyond N^(1/2) b. |
| `rubber_stress` | `polymers` | The strands are not taut: 16 times the stretch squared is below their number of steps. |
| `carothers` | `polymers` | The extent of reaction is at least 0 and below 1, so every chain is still of a size. |
| `vogel_fulcher_tammann` | `glasses` | The temperature gives a viscosity between the least and the most that the fit was made on. |
| `arrhenius_flow` | `glasses` | The temperature gives a viscosity between the least and the most that the fit was made on. |
| `kutta_joukowski` | `ideal_flow` | The flow is below three tenths of the speed of sound, so air can be taken as not squeezed. |
| `d_alembert` | `ideal_flow` | The fluid has no friction (viscosity 0) and the flow is below 0.3 of the speed of sound. |
| `helmholtz_tube` | `ideal_flow` | Friction has spread the vorticity by under a tenth of the radius of the tube: 400 nu t < r^2. |
| `darcy` | `seeping_flow` | The Reynolds number of the grains is below 1, which is where flow between them is smooth. |
| `kozeny_carman` | `seeping_flow` | The pores are open: the share of the volume that is empty is above 0 and below 1. |
| `hopkinson` | `magnetic_circuits` | The flux density is below three quarters of the density where the material saturates. |
| `gapped_ring_floor` | `magnetic_circuits` | The gap is at most one sixteenth of the root of the area, and the iron is above one. |
| `gapped_ring` | `magnetic_circuits` | The gap is between one seventieth and one sixteenth of the square root of the area, the window is at least four gaps high, and the iron is above one. |
| `electromagnet_pull` | `magnetic_circuits` | The gap is at most one fiftieth of the square root of the area, so the field is even. |
| `lambert_cosine` | `rough_surfaces` | The angle is less than a quarter turn from the normal, so the patch can be seen at all. |
| `umov` | `rough_surfaces` | The albedos are within a quarter, and all four numbers are above 0 and at most 1. |
| `slope_albedo` | `rough_surfaces` | The slope is from 0.04 to 0.31 per cent per degree, as for the asteroids it was fitted to. |
| `global_mean_energy_balance` | `energy_balance` | Global radiative balance has nonnegative fluxes and an albedo from 0 to 1. |
| `one_layer_greenhouse_bound` | `greenhouse` | Emission T^4 is nonnegative and grey absorptivity is from 0 to 1. |
| `opaque_layers_greenhouse_law` | `greenhouse` | Outgoing and ground fluxes are nonnegative, and layer count is a whole number from 0 up. |
| `logistic_growth_rate` | `populations` | Population is nonnegative, and capacity and the growth coefficient are positive. |
| `length_contraction` | `spacetime` | The frame speed is below light speed. |
| `time_dilation` | `spacetime` | The frame speed is below light speed. |

See [laws with no narrower range](language/laws.md#laws-with-no-narrower-range) for identities and definitions.
