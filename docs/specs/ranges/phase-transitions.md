# Phase-transition ranges

The [range catalog](../ranges.md) describes how Totum checks these ranges. The Landau polynomials and the Ginzburg-Landau functional describe a neighborhood of the transition whose temperature window depends on the material.

| Law | Program | Holds when |
| --- | --- | --- |
| `gl_free_energy_density` | `superconductivity` | Positive quartic and gradient coefficients and nonnegative squared magnitudes. |
| `gl_thermodynamic_critical_field` | `superconductivity` | Below the transition with positive coefficients, bulk equilibrium and positive field. |
| `gl_coherence_length` | `superconductivity` | Below the transition with positive quartic coefficient, stiffness and coherence length. |
| `gl_penetration_depth` | `superconductivity` | Positive quartic coefficient, stiffness, density, charge scale, magnetic cost and depth. |
| `gl_length_ratio` | `superconductivity` | Below the transition with positive coefficients and lengths, and depth = kappa xi. |
| `gl_interface_energy` | `superconductivity` | The GL ratio kappa is positive. |
| `gl_superconductor_type` | `superconductivity` | The squared GL ratio kappa² is a positive number. |
| `vortices_fill_the_metal_at_the_upper_field` | `superconductivity` | The two lengths are above zero and kappa = lambda / xi is above 1 / sqrt 2: type II. |
| `vortices_form_a_triangular_lattice` | `superconductivity` | The induction is above zero: there are vortices to space. With none, the metal is in its Meissner state and has no lattice. |
| `landau_free_energy` | `landau_order` | The quartic coefficient is positive in the near-transition quartic model. |
| `landau_stationary_differential` | `landau_order` | The quartic coefficient is fixed and positive along a differentiable stationary branch. |
| `landau_curie_weiss` | `landau_order` | The temperature exceeds a positive critical temperature, with positive slope and quartic coefficient. |
| `ordered_susceptibility` | `landau_order` | The quadratic coefficient is negative, the quartic coefficient positive, and the order nonzero. |
| `landau_thermal_response` | `landau_order` | The slope, quartic coefficient, and both absolute temperatures are positive. |
| `disordered_heat_capacity` | `landau_order` | The temperature exceeds a positive critical temperature, with positive slope and quartic coefficient. |
| `ordered_heat_capacity` | `landau_order` | The absolute temperature lies strictly between zero and the critical temperature, with positive slope and quartic coefficient. |
| `sextic_stationarity` | `landau_order` | The sextic coefficient is positive and the conjugate field is zero. |
| `sextic_free_energy` | `landau_order` | The sextic coefficient is positive and the conjugate field is zero. |
| `sextic_coexistence_order` | `landau_order` | The quartic coefficient is negative, the sextic coefficient positive, and the order nonzero. |
| `sextic_coexistence_coefficient` | `landau_order` | The quartic coefficient is negative, the sextic coefficient positive, and the order nonzero. |
| `tricritical_order` | `landau_order` | The quartic coefficient is zero, the sextic coefficient positive, and the order nonzero. |
| `free_energy_scaling` | `order_in_three_dimensions` | The free-energy degree, gap exponent, and power denominator are positive. |
| `rushbrooke_equality` | `order_in_three_dimensions` | The free-energy degree 2 - alpha and the gap exponent are positive. |
| `widom_equality` | `order_in_three_dimensions` | The free-energy degree 2 - alpha, the gap exponent, and delta are positive. |
| `one_ratio_for_all` | `superconductivity` | The attraction is weak: the gap is below 2 k T_c, which leaves out lead and mercury. |
| `landau_stationarity` | `landau_order` | The quartic coefficient is positive. |
| `critical_isotherm` | `landau_order` | The quartic coefficient is positive and the quadratic coefficient vanishes. |
| `ordered_zero_field` | `landau_order` | Positive quartic coefficient, zero field, and nonzero order. |
| `ising_pair_weight` | `landau_order` | The bond is between -1 and 1 and the end spins are +1 or -1. |
| `ising_decimation` | `landau_order` | The bond is between -1 and 1 and the end spins are +1 or -1. |
| `allen_cahn_collapse` | `landau_order` | The radius and the mobility are above zero, the space has 2 or more whole dimensions, and the time is from zero up to before the domain is gone. The wall is thin beside the radius, and the phases on its two sides are equally stable. |
| `coarsening_power` | `landau_order` | The order is a scalar that is either conserved or not, and the power is above zero. |
| `clausius_clapeyron` | `phases` | The temperature is within 5% of the boiling point at one atmosphere. |
| `a_mott_lobe_reaches_down_to_this_coupling` | `lattice_bosons` | The filling is a whole number of at least one atom a well and the coupling is above 1, which every lobe tip is. |
| `the_lobe_edge_is_where_order_costs_nothing` | `lattice_bosons` | The filling is whole and at least one, the coupling is above 1, and the chemical potential is strictly between the two energies at which a well would change its count, U(g-1) and U g. |
