---
description: Checked ranges for chemical reactions, sequences, and molecular materials.
---

# Chemical and material ranges

These laws continue the [ranges catalog](../ranges.md#ranges-that-are-checked).

| Law | Program | Holds when |
| --- | --- | --- |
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
