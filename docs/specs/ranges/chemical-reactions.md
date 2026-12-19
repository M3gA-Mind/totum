# Chemical reaction ranges

The [range catalog](../ranges.md) describes how Totum checks these ranges.

| Law | Program | Holds when |
| --- | --- | --- |
| `oxidation_number_of` | `oxidation` | The species is drawn (or is one atom), and no bond in it is a close call. |
| `numbers_add_up_to_the_charge` | `oxidation` | There is one number for each atom of the species. |
| `electrons_lost_equal_electrons_gained` | `oxidation` | Every species in the reaction is drawn (or one atom), and no bond is a close call. |
| `half_reactions_add_up` | `oxidation` | The first half-reaction gives off electrons and the second takes them up. |
| `dissolves_in` | `oxidation` | The first couple is a metal and its ion, and the second takes up hydrogen ions. |
| `gibbs_energy_adds` | `oxidation` | The steps' half-reactions, added up, make the whole half-reaction, or several of it. |
| `disproportionates` | `oxidation` | The first half-reaction makes the species, and the second uses it up. |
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
