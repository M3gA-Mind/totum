---
description: Why each law of the chemistry layer of the library has no narrower range.
---
# Laws with no narrower range: chemistry

These laws declare with `@law(always=...)` why their claim holds throughout the model they describe. The reason is explanatory, not a proof. See [Laws with no narrower range](../laws.md#laws-with-no-narrower-range).

- `arrhenius_from_eyring` (`barriers`): It is an identity of the algebra: the temperature in front of the exponential of Eyring's rate adds one RT to the enthalpy, at any temperature and for any molecularity.
- `catalyst_keeps_the_balance` (`catalysts`): A catalyst on both sides in equal amounts adds the same atoms and charge to each side, so it cannot change whether the reaction balances.
- `clouds_push_themselves_the_most` (`gaussian_orbitals`): The push between two clouds of charge is an inner product of the clouds, so Schwarz's inequality holds for every pair of functions.
- `hess_cycle` (`ionic_crystals`): Enthalpy is a state function, so the heat from the elements to the crystal is the same by either path, for every salt.
- `tetrahedral_is_four_ninths` (`metal_complexes`): The two gaps are two expansions of the same potential in powers of r / a, and the charge, the distance, and the size of the orbital cancel from their ratio of -4/9.
- `a_step_climbs_at_least_its_heat` (`radical_chains`): A step must climb to its end, so a step that takes in heat has a barrier at least as high, and no barrier is below zero.
- `steps_add_up` (`reaction_kinds`): What a step uses counts as minus and what it makes as plus, so what is made and used again cancels in the sum of any steps.
