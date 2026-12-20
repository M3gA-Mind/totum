# totum.chemistry

Molecules and what they do. A molecule is a formula, or a drawing with bonds, that Totum can
read, write, compare, and balance. A reaction conserves atoms and charge, and a mechanism moves
electrons so that it cannot lose any. A reaction network is many reactions at once, with exact
stoichiometry and steady-state proofs.

Everything is exact: whole numbers and `Fraction`. A float never appears except when printing.

## Modules

| Module | Purpose |
| --- | --- |
| `elements.py` | The periodic table: `Element` with symbol, number, isotope, and standard atomic weight. |
| `atoms.py` | One variable for each element: `H`, `He`, `Li`, ... Written out so editors can complete them. |
| `species.py` | `Structure` (a formula), `Species`, `Mixture`, `Reaction`, and what a reaction fails to conserve. |
| `bonding.py` | Drawing molecules with `-`, `double`, `ring`, and which bonds each atom can form. |
| `graphs.py` | Molecules as graphs. `match` finds when two are the same by search and `holds` checks it. |
| `drawings.py` | Every standard way to draw one molecule, so a mechanism does not depend on which was typed. |
| `matching.py` | `pair_up`: gives each atom a partner, to place double bonds. |
| `smiles.py` | Reading and writing SMILES (OpenSMILES). |
| `inchi.py` | Reading InChI. Totum does not write it. |
| `molecules.py` | Common molecules, ready to use: `water`, `methane`, `glucose`, ... |
| `solver.py` | `solve`: the smallest whole coefficients that balance a reaction, checked before returning. |
| `mechanisms.py` | `site`, `arrow`, `mechanism`: kinds of reactions, found by moving electrons. |
| `mechanism_graphs.py` | Joining, splitting, and counting electrons on the drawings that `mechanisms.py` moves electrons on. |
| `networks.py` | `network`, `ReactionNetwork`: stoichiometry, conserved pools, deficiency, mass-action rates, `check_balance`, `consistent`, `no_atp_cycle`, gene rules. |
| `network_exchanges.py` | `exchange`, `medium`: boundary columns with exact uptake and secretion limits. |
| `network_fluxes.py` | `at_most`, `blocked`, `coupled`: steady-state flux bounds, as linear programs with their dual witnesses. |
| `network_production.py` | `weakly_producible`, `cannot_make`: whether a species can be made at steady state. |
| `network_knockouts.py` | `without`, `essential`: delete a gene and prove the objective is lost. |

## Reading order

1. `elements.py`, `atoms.py`, `species.py`: what a formula, a species, and a reaction are.
2. `bonding.py`, `graphs.py`, `matching.py`, `drawings.py`: drawing a molecule and telling when two
   drawings are one molecule.
3. `smiles.py`, `inchi.py`, `molecules.py`, `solver.py`: reading, naming, and balancing.
4. `mechanism_graphs.py`, then `mechanisms.py`: moving electrons.
5. `network_exchanges.py`, `networks.py`, `network_fluxes.py`, `network_production.py`,
   `network_knockouts.py`: networks, from the boundary to proofs about steady state.

## How it relates to the rest

- Nothing here is trusted by search. `solve` checks its answer with `Reaction.imbalances`,
  `graphs.match` checks each pairing with `holds`, and a mechanism re-checks where its sites
  were placed and which electrons moved without using how the search found them.
- The network proofs are written down (`network_production` records) and `certificates.py` checks
  them again from the model and the witness: `check_network_certificate` for the structure of a
  network, and the `network_production` rule for conservation obstructions, flux witnesses, flux
  maxima, and infeasibility. `networks.py` calls `algebra.linear_programs` for the search.
- `biology` reads sequences; the library in `src/lib/` builds cells from networks and gene rules.
- Words such as `molecule`, `reaction`, `network`, and `cannot_make` are exported by
  `totum/__init__.py` and `language.py`.
- Specs: [`mechanisms.md`](../../../docs/specs/mechanisms.md), [`networks.md`](../../../docs/specs/networks.md).
