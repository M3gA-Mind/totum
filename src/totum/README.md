# totum

The language itself: everything a `*.totum.py` program can say, and the machinery that checks it.

The vocabulary is defined in the modules of `language/` and exported from `__init__.py`, whose `__all__` is
what every program is given. A new word goes in both, and in
`docs/specs/language.md`.

## Modules

| Module | Purpose |
| --- | --- |
| `__init__.py` | Everything a program is given, without importing it. |
| `__main__.py` | Runs the command with `python -m totum`. |
| `language/` | The vocabulary: `molecule`, `reaction`, `theorem`, `law`, `mass`, ... |
| `chemistry.py` | `Structure`, `Species`, `Mixture`, `Reaction`, and what they conserve. |
| `bonding.py` | Drawing molecules with bonds, and which bonds atoms can form. |
| `graphs.py` | Molecules as graphs, and when two are the same. |
| `matching.py` | Pairs up atoms, to place double bonds. |
| `smiles.py` | Reading and writing SMILES. |
| `inchi.py` | Reading InChI. |
| `atoms.py` | One variable for each element: `H`, `He`, `Li`, ... |
| `molecules.py` | Common molecules, ready to use: `water`, `methane`, `glucose`, ... |
| `solver.py` | Finds balancing coefficients, and checks them. |
| `elements.py` | The periodic table. |
| `checker.py` | Runs a program and collects its problems. |
| `exactness.py` | Keeps whole-number division exact, and floats out of comparisons. |
| `units.py` | Quantities with units, and bounds on their error. |
| `evidence.py` | What each claim rests on: measurements, agreement, or neither. |
| `balls.py` | Whole-number arithmetic on those bounds. |
| `amplitudes.py` | Complex quantum amplitudes. |
| `turns.py` | Exact amplitudes, made of turns around a circle. |
| `functions.py` | Roots, exponentials, logarithms, and waves. |
| `reductions.py` | Formulas that stand in for raw physics, once compared with it. |
| `library.py` | `use`: one program building on another, and the library of laws in `src/lib/`. |
| `cli.py` | The `totum` command. |
| `errors.py` | `ChemError` and `TheoremError`. |

## Reading order

1. `errors.py`, `elements.py`, `atoms.py`: the small pieces everything else uses.
2. `units.py`, then `balls.py` and `evidence.py`: exact quantities and the bounds on them.
3. `chemistry.py`, `bonding.py`, `graphs.py`, `matching.py`, `smiles.py`, `inchi.py`, `solver.py`:
   molecules and reactions.
4. `amplitudes.py`, `functions.py`, `turns.py`, `reductions.py`: quantum amplitudes and functions.
5. `language/` and `__init__.py`: how the above becomes the vocabulary of a program.
6. `exactness.py`, `checker.py`, `library.py`, `cli.py`: running a program.
