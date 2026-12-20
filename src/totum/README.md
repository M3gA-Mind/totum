# totum

The language itself: everything a `*.totum.py` program can say, and the machinery that checks it.

The vocabulary is defined in the modules of `language/` and exported from `__init__.py`, whose
`__all__` is what every program is given. A new word goes in both, and in
`docs/specs/language.md`.

## Packages

Each package has a `README.md` with a table of its modules and an order to read them in.

| Package | Purpose |
| --- | --- |
| [`language/`](language/README.md) | The vocabulary of a program: `molecule`, `reaction`, `theorem`, `law`, `mass`, ... |
| [`numbers/`](numbers/README.md) | Exact numbers: `Quantity` and its units, error balls, exactness, functions, amplitudes. |
| [`chemistry/`](chemistry/README.md) | Elements, species, bonds, molecular graphs, SMILES and InChI, mechanisms, balancing, networks. |
| [`biology/`](biology/README.md) | DNA, RNA, and protein sequences, and genotype files. |
| [`prover/`](prover/README.md) | Unknown numbers, the search for proofs about them, and `witness`, which writes proofs down. |
| [`certificates/`](certificates/README.md) | The second checker: reads written proofs, imports only the standard library. |
| [`motions/`](motions/README.md) | Theorems about motion: joining them, orbits, flows, methods, and stability. |
| [`algebra/`](algebra/README.md) | Exact finite structures with checked witnesses: vectors, linear programs, Markov chains. |
| [`laws/`](laws/README.md) | Law declarations and derivations, reductions, and worlds. |
| [`search/`](search/README.md) | Claims that a search may guess, the questions that judge them, and their records. |
| [`checking/`](checking/README.md) | Running a program: the checker, evidence, `use` and the library, the verdict cache. |

## Top-level modules

| Module | Purpose |
| --- | --- |
| `__init__.py` | Everything a program is given, without importing it. |
| `__main__.py` | Runs the command with `python -m totum`. |
| `prelude.py`, `prelude.pyi` | Explicit imports of those names, and their types for editors. |
| `errors.py` | `ChemError` and `TheoremError`. |
| `cli.py` | The `totum` command. |

## How the parts depend on each other

`errors.py` and `numbers/` are at the bottom. `chemistry/`, `biology/`, `algebra/`, and `motions/`
build on them and on `prover/`. `language/` gathers words from all of these, and `__init__.py`
gives them to programs. `checking/` runs a program and records what each claim rests on.

`certificates/` stands apart. It imports nothing else of Totum, so a mistake in the prover cannot
make it accept a proof. The prover and the packages that use it write proofs down with
`prover/witness.py`, and `certificates/` checks them again.

## Reading order

1. `errors.py`, then `numbers/`: exact quantities and the bounds on them.
2. `chemistry/`: molecules and reactions.
3. `prover/`: unknowns and proofs about every case.
4. `certificates/`: how a written proof is checked without the prover.
5. `motions/`, `algebra/`, `laws/`: the proof rules for motion, finite structures, and laws.
6. `language/` and `__init__.py`: how the above becomes the vocabulary of a program.
7. `checking/` and `cli.py`: running a program.
