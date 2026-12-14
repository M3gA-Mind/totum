# Examples

Complete programs, checked in CI. Start with `combustion.chem.py`: it is the shortest tour of
the language.

```sh
uv run chemlean examples/combustion.chem.py   # check one program, then run its @main
uv run chemlean examples                      # check them all
```

Each program starts from its `@main` function, which is called last, and only if every
claim in the file held. Look for the comment `# Prints:` just above `@main`: it shows exactly
what the program prints, so you can see the result without running anything. A test runs each
program and fails if that comment is out of date.

| Program | What it shows |
| --- | --- |
| [`bigger_term_by_term.chem.py`](bigger_term_by_term.chem.py) | Claims that one side is larger than the other because each part of it is: two sums each cubed, and a quotient of products. |
| [`by_cases.chem.py`](by_cases.chem.py) | Proofs with an `if` on unknown numbers: a rope that only pulls, the larger of two lengths, and a push forwards or backwards. Each is shown on every path. |
| [`carbon_monoxide_and_steam.chem.py`](carbon_monoxide_and_steam.chem.py) | A reaction that average bonds get wrong, worked out from electrons. Takes several minutes. |
| [`combustion.chem.py`](combustion.chem.py) | Burning methane. Check this with `uv run chemlean examples/combustion.chem.py`. |
| [`benzene.chem.py`](benzene.chem.py) | How much stronger benzene is than its bonds, from its nuclei and electrons. Takes about a minute. |
| [`bouncing_ball.chem.py`](bouncing_ball.chem.py) | A ball that bounces is never above where it was dropped: a proof through every flight and every bounce. |
| [`bounces_add_up.chem.py`](bounces_add_up.chem.py) | A ball that bounces for ever travels a finite way: three inductions, one resting on the other two, for every bounce. |
| [`series_bounds.chem.py`](series_bounds.chem.py) | A geometric sum, and the tail of a power series, are bounded after any number of terms, with a bound on the coefficients. |
| [`bond_strengths.chem.py`](bond_strengths.chem.py) | How strongly four small molecules hold together, found in four ways and measured. Takes about a minute. |
| [`nothing_runs_out.chem.py`](nothing_runs_out.chem.py) | A reaction never uses up all of what it runs on, no part of an epidemic goes below zero, and a cup of coffee never cools past the room, for every rate. |
| [`common_molecules.chem.py`](common_molecules.chem.py) | Unit tests for common molecules, one claim per line. |
| [`counting_levels.chem.py`](counting_levels.chem.py) | A search for laws about how many levels a flat molecule can have: which were proved, which are open, and which needed a large molecule to break. It keeps a [record](counting_levels.jsonl). |
| [`find_what_lasts.chem.py`](find_what_lasts.chem.py) | From the law of gravity alone, what never changes as a planet goes round, and why a body that is fast enough never comes back. Both are found, and then proved. |
| [`follow_an_orbit.chem.py`](follow_an_orbit.chem.py) | Motions without a formula, followed with a bound on each error: planets with many speeds to their far ends, and three bodies from a row to a triangle. |
| [`every_case.chem.py`](every_case.chem.py) | Proofs about motion for every mass, distance, and speed: energy lasts, escape is for ever, and the two steps of that proof are joined. |
| [`heating_water.chem.py`](heating_water.chem.py) | Building on the library: how much methane does it take to heat a bath? |
| [`inventing_forces.chem.py`](inventing_forces.chem.py) | A search for forces that make two bodies keep a rhythm: which guesses broke, on which force, and which are left. It keeps a [record](inventing_forces.jsonl). |
| [`products_of_facts.chem.py`](products_of_facts.chem.py) | Claims that need a product of three given facts, such as `(a - b)**3 >= 0` from `a >= b`, shown with no help. |
| [`proton_thief.chem.py`](proton_thief.chem.py) | Predicting which molecule takes a proton from which, from their electrons alone. Takes about half a minute. |
| [`redox.chem.py`](redox.chem.py) | Ions, half-reactions, and isomers. |
| [`reading_a_genome.chem.py`](reading_a_genome.chem.py) | Reads a made-up genome, as 23andMe gives it, and says what is known of five variants in it: copies, and what was measured about each molecule, with sources. Never health. |
| [`searching_graphs.chem.py`](searching_graphs.chem.py) | A small search for laws about flat carbon molecules, which keeps each guess and what broke it in a [record](searching_graphs.jsonl). |
| [`shortcuts.chem.py`](shortcuts.chem.py) | Why formulas are worth having: they give what nature does without following every step. |
| [`nearby_motions_drift_apart.chem.py`](nearby_motions_drift_apart.chem.py) | Two paths of one law, one of them pushed a little: Gronwall's inequality bounds how far apart they get, with and without the exponential. |
| [`the_limit_of_a_row.chem.py`](the_limit_of_a_row.chem.py) | Two numbers that are within `first / 2^n` of each other for each n are the same: a claim for each n, shown with one n that is large enough. |
| [`sliding_puck.chem.py`](sliding_puck.chem.py) | A puck on ice that nobody has measured: its speed settles at some number, and unless that is zero, it passes every mark. |
| [`strange_mixtures.chem.py`](strange_mixtures.chem.py) | Mixing things nobody told Chemlean about: what it predicts from bond energies, and where it is wrong. Change its last lines to try your own. |
| [`why_methane_condenses.chem.py`](why_methane_condenses.chem.py) | What holds molecules together that have no charge, no dipole, and no hydrogen bond. Takes about four minutes. |
| [`world_in_time.chem.py`](world_in_time.chem.py) | Sand sinks through whirling water, followed through time and back to the start. |

## Experiments

[`experiments/`](experiments/README.md) holds famous experiments, each one run against the
library in `src/lib/`.

## Writing a new example

- Give it a docstring that says what it shows.
- Put every claim in a `@theorem`, a `@law`, or a top-level `assert`, with a comment on where
  any measured number comes from.
- Print only from the function marked `@main`, and copy what it prints into a `# Prints:`
  comment above it. `uv run pytest tests/test_checker.py -k prints` tells you if it differs.
