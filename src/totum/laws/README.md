# totum.laws

What a law of nature is, in the language. A law is a formula with a range, a docstring, and
named premises. This package freezes laws so they can be proved from each other, evaluates them
on bounded quantities, holds shortcuts against the raw physics they replace, and runs worlds
with state and a clock.

The laws themselves are written in the language, in `src/lib/`. None are defined here.

## Modules

| Module | Purpose |
| --- | --- |
| `values.py` | `evaluate`, `condition`, `agrees_on`: apply frozen polynomial comparisons to SI values, keeping error bounds and the `measured` mark. |
| `derivations.py` | `declare`, `LawDeclaration`, `LawApplication`: freeze a law's formulas and check each implication from named premises. |
| `reductions.py` | `reduction`, `Reduction`, `Trial`: a formula that stands in for a simulation, held against it on cases. |
| `worlds.py` | `world`, `rule`, `World`, `Rule`: things with state, rules for how fast it changes, and a clock that ticks by Runge-Kutta. |

## Reading order

1. `values.py`, then `derivations.py`: laws as frozen formulas.
2. `worlds.py`, then `reductions.py`: a reduction is checked against a world, and
   `worlds.py` is the raw physics it compares with.

## How it relates to the rest

- `language.py` builds `law`, `theorem`, and `@law(when=...)` on `derivations.py`.
  `totum.prover.witness` writes a `LawApplication` into the proof it records.
- A range is never optional: a law that can be computed has its range checked here, and the ranges
  are listed in [`docs/specs/ranges.md`](../../../docs/specs/ranges.md).
- A reduction must not use the formula it checks. It is worked out once, when the program is
  checked, and each reduction is listed in `docs/specs/ranges.md`.
- A world is an estimate and carries no bound, so a claim that looks at a moved world is marked as
  resting on steps in time (see `totum.checking.evidence`).
- Specs: [`worlds.md`](../../../docs/specs/worlds.md), [`ranges.md`](../../../docs/specs/ranges.md),
  [`law-standing.md`](../../../docs/specs/law-standing.md).
