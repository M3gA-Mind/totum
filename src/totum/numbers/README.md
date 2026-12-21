# totum.numbers

Numbers that are exact, or bounded, and what a program can say about them: quantities with units,
the bounds on inexact values, elementary functions, and exact amplitudes. Nothing here guesses.
A value is a whole number, a `Fraction`, or a `Quantity` that carries a bound on its error.

## Modules

| Module | Purpose |
| --- | --- |
| `dimensions.py` | The seven SI base units, the table of named units and prefixes, kinds that share a dimension, and products of dimensions. Needs no `Quantity`. |
| `sources.py` | `Source`, `MeasurementContext`, and the registry behind `source(...)`: where a measured number came from. |
| `fast_fractions.py` | Fractions built in lowest terms without a search for common divisors. |
| `affine.py` | Shared bounded causes, so that `x - x` stays exactly zero when `x` is only bounded. |
| `printing.py` | Exact decimal printing of a value and its error, without floats. |
| `units.py` | `Quantity` and `OwnArithmetic`: arithmetic that widens the error, `as_quantity`, `middle`. The user-facing module of the quantity. |
| `unit_parsing.py` | `parse_unit`, `quantity`, `measured`: reading units and numbers from text. |
| `readings.py` | `TemperaturePoint` (`celsius`) and `LogReading` (`ph`, `decibels`). |
| `agreement.py` | `agrees`: whether two bounded numbers could be equal, and when to refuse. |
| `balls.py` | Whole-number arithmetic on bounds, and `digits`, which sets how many are kept. |
| `exact_limits.py`, `exactness.py` | Size limits for exact results, and keeping floats out of programs. |
| `functions.py` | Roots, exponentials, logarithms, waves, and special functions with guaranteed bounds. |
| `amplitudes.py`, `turns.py` | Complex amplitudes, and exact ones made of turns around a circle. |
| `tables.py`, `fitting.py` | Unit-labelled tables and NIST levels; the data that a fitted formula used. |

## Reading order

1. `balls.py`, then `dimensions.py` and `sources.py`: the bounds and the units they hold.
2. `units.py`: `Quantity`, which everything else builds on, with `affine.py` and `printing.py`.
3. `unit_parsing.py`, `readings.py`, `agreement.py`: ways of making and comparing quantities.
4. `functions.py`, `turns.py`, `amplitudes.py`: functions and amplitudes built on quantities.

## Import cycles

`units.py` imports `unit_parsing.py` inside `Quantity.to` and `Quantity.show`, because parsing a
unit makes a `Quantity`. The other modules import `units.py` at the top.
