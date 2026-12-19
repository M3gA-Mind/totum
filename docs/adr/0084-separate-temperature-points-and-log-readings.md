# Separate temperature points and logarithmic readings

## Status

Accepted

## Context

`Quantity` stores an SI value and permits addition and subtraction of values with the same dimensions.
That is right for temperature differences, but an absolute temperature such as 20 °C is a point on an
affine scale: adding two such points has no physical meaning. Celsius also has an offset from absolute
zero, so treating it as a scaled kelvin would give wrong conversions. Logarithmic readings such as pH
and power-ratio dB are not linear quantities either. Their values depend on a reference and their
logarithms may be inexact.

## Decision

- Keep ordinary K `Quantity` arithmetic unchanged. A K quantity represents a temperature difference.
- Make absolute Celsius coordinates with `celsius(value)`, returning a distinct `TemperaturePoint`
  held internally as a bounded K quantity. A point may be shifted by a K difference. Subtracting two
  points gives a K difference; adding two points is refused.
- Make pH and dB with `ph(concentration)` and `decibels(power_ratio)`. Each returns a distinct
  `LogReading` with its scale and a dimensionless `.level` quantity. pH means
  `-log10(concentration / (1 mol/L))`; dB means `10 log10(power_ratio)` for power ratios.
- Use Totum's bounded natural logarithm and bounded arithmetic to enclose each base-ten logarithm.
  Reject concentrations of the wrong dimension, dimensioned dB inputs, and nonpositive log inputs.
- Do not provide ordinary arithmetic for logarithmic readings. A future API may define conversions
  or combinations only after their reference and scale semantics are stated.

## Consequences

Programs can state Celsius points without changing the meaning of existing K arithmetic. Temperature
differences retain normal quantities, bounds, and source provenance. pH and dB retain the log
approximation's bound, but cannot accidentally enter linear quantity arithmetic. This initial API
supports Celsius points only, and dB for power ratios only; it does not represent Fahrenheit points,
sound-pressure levels, or conversions among reference scales.

## Alternatives

- Treat Celsius as a scaled kelvin quantity. Rejected because it loses the offset and allows point
  addition.
- Add an affine-point flag to every `Quantity`. Rejected because it would change the existing quantity
  representation and arithmetic for all units.
- Store pH and dB as plain numbers. Rejected because the scale and reference would be lost and the
  bounded logarithm could be mistaken for an exact linear quantity.
