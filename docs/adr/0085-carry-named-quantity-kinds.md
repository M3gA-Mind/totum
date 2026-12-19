# Carry named quantity kinds

## Status

Accepted

## Context

The unit parser stores a scale and SI dimensions. That makes hertz and becquerel identical, and
joules and newton metres identical, even though they describe different physical kinds. Dimensions
alone cannot tell whether a rate counts cycles or decays, or whether an energy-sized value is a
moment of force. Giving all quantities new wrapper classes would also change arithmetic throughout
the language.

## Decision

- Let `Quantity` carry an optional named kind as well as its dimensions. `Hz`, `Bq`, `J`, `cal`, and
  `eV` name frequency, activity, and energy. A torque is written explicitly, for example
  `quantity("1 N m", kind="torque")`.
- Keep values whose units do not name a kind dimension-only. They retain the existing dimension
  behavior and can combine with a named value; when exactly one operand is named, arithmetic keeps
  that kind. Arithmetic and comparisons between two different named kinds raise `ChemError`.
- Make a change between named kinds explicit with `q.as_kind("activity")` or
  `q.as_kind("torque")`. This changes the interpretation, not the stored value or scale. A named
  kind must have the matching dimensions.
- Keep dimensions as the basis for products and quotients. A kind survives multiplication or
  division by a dimensionless value, and clears when two dimensioned quantities combine. A whole
  power keeps a kind only for power one.
- When a unit expression such as `s^-1` or `N m` does not name one kind, a conversion to that
  expression can specify its interpretation with `kind=`.

## Consequences

Named Hz and Bq values no longer combine or compare directly, nor do named energy and torque values.
Callers can explicitly reinterpret a value when that is the intended science. Untagged values and
existing formula-derived values keep their dimension-only arithmetic. Arithmetic does not try to
infer a kind from dimensions or from a formula.

## Alternatives

- Continue to use dimensions alone. Rejected because it silently equates hertz with becquerel and
  energy with torque.
- Give each physical kind a separate wrapper class. Rejected because it would require separate
  arithmetic for a value representation that already tracks dimensions, errors, and sources.
- Infer a kind from the dimensions of every result. Rejected because dimensions can name multiple
  kinds, and a formula's syntax cannot establish the physical meaning of its result.
