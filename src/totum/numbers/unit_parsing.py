"""Reading units and quantities from text: `parse_unit`, `quantity`, and `measured`.

`parse_unit("kJ/mol")` gives the size of a unit as a `Quantity`. `quantity("8.314 J/mol/K")` is an
exact number with a unit. `measured("9.1093837139(28)e-31 kg", "nist-codata-2022")` is a bounded
number that remembers its source. The tables of units are in `dimensions.py`.
"""

import re
from fractions import Fraction

from totum.errors import ChemError
from totum.numbers.dimensions import _NONE, _PREFIXES, _UNIT_KINDS, _UNITS, _UNPREFIXED
from totum.numbers.sources import _CODATA_2022, MeasurementContext, Source, source
from totum.numbers.units import Quantity


_FACTOR = re.compile(r"([A-Za-zµÅ]+)(?:\^(-?\d+))?", re.ASCII)
_QUANTITY = re.compile(r"\s*([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)\s*(.*?)\s*", re.ASCII)
_MEASURED = re.compile(r"\s*([+-]?\d+(?:\.(\d+))?)\((\d+)\)(?:e([+-]?\d+))?\s*(.*?)\s*", re.ASCII)


_COVERAGE = 3
"""How many standard uncertainties the bound on a measured value spans."""


# The atomic mass constant is on page 6 of the 2022 CODATA all-constants table.
_MEASURED_UNITS = {"Da": ("1.66053906892(52)e-27 kg", _CODATA_2022)}


def _lookup(name: str) -> Quantity:
    if name in _UNITS:
        return Quantity(*_UNITS[name], kind=_UNIT_KINDS.get(name))
    if name in _MEASURED_UNITS:
        return measured(*_MEASURED_UNITS[name])
    prefix, unit = name[0], name[1:]
    if prefix in _PREFIXES and unit not in _UNPREFIXED:
        if unit in _UNITS:
            size, dimension = _UNITS[unit]
            return Quantity(
                Fraction(_PREFIXES[prefix]) * size, dimension, kind=_UNIT_KINDS.get(unit)
            )
        if unit in _MEASURED_UNITS:
            return Fraction(_PREFIXES[prefix]) * measured(*_MEASURED_UNITS[unit])
    raise ChemError(f"unknown unit '{name}'")


def parse_unit(text: str) -> Quantity:
    """Read a unit such as `kJ/mol` or `J mol^-1 K^-1`. Each `/` divides by one unit."""
    result = Quantity(Fraction(1))
    for i, group in enumerate(text.split("/")):
        factors = group.split()
        if not factors and text.strip():
            raise ChemError(f"cannot read the unit '{text}'")
        for j, factor in enumerate(factors):
            match = _FACTOR.fullmatch(factor)
            if match is None:
                raise ChemError(f"cannot read '{factor}' in the unit '{text}'")
            power = int(match[2] or 1)
            # In `J/mol K` the K is ambiguous, so only a single unit may follow a slash.
            if i and j:
                raise ChemError(f"write '{text}' with one unit after each '/', as in 'J/mol/K'")
            result *= _lookup(match[1]) ** (-power if i else power)
    return result


def quantity(text: str, *, kind: str | None = None) -> Quantity:
    """Write an exact number with its unit, such as `quantity("8.314 J/mol/K")`.

    The text is a decimal or a fraction, then a unit made of names, `*`, `/`, and `^` powers. The
    number in those units is exact. A unit with a measured conversion, such as `Da`, brings its
    source and its uncertainty along. For a measured input use `measured` with its source.
    `kind` explicitly assigns one of the named quantity kinds when dimensions alone are ambiguous.
    An unreadable quantity, unknown unit, or kind with the wrong dimension raises `ChemError`.
    """
    match = _QUANTITY.fullmatch(text)
    if match is None:
        raise ChemError(f"cannot read '{text}' as a number with a unit")
    result = Fraction(match[1]) * parse_unit(match[2])
    return result if kind is None else result.as_kind(kind)


def measured(
    text: str,
    source_key: str | Source,
    *,
    temperature: Quantity | None = None,
    ph: int | Fraction | None = None,
    sample: str | None = None,
    organism: str | None = None,
) -> Quantity:
    """Write a measured number, such as `measured("9.1093837139(28)e-31 kg", "nist-codata-2022")`.

    The digits in brackets are the standard uncertainty in the last digits before them.
    The error allows for three times that, so a result is sound only if the true value is
    no further off. `source_key` is a registered key or its registered Source. Optional exact
    `temperature` in K, exact `ph`, `sample` label, and `organism` name describe the measurement
    without changing the value or its uncertainty.
    """
    if isinstance(source_key, Source):
        registered = source(source_key.key)
        if registered != source_key:
            raise ChemError(f"source key {source_key.key!r} names another registered source")
    elif isinstance(source_key, str):
        if not source_key.strip():
            raise ChemError(
                f"say where '{text}' was measured, as in measured(..., 'nist-codata-2022')"
            )
        registered = source(source_key)
    else:
        raise ChemError(f"unknown source key {source_key!r}; register it with source(...)")
    match = _MEASURED.fullmatch(text)
    if match is None:
        raise ChemError(f"cannot read '{text}' as a measured number, such as '1.234(5) kg'")
    number, decimals, uncertainty, exponent, unit = match.groups()
    scale = parse_unit(unit) * Fraction(10) ** int(exponent or 0)
    last_digit = Fraction(1, 10 ** len(decimals or ""))
    error = _COVERAGE * int(uncertainty) * last_digit
    if temperature is not None:
        if (
            not isinstance(temperature, Quantity)
            or temperature._dimension != parse_unit("K")._dimension
        ):
            raise ChemError("measurement temperature must be an exact quantity in K")
        if temperature.error:
            raise ChemError("measurement temperature must be an exact quantity in K")
        temperature_value = temperature.value
    else:
        temperature_value = None
    if ph is not None:
        if isinstance(ph, bool) or not isinstance(ph, int | Fraction):
            raise ChemError("measurement pH must be an exact integer or fraction")
        ph_value = Fraction(ph)
    else:
        ph_value = None
    if sample is not None and (not isinstance(sample, str) or not sample.strip()):
        raise ChemError("measurement sample label must be nonempty text")
    if organism is not None and (not isinstance(organism, str) or not organism.strip()):
        raise ChemError("measurement organism must be nonempty text")
    result = Quantity(Fraction(number), _NONE, error, measured=frozenset({registered})) * scale
    if any(field is not None for field in (temperature_value, ph_value, sample, organism)):
        result._contexts = frozenset(
            {MeasurementContext(temperature_value, ph_value, sample, organism)}
        )
    return result
