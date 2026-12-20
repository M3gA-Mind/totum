"""The seven SI base units, the units built from them, and the dimension of a product.

A dimension is the power of each base unit, in the order of `_BASE`. This module holds what
does not need a `Quantity`: the table of named units and prefixes, the named kinds that share
a dimension (such as frequency and activity), and cached products of dimensions.
"""

from fractions import Fraction

from totum.errors import ChemError


_BASE = ("kg", "m", "s", "A", "K", "mol", "cd")
Dimension = tuple[int, ...]
_NONE: Dimension = (0,) * len(_BASE)


# Each unit as its size in base units, followed by the base units themselves.
_DEFINITIONS = {
    "g": ("1/1000", "kg"),
    "m": ("1", "m"),
    "s": ("1", "s"),
    "A": ("1", "A"),
    "K": ("1", "K"),
    "mol": ("1", "mol"),
    "cd": ("1", "cd"),
    "rad": ("1", ""),
    "sr": ("1", ""),
    "Hz": ("1", "s^-1"),
    "N": ("1", "kg m s^-2"),
    "Pa": ("1", "kg m^-1 s^-2"),
    "J": ("1", "kg m^2 s^-2"),
    "W": ("1", "kg m^2 s^-3"),
    "C": ("1", "A s"),
    "V": ("1", "kg m^2 s^-3 A^-1"),
    "L": ("1/1000", "m^3"),
    "M": ("1000", "mol m^-3"),
    "Å": ("1e-10", "m"),
    "bar": ("100000", "kg m^-1 s^-2"),
    "atm": ("101325", "kg m^-1 s^-2"),
    "cal": ("4.184", "kg m^2 s^-2"),
    "eV": ("1.602176634e-19", "kg m^2 s^-2"),
    "T": ("1", "kg s^-2 A^-1"),
    "Wb": ("1", "kg m^2 s^-2 A^-1"),
    "F": ("1", "kg^-1 m^-2 s^4 A^2"),
    "H": ("1", "kg m^2 s^-2 A^-2"),
    "S": ("1", "kg^-1 m^-2 s^3 A^2"),
    "lm": ("1", "cd"),
    "lx": ("1", "cd m^-2"),
    "Gy": ("1", "m^2 s^-2"),
    "Sv": ("1", "m^2 s^-2"),
    "kat": ("1", "mol s^-1"),
    "ohm": ("1", "kg m^2 s^-3 A^-2"),
    "Bq": ("1", "s^-1"),
    "min": ("60", "s"),
    "h": ("3600", "s"),
    "day": ("86400", "s"),
    "yr": ("31557600", "s"),
    "au": ("149597870700", "m"),
    "ly": ("9460730472580800", "m"),
}
_PREFIXES = {
    "Q": "1e30",
    "R": "1e27",
    "Y": "1e24",
    "Z": "1e21",
    "E": "1e18",
    "P": "1e15",
    "T": "1e12",
    "G": "1e9",
    "M": "1e6",
    "k": "1e3",
    "d": "1e-1",
    "c": "1e-2",
    "m": "1e-3",
    "u": "1e-6",
    "µ": "1e-6",
    "n": "1e-9",
    "p": "1e-12",
    "f": "1e-15",
    "a": "1e-18",
    "z": "1e-21",
    "y": "1e-24",
    "r": "1e-27",
    "q": "1e-30",
}
_UNPREFIXED = {"min", "h", "day", "yr", "au", "ly", "atm"}


def _base_dimension(text: str) -> Dimension:
    powers = dict.fromkeys(_BASE, 0)
    for part in text.split():
        unit, _, power = part.partition("^")
        powers[unit] = int(power or 1)
    return tuple(powers.values())


_UNITS = {
    name: (Fraction(size), _base_dimension(base)) for name, (size, base) in _DEFINITIONS.items()
}
_KIND_DIMENSIONS = {
    "frequency": _base_dimension("s^-1"),
    "activity": _base_dimension("s^-1"),
    "energy": _base_dimension("kg m^2 s^-2"),
    "torque": _base_dimension("kg m^2 s^-2"),
}
_UNIT_KINDS = {
    "Hz": "frequency",
    "Bq": "activity",
    "J": "energy",
    "cal": "energy",
    "eV": "energy",
}
_KIND_UNITS = {"frequency": "Hz", "activity": "Bq", "energy": "J", "torque": "N m"}


def _checked_kind(kind: str | None, dimension: Dimension) -> str | None:
    """Check that a named physical kind has the dimension assigned to it."""
    if kind is None:
        return None
    if not isinstance(kind, str) or kind not in _KIND_DIMENSIONS:
        raise ChemError(f"unknown quantity kind {kind!r}; use one of {', '.join(_KIND_DIMENSIONS)}")
    if _KIND_DIMENSIONS[kind] != dimension:
        raise ChemError(f"quantity kind {kind} does not have units {_unit_name(dimension)}")
    return kind


def _kinds_for(dimension: Dimension) -> tuple[str, ...]:
    """The named kinds that share a dimension."""
    return tuple(kind for kind, found in _KIND_DIMENSIONS.items() if found == dimension)


_KNOWN = 10_000
"""How many products and inverses of dimensions to remember. Few are ever needed."""
_PRODUCTS: dict[tuple[Dimension, Dimension], Dimension] = {}
_INVERSES: dict[Dimension, Dimension] = {}


def _product(a: Dimension, b: Dimension) -> Dimension:
    """The dimension of a product. Most factors are plain numbers, so those come first."""
    if b is _NONE or b == _NONE:
        return a
    if a is _NONE or a == _NONE:
        return b
    # Adding the powers one by one takes far longer than looking up the few products there are.
    found = _PRODUCTS.get((a, b))
    if found is None:
        found = tuple(x + y for x, y in zip(a, b, strict=True))
        if len(_PRODUCTS) < _KNOWN:
            _PRODUCTS[a, b] = found
    return found


def _inverted(a: Dimension) -> Dimension:
    """The dimension of one over a quantity of dimension `a`."""
    found = _INVERSES.get(a)
    if found is None:
        found = tuple(-d for d in a)
        if len(_INVERSES) < _KNOWN:
            _INVERSES[a] = found
    return found


def _unit_name(dimension: Dimension) -> str:
    parts = zip(_BASE, dimension, strict=True)
    names = [unit if power == 1 else f"{unit}^{power}" for unit, power in parts if power]
    return " ".join(names) or "a plain number"
