"""Quantities with units, and a bound on the error of any that are not exact.

A quantity is held in SI base units. Adding or comparing quantities of different kinds
raises `ChemError`, so a law applied to the wrong inputs fails instead of misleading.

Most quantities are exact. A measured number, a root, or a wave is not, so it carries an
`error`: the true value is never further than that from `value`. Arithmetic widens the
error to keep this true. A comparison that the error leaves open raises `ChemError`.
"""

import re
from collections.abc import Callable, Iterator, Mapping
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from fractions import Fraction
from itertools import count
from typing import overload

from totum.checking.evidence import note
from totum.errors import ChemError
from totum.numbers import balls
from totum.numbers.balls import Ball, Point
from totum.numbers.exact_limits import check_power_size, checked_exact

_BASE = ("kg", "m", "s", "A", "K", "mol", "cd")
Dimension = tuple[int, ...]
DataIdentity = tuple[str, str, int, str]
_NONE: Dimension = (0,) * len(_BASE)
_ZERO = Fraction(0)
_NOISE_IDS = count()
Affine = tuple[Fraction, dict[int, Fraction]]
_PI_NOISE_IDS: dict[int, int] = {}


@dataclass(frozen=True, order=True)
class Source:
    """A named edition of a published source for measured values."""

    key: str
    title: str
    edition: str = ""
    year: int | None = None
    doi: str = ""
    url: str = ""

    def __str__(self) -> str:
        """A short citation for printed claim evidence."""
        details = [self.edition, str(self.year) if self.year is not None else ""]
        return " ".join(part for part in (self.title, *details) if part)


@dataclass(frozen=True)
class MeasurementContext:
    """Exact conditions, sample label, and organism recorded with one measurement."""

    temperature: Fraction | None = None
    ph: Fraction | None = None
    sample: str | None = None
    organism: str | None = None

    def __str__(self) -> str:
        """Print only the context fields that were supplied."""
        fields = []
        if self.temperature is not None:
            fields.append(f"temperature {self.temperature} K")
        if self.ph is not None:
            fields.append(f"pH {self.ph}")
        if self.sample is not None:
            fields.append(f"sample {self.sample}")
        if self.organism is not None:
            fields.append(f"organism {self.organism}")
        return ", ".join(fields)


_CODATA_2022 = Source(
    "nist-codata-2022",
    "CODATA recommended values",
    year=2022,
    url="https://physics.nist.gov/cuu/Constants",
)
_BUILTIN_SOURCES = {_CODATA_2022.key: _CODATA_2022}
_PYTHON_SOURCES: dict[str, Source] = {}
_SOURCE_SCOPE: ContextVar[dict[str, Source] | None] = ContextVar("source_scope", default=None)


@contextmanager
def _source_scope(registry: dict[str, Source]) -> Iterator[None]:
    """Keep a program's declarations distinct from those of unrelated checks."""
    token = _SOURCE_SCOPE.set(registry)
    try:
        yield
    finally:
        _SOURCE_SCOPE.reset(token)


def _registry() -> dict[str, Source]:
    scoped = _SOURCE_SCOPE.get()
    return _PYTHON_SOURCES if scoped is None else scoped


def _registered_source(key: str) -> Source | None:
    return _BUILTIN_SOURCES.get(key) or _registry().get(key)


def _import_sources(sources: Mapping[str, Source]) -> None:
    """Merge a dependency's declarations only if all keys agree."""
    for key, found in sources.items():
        previous = _registered_source(key)
        if previous is not None and previous != found:
            raise ChemError(f"source key '{key}' already names {previous.title} {previous.edition}")
    _registry().update(sources)


def source(
    key: str,
    title: str | None = None,
    *,
    edition: str = "",
    year: int | None = None,
    doi: str = "",
    url: str = "",
) -> Source:
    """Register a bibliographic source with a title, or retrieve one by its stable key."""
    if title is None:
        if edition or year is not None or doi or url:
            raise ChemError("give a title when registering a source")
        found = _registered_source(key)
        if found is None:
            raise ChemError(f"unknown source key {key!r}; register it with source(...)")
        return found
    if not key.strip() or not title.strip():
        raise ChemError("a source needs a nonempty key and title")
    if year is not None and (type(year) is not int or year < 1):
        raise ChemError("a source year is a positive whole number")
    if doi and url:
        raise ChemError("give a source DOI or URL, not both")
    found = Source(key, title, edition, year, doi, url)
    _import_sources({key: found})
    return found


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
_FACTOR = re.compile(r"([A-Za-zµÅ]+)(?:\^(-?\d+))?", re.ASCII)
_QUANTITY = re.compile(r"\s*([+-]?\d+(?:\.\d+)?(?:e[+-]?\d+)?)\s*(.*?)\s*", re.ASCII)
_MEASURED = re.compile(r"\s*([+-]?\d+(?:\.(\d+))?)\((\d+)\)(?:e([+-]?\d+))?\s*(.*?)\s*", re.ASCII)

_COVERAGE = 3
"""How many standard uncertainties the bound on a measured value spans."""

_WIDEST = Fraction(1, 10)
"""The errors of two numbers that agree, as a share of the larger one, unless told otherwise."""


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


_coprime: Callable[[int, int], Fraction] = Fraction._from_coprime_ints  # type: ignore[attr-defined]
"""`Fraction(top, bottom)` for a top and a bottom above zero with no common divisor.

It skips looking for one, which is most of what making a fraction costs. Python's own arithmetic
on fractions makes them this way, since Python 3.12. The stubs that mypy reads leave this private
method out, which is all the ignore above is for. Were it ever renamed, importing Totum would fail
at once, and with it every test.
"""


def _fraction(number: int, exponent: int) -> Fraction:
    """`number * 2**exponent` as a fraction, in lowest terms."""
    if exponent >= 0:
        return _coprime(number << exponent, 1)
    if not number:
        return _coprime(0, 1)
    # The bottom is a power of two, so all they share is the power of two that divides the top.
    common = min((number & -number).bit_length() - 1, -exponent)
    return _coprime(number >> common, 1 << (-exponent - common))


def _next_noise() -> int:
    """Give each independent bounded cause a distinct symbol."""
    return next(_NOISE_IDS)


def _shared_noise(key: int) -> int:
    """Reuse one noise symbol for a stable, parameterized bounded constant."""
    if key not in _PI_NOISE_IDS:
        _PI_NOISE_IDS[key] = -_next_noise() - 1
    return _PI_NOISE_IDS[key]


def _shared_ball_affine(ball: Ball, key: int) -> Affine:
    """Read a ball using the same bounded cause for the same stable key."""
    center, radius, exponent = ball
    return _fraction(center, exponent), {_shared_noise(key): _fraction(radius, exponent)}


def _fresh_affine(center: Fraction, radius: Fraction, *, persistent: bool = False) -> Affine:
    """Make one independent bounded cause around a center."""
    if not radius:
        return center, {}
    symbol = _next_noise()
    # Negative IDs carry correlation across results. Nonnegative IDs are local remainder terms.
    return center, {(-symbol - 1 if persistent else symbol): radius}


def _has_persistent_cause(terms: dict[int, Fraction]) -> bool:
    """Whether an affine form carries an input cause whose sharing we preserve."""
    return any(symbol < 0 for symbol in terms)


def _compact_remainders(terms: dict[int, Fraction]) -> dict[int, Fraction]:
    """Keep each input cause, and enclose all local rounding/nonlinear remainders together."""
    kept = {
        symbol: coefficient for symbol, coefficient in terms.items() if symbol < 0 and coefficient
    }
    remainder = {
        symbol: coefficient for symbol, coefficient in terms.items() if symbol >= 0 and coefficient
    }
    radius = _affine_radius(remainder)
    if radius:
        kept[_next_noise()] = radius
    return kept


def _affine_radius(terms: dict[int, Fraction]) -> Fraction:
    """The worst-case reach of all independent noise symbols."""
    return sum((abs(coefficient) for coefficient in terms.values()), Fraction(0))


def _bounded_causes(terms: dict[int, Fraction]) -> dict[int, Fraction]:
    """Keep growing coefficients within working precision and bound their rounding."""
    clean = _compact_remainders(terms)
    if any(
        max(abs(coefficient.numerator).bit_length(), coefficient.denominator.bit_length())
        > 2 * balls.precision()
        for coefficient in clean.values()
    ):
        rounding: dict[int, Fraction] = {}
        for symbol, coefficient in clean.items():
            approximation = balls.around(coefficient.numerator, coefficient.denominator, 0, 1)
            clean[symbol] = _fraction(approximation[0], approximation[2])
            if approximation[1]:
                rounding[symbol] = _fraction(approximation[1], approximation[2])
        rounding_radius = _affine_radius(rounding)
        if rounding_radius:
            clean[_next_noise()] = rounding_radius
    return clean


def _affine_result(
    center: Fraction,
    terms: dict[int, Fraction],
    dimension: Dimension,
    kind: str | None,
    *inputs: Quantity,
) -> Quantity:
    """Build an outward-rounded quantity from a shared-symbol affine enclosure."""
    clean = _bounded_causes(terms)
    result = Quantity(center, dimension, _affine_radius(clean), kind=kind)
    # Keep centers at the precision that Quantity can represent. Without this rounding step,
    # repeated bounded products build enormous exact fractions even though each result is rounded
    # to a finite dyadic ball anyway. The fresh term covers that rounding displacement.
    rounded_center = result.value
    displacement = center - rounded_center
    if displacement:
        clean[_next_noise()] = displacement
    result._affine = (rounded_center, clean)
    return _provenance(result, *inputs)


def _tracked_ball_result(
    ball: Ball,
    center: Fraction,
    terms: dict[int, Fraction],
    dimension: Dimension,
    kind: str | None,
    *inputs: Quantity,
) -> Quantity:
    """Use a dyadic enclosure for a linear step while retaining shared input causes."""
    sources = frozenset(source for one in inputs for source in one._sources)
    measured = sources or any(one._measured for one in inputs)
    result = _from_ball(ball, dimension, measured, kind)
    clean = {symbol: coefficient for symbol, coefficient in terms.items() if coefficient}
    rounded_center = result.value
    displacement = center - rounded_center
    if displacement:
        clean[_next_noise()] = displacement
    result._affine = (rounded_center, _bounded_causes(clean))
    return _provenance(result, *inputs)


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


def _product_kind(a: Quantity, b: Quantity) -> str | None:
    """Keep a named kind only when the other factor is dimensionless."""
    if not any(a.dimension):
        return b.kind
    if not any(b.dimension):
        return a.kind
    return None


def _inverted(a: Dimension) -> Dimension:
    """The dimension of one over a quantity of dimension `a`."""
    found = _INVERSES.get(a)
    if found is None:
        found = tuple(-d for d in a)
        if len(_INVERSES) < _KNOWN:
            _INVERSES[a] = found
    return found


class OwnArithmetic:
    """A number of another kind, which knows by itself how to combine with a quantity.

    So a quantity leaves such arithmetic and comparisons to it.
    """

    __slots__ = ()

    def as_quantity(self) -> Quantity | None:
        """The same number as a quantity, with a bound on its error, or `None` if it is not one."""
        raise NotImplementedError

    def agrees(self, other: object) -> bool | None:
        """Whether two exact numbers are equal, or `None` if only their bounds can be compared."""
        raise NotImplementedError

    def square_root(self) -> OwnArithmetic | None:
        """The root as a number of the same kind, or `None` if that of `as_quantity` will do."""
        return None

    def exponential(self) -> OwnArithmetic | None:
        """e to this power as a number of the same kind, or `None` if `as_quantity` will do."""
        return None

    def logarithm(self) -> OwnArithmetic | None:
        """The natural log as a number of the same kind, or `None` if `as_quantity` will do."""
        return None


class Quantity:
    """A number of SI base units. `dimension` holds the power of each base unit.

    The true value lies within `error` of `value`. An exact quantity has no error, and is
    held as a fraction. Any other is held as a ball, which is much faster to work with.
    """

    __slots__ = (
        "_affine",
        "_ball",
        "_contexts",
        "_data",
        "_dimension",
        "_exact",
        "_fit_data",
        "_kind",
        "_measured",
        "_sources",
    )
    _ball: Ball | None
    _affine: Affine | None
    _data: frozenset[DataIdentity]
    _dimension: Dimension
    _exact: Fraction
    _fit_data: frozenset[DataIdentity]
    _kind: str | None
    _measured: bool
    _contexts: frozenset[MeasurementContext]
    _sources: frozenset[Source]

    def __init__(
        self,
        value: Fraction,
        dimension: Dimension = _NONE,
        error: Fraction = _ZERO,
        measured: bool | frozenset[Source] = False,
        *,
        kind: str | None = None,
    ) -> None:
        """Make a quantity from its value and the furthest the true value can be from it.

        `measured` says that the error is only as good as a measurement, and passes to every
        quantity worked out from this one.
        """
        # A fraction is by far the most common, so it alone skips the slower checks.
        if type(value) is not Fraction and (
            isinstance(value, bool) or not isinstance(value, (int, Fraction))
        ):
            # A complex amplitude here would let `.value` hand back a non-real number.
            raise ChemError(f"a quantity is a real number, so it cannot hold {value!r}")
        self._dimension = dimension
        self._kind = _checked_kind(kind, dimension)
        self._data = frozenset()
        self._fit_data = frozenset()
        self._measured = bool(measured)
        self._contexts = frozenset()
        self._sources = measured if isinstance(measured, frozenset) else frozenset()
        self._exact, self._ball = value, None
        if error is _ZERO:  # Most quantities are made exact, so they skip the checks below.
            self._affine = (Fraction(checked_exact(value)), {})
            return
        if error < 0:
            raise ChemError(f"an error cannot be negative, but this one is {error}")
        if error:
            self._ball = balls.around(
                value.numerator, value.denominator, error.numerator, error.denominator
            )
        else:
            checked_exact(value)
        self._affine = _fresh_affine(Fraction(value), error, persistent=True)

    @classmethod
    def bounded(
        cls, value: Fraction, dimension: Dimension, error: Fraction, *, kind: str | None = None
    ) -> Quantity:
        """Build a quantity, rounding it if it is inexact and counting that as error."""
        return cls(value, dimension, error, kind=kind)

    @classmethod
    def from_ball(
        cls,
        ball: Ball,
        dimension: Dimension = _NONE,
        measured: bool | frozenset[Source] = False,
        *,
        kind: str | None = None,
    ) -> Quantity:
        """Build an inexact quantity from a ball that holds its true value."""
        result = cls.__new__(cls)
        result._dimension, result._exact, result._ball = dimension, _ZERO, ball
        result._kind = _checked_kind(kind, dimension)
        result._affine = _fresh_affine(
            _fraction(ball[0], ball[2]), _fraction(ball[1], ball[2]), persistent=True
        )
        result._data = frozenset()
        result._fit_data = frozenset()
        result._measured = bool(measured)
        result._contexts = frozenset()
        result._sources = measured if isinstance(measured, frozenset) else frozenset()
        return result

    @property
    def ball(self) -> Ball | None:
        """The ball that holds an inexact quantity, or `None` if it is exact."""
        return self._ball

    @property
    def _affine_form(self) -> Affine:
        """The center and shared bounded causes for this quantity."""
        if self._affine is None:
            assert self._ball is not None
            self._affine = _fresh_affine(
                _fraction(self._ball[0], self._ball[2]),
                _fraction(self._ball[1], self._ball[2]),
            )
        return self._affine

    @property
    def _retains_shared_causes(self) -> bool:
        """Whether affine metadata already exists for a cause shared with another value."""
        return self._affine is not None and _has_persistent_cause(self._affine[1])

    @property
    def measured(self) -> bool:
        """Whether a measured number went into this quantity."""
        return self._measured

    @property
    def sources(self) -> frozenset[Source]:
        """Every registered source that contributed to this quantity."""
        return self._sources

    @property
    def contexts(self) -> frozenset[MeasurementContext]:
        """Exact conditions, sample labels, and organisms from contributing measurements."""
        return self._contexts

    @property
    def dimension(self) -> Dimension:
        """The power of each SI base unit."""
        return self._dimension

    @property
    def kind(self) -> str | None:
        """The named physical kind, or `None` for a dimension-only quantity."""
        return self._kind

    @property
    def value(self) -> Fraction:
        """The middle of the bounds, in SI base units."""
        if self._sources:
            note(sources=self._sources)  # A plain fraction cannot remember where it came from.
        if self._contexts:
            note(contexts=self._contexts)
        return self._exact if self._ball is None else _fraction(self._ball[0], self._ball[2])

    @property
    def error(self) -> Fraction:
        """The furthest the true value can be from `value`, in SI base units."""
        if self._sources:
            note(sources=self._sources)
        if self._contexts:
            note(contexts=self._contexts)
        return _ZERO if self._ball is None else _fraction(self._ball[1], self._ball[2])

    @property
    def least(self) -> Fraction:
        """The lowest the true value can be, in SI base units."""
        return self.value - self.error

    @property
    def most(self) -> Fraction:
        """The highest the true value can be, in SI base units."""
        return self.value + self.error

    # A quantity is also an amplitude whose imaginary part is zero. So what is worked out from
    # amplitudes can be asked the same questions, whether or not it came out real.

    @property
    def re(self) -> Quantity:
        """The real part, which is all of it."""
        return self

    @property
    def im(self) -> Quantity:
        """The imaginary part, which is zero."""
        return self * 0

    @property
    def conjugate(self) -> Quantity:
        """The same number, as it has no phase to reverse."""
        return self

    @property
    def probability(self) -> Quantity:
        """The square: the chance of the outcome that this amplitude is for (Born rule)."""
        return self**2

    def __repr__(self) -> str:
        base = f"Quantity({self.value!r}, {self._dimension!r}, {self.error!r}"
        return f"{base})" if self._kind is None else f"{base}, kind={self._kind!r})"

    def as_kind(self, kind: str | None) -> Quantity:
        """Explicitly interpret this dimension as `kind`, or as dimension-only when `None`."""
        checked = _checked_kind(kind, self._dimension)
        result = Quantity.__new__(Quantity)
        result._ball, result._dimension, result._exact = self._ball, self._dimension, self._exact
        if self._affine is None and not self._retains_shared_causes:
            result._affine = None
        else:
            affine = self._affine_form
            result._affine = (affine[0], affine[1].copy())
        result._kind, result._measured, result._sources = checked, self._measured, self._sources
        result._data, result._fit_data = self._data, self._fit_data
        result._contexts = self._contexts
        return result

    def to(self, unit: str, *, kind: str | None = None) -> Fraction:
        """The exact number of `unit`, such as `energy.to("kJ/mol")`.

        For a unit expression with an ambiguous kind, give `kind` explicitly. A named kind that
        differs from this quantity requires calling `as_kind` first.
        """
        size = parse_unit(unit)
        if kind is not None:
            size = size.as_kind(kind)
        elif (
            size.dimension == self._dimension
            and size.kind is None
            and self._kind is not None
            and len(_kinds_for(self._dimension)) > 1
        ):
            raise ChemError(
                f"cannot express {self} in ambiguous unit '{unit}'; "
                f"give kind='{self._kind}' or another matching kind"
            )
        size = self._matching(size, f"express in '{unit}'")
        if self.error:
            raise ChemError(
                f"{self} is not exact, so it is not one number of '{unit}'; "
                f'print it with .show("{unit}"), or divide it by quantity("1 {unit}")'
            )
        if size.error:
            raise ChemError(
                f"'{unit}' has an uncertain conversion; "
                f'print it with .show("{unit}"), or divide by quantity("1 {unit}")'
            )
        return checked_exact(self.value / size.value)

    def show(self, unit: str, *, kind: str | None = None) -> str:
        """Print this quantity in `unit`, with its error if it has one."""
        size = parse_unit(unit)
        if kind is not None:
            size = size.as_kind(kind)
        elif (
            size.dimension == self._dimension
            and size.kind is None
            and self._kind is not None
            and len(_kinds_for(self._dimension)) > 1
        ):
            raise ChemError(
                f"cannot express {self} in ambiguous unit '{unit}'; "
                f"give kind='{self._kind}' or another matching kind"
            )
        size = self._matching(size, f"express in '{unit}'")
        if size.error:
            scaled = self / size
            return f"{_number(scaled.value, scaled.error)} {unit}".rstrip()
        return f"{_number(self.value / size.value, self.error / size.value)} {unit}".rstrip()

    def _matching(self, other: object, action: str) -> Quantity:
        """Read `other` as a quantity of the same kind as this one."""
        value = as_quantity(other)
        if value is None:
            raise ChemError(f"cannot {action}: {other!r} is not an exact number or quantity")
        if value._dimension != self._dimension:
            kinds = f"{_unit_name(self.dimension)} and {_unit_name(value.dimension)}"
            raise ChemError(f"cannot {action}: the units are {kinds}")
        if self._kind is not None and value._kind is not None and value._kind != self._kind:
            left, right = self._kind, value._kind
            raise ChemError(
                f"cannot {action}: the quantity kinds are {left} and {right}; "
                "use as_kind(...) for an explicit conversion"
            )
        return value

    def __add__(self, other: object) -> Quantity:
        if type(other) is Quantity and (
            other._dimension is self._dimension or other._dimension == self._dimension
        ):
            return self._plus(self._matching(other, "add"))
        if _has_own_sum(other):
            return NotImplemented
        return self._plus(self._matching(other, "add"))

    def _plus(self, value: Quantity) -> Quantity:
        """This plus a quantity of the same kind."""
        other = value
        kind = self._kind or value._kind
        if self._ball is None and value._ball is None:
            result = _exactly(self._exact + value._exact, self._dimension, False, kind)
            return _provenance(result, self, other)
        if not self._retains_shared_causes and not value._retains_shared_causes:
            sources = self._sources | value._sources
            if self._ball is not None and value._ball is not None:
                ball = balls.add(self._ball, value._ball)
            elif self._ball is not None:
                ball = balls.add_fraction(
                    self._ball, value._exact.numerator, value._exact.denominator
                )
            elif value._ball is not None:
                ball = balls.add_fraction(
                    value._ball, self._exact.numerator, self._exact.denominator
                )
            else:
                raise AssertionError("exact sums take the exact path")
            return _provenance(
                _from_ball(
                    ball, self._dimension, sources or self._measured or value._measured, kind
                ),
                self,
                other,
            )
        affine_self, affine_value = self._affine_form, value._affine_form
        center = affine_self[0] + affine_value[0]
        terms = affine_self[1].copy()
        for symbol, coefficient in affine_value[1].items():
            terms[symbol] = terms.get(symbol, Fraction(0)) + coefficient
        if self._ball is not None and value._ball is None:
            return _tracked_ball_result(
                balls.add_fraction(self._ball, value._exact.numerator, value._exact.denominator),
                center,
                terms,
                self._dimension,
                kind,
                self,
                other,
            )
        if self._ball is None and value._ball is not None:
            return _tracked_ball_result(
                balls.add_fraction(value._ball, self._exact.numerator, self._exact.denominator),
                center,
                terms,
                self._dimension,
                kind,
                self,
                other,
            )
        overlap = affine_self[1].keys() & affine_value[1].keys()
        if not any(affine_self[1][symbol] * affine_value[1][symbol] < 0 for symbol in overlap):
            assert self._ball is not None and value._ball is not None
            return _tracked_ball_result(
                balls.add(self._ball, value._ball),
                center,
                terms,
                self._dimension,
                kind,
                self,
                other,
            )
        return _affine_result(center, terms, self._dimension, kind, self, other)

    def __radd__(self, other: object) -> Quantity:
        # `sum` starts from a plain 0, which adds nothing to any kind of quantity.
        return self if isinstance(other, int) and other == 0 else self + other

    def __sub__(self, other: object) -> Quantity:
        if type(other) is Quantity and (
            other._dimension is self._dimension or other._dimension == self._dimension
        ):
            value = self._matching(other, "subtract")
        elif _has_own_sum(other):
            return NotImplemented
        else:
            value = self._matching(other, "subtract")
        if self is value:
            result = _exactly(_ZERO, self._dimension, False, self._kind)
            return _provenance(result, self, value)
        if self._ball is None and value._ball is None:
            # The same number as adding the negative, which is how any other difference is found.
            measured = self._sources | value._sources
            result = _exactly(
                self._exact - value._exact, self._dimension, measured, self._kind or value._kind
            )
            return _provenance(result, self, value)
        return self._plus(-value)

    def __rsub__(self, other: object) -> Quantity:
        return -self + other

    def __neg__(self) -> Quantity:
        ball = self._ball
        if ball is None:
            return _provenance(
                _exactly(-self._exact, self._dimension, self._sources, self._kind), self
            )
        if not self._retains_shared_causes:
            return _provenance(
                _from_ball(
                    (-ball[0], ball[1], ball[2]), self._dimension, self._sources, self._kind
                ),
                self,
            )
        return _affine_result(
            -self._affine_form[0],
            {symbol: -coefficient for symbol, coefficient in self._affine_form[1].items()},
            self._dimension,
            self._kind,
            self,
        )

    def __abs__(self) -> Quantity:
        negative = (self._exact.numerator if self._ball is None else self._ball[0]) < 0
        return -self if negative else self

    def __mul__(self, other: object) -> Quantity:
        if type(other) is Quantity:
            value = other
        elif type(other) is Fraction:
            value = _exactly(other, _NONE, False)  # What `as_quantity` makes of it.
        else:
            found = _operand(other)
            if found is None:
                return NotImplemented
            value = found
        original = value
        dimension = _product(self._dimension, value._dimension)
        kind = _product_kind(self, value)
        if self._ball is None and value._ball is None:
            result = _exactly(self._exact * value._exact, dimension, False, kind)
            return _provenance(result, self, original)
        if not self._retains_shared_causes and not value._retains_shared_causes:
            sources = self._sources | value._sources
            if self._ball is not None and value._ball is not None:
                ball = balls.multiply(self._ball, value._ball)
                result = _from_ball(
                    ball, dimension, sources or self._measured or value._measured, kind
                )
            else:
                bounded = self if self._ball is not None else value
                exact = value._exact if self._ball is not None else self._exact
                if not exact:
                    result = _exactly(_ZERO, dimension, False, kind)
                else:
                    assert bounded._ball is not None
                    ball = balls.scale(bounded._ball, exact.numerator, exact.denominator)
                    result = _from_ball(
                        ball, dimension, sources or self._measured or value._measured, kind
                    )
            return _provenance(result, self, original)
        center_a, terms_a = self._affine_form
        center_b, terms_b = value._affine_form
        if self._ball is not None and value._ball is None:
            factor = value._exact
            if not factor:
                return _provenance(_exactly(_ZERO, dimension, False, kind), self, original)
            return _tracked_ball_result(
                balls.scale(self._ball, factor.numerator, factor.denominator),
                center_a * factor,
                {symbol: coefficient * factor for symbol, coefficient in terms_a.items()},
                dimension,
                kind,
                self,
                original,
            )
        if self._ball is None and value._ball is not None:
            factor = self._exact
            if not factor:
                return _provenance(_exactly(_ZERO, dimension, False, kind), self, original)
            return _tracked_ball_result(
                balls.scale(value._ball, factor.numerator, factor.denominator),
                center_b * factor,
                {symbol: coefficient * factor for symbol, coefficient in terms_b.items()},
                dimension,
                kind,
                self,
                original,
            )
        if not terms_a.keys() & terms_b.keys():
            assert self._ball is not None and value._ball is not None
            terms = {symbol: center_b * coefficient for symbol, coefficient in terms_a.items()}
            for symbol, coefficient in terms_b.items():
                terms[symbol] = terms.get(symbol, Fraction(0)) + center_a * coefficient
            remainder = _affine_radius(terms_a) * _affine_radius(terms_b)
            if remainder:
                terms[_next_noise()] = remainder
            return _tracked_ball_result(
                balls.multiply(self._ball, value._ball),
                center_a * center_b,
                terms,
                dimension,
                kind,
                self,
                original,
            )
        terms = {symbol: center_b * coefficient for symbol, coefficient in terms_a.items()}
        for symbol, coefficient in terms_b.items():
            terms[symbol] = terms.get(symbol, Fraction(0)) + center_a * coefficient
        remainder = _affine_radius(terms_a) * _affine_radius(terms_b)
        if remainder:
            terms[_next_noise()] = remainder
        return _affine_result(center_a * center_b, terms, dimension, kind, self, original)

    __rmul__ = __mul__

    def __pow__(self, power: object) -> Quantity:
        if isinstance(power, bool):
            raise ChemError(f"a power is a whole number or a quantity, not {power}")
        if isinstance(power, int):
            return self._to_whole(power)
        exponent = None if isinstance(power, OwnArithmetic) else as_quantity(power)
        return NotImplemented if exponent is None else exponent._as_power_of(self)

    def __rpow__(self, base: object) -> Quantity:
        value = None if isinstance(base, OwnArithmetic) else as_quantity(base)
        return NotImplemented if value is None else self._as_power_of(value)

    def _as_power_of(self, base: Quantity) -> Quantity:
        """`base` to this power, which has to come to a whole number and have no unit.

        No other power of a number is exact, and this does not make digits of one: `sqrt`, and
        `exp` of a `log`, do that, each with a bound on its error.
        """
        if any(self._dimension):
            raise ChemError(
                f"cannot raise {base} to the power {self}: "
                "the unit of a power is not 1, so divide by a unit"
            )
        if self._ball is None and self._exact.denominator == 1:
            found = base._to_whole(int(self._exact))
            return _provenance(found, base, self)
        power = self if self._ball is not None else self._exact
        raise ChemError(
            f"{base} to the power {power} is not exact; use sqrt(x), or exp(y * log(x)) for x ** y"
        )

    def _to_whole(self, power: int) -> Quantity:
        if power < 0:
            return self._inverse()._to_whole(-power)
        if power == 1:
            return _copy(self)
        dimension = tuple(d * power for d in self._dimension)
        kind = self._kind if power == 1 else None
        if self._ball is None or not power:
            check_power_size(self._exact, power)
            result = _exactly(self._exact**power, dimension, self._sources, kind)
        else:
            result = _from_ball(balls.power(self._ball, power), dimension, self._sources, kind)
        return _provenance(result, self)

    def _inverse(self) -> Quantity:
        dimension = _inverted(self._dimension)
        ball = self._ball
        if ball is None:
            exact = self._exact
            if not exact:
                raise ChemError("division by zero")
            if type(exact) is not Fraction:
                result = Quantity(1 / exact, dimension, measured=self._sources)
                return _provenance(result, self)
            # Turning a fraction over leaves it in lowest terms. Only the sign may need to move.
            top, bottom = exact.numerator, exact.denominator
            inverse = _coprime(bottom, top) if top > 0 else _coprime(-bottom, -top)
            return _provenance(_exactly(inverse, dimension, self._sources), self)
        if abs(ball[0]) <= ball[1]:
            raise ChemError(f"division by {self}, which could be zero")
        return _provenance(_from_ball(balls.inverse(ball), dimension, self._sources), self)

    def __truediv__(self, other: object) -> Quantity:
        value = other if type(other) is Quantity else _operand(other)
        return NotImplemented if value is None else self * value._inverse()

    def __rtruediv__(self, other: object) -> Quantity:
        value = as_quantity(other)
        return NotImplemented if value is None else value * self._inverse()

    def _end(self, side: int) -> Point:
        """The lowest the true value can be if `side` is -1, or the highest if it is 1."""
        if self._ball is None:
            return self._exact.numerator, self._exact.denominator, 0
        middle, radius, exponent = self._ball
        return middle + side * radius, 1, exponent

    def _gaps(self, other: Quantity) -> tuple[int, int]:
        """Signs that say how the highest of this compares to the lowest of `other`, and back.

        Every comparison comes through here, so this is where a claim learns what it rests on.
        """
        if self._fit_data & other._data or other._fit_data & self._data:
            raise ChemError("a fit cannot be tested on data it used")
        if self._sources or other._sources:
            note(sources=self._sources | other._sources)
        if self._contexts or other._contexts:
            note(contexts=self._contexts | other._contexts)
        return balls.order(self._end(1), other._end(-1)), balls.order(self._end(-1), other._end(1))

    def _undecided(self, other: Quantity) -> ChemError:
        return ChemError(
            f"cannot tell {self} from {other}: their bounds overlap; "
            "use agrees(a, b) to ask whether they are consistent"
        )

    def __eq__(self, other: object) -> bool:
        if isinstance(other, OwnArithmetic):
            return NotImplemented
        value = self._matching(other, "compare")
        most, least = self._gaps(value)
        if most < 0 or least > 0:
            return False
        if self._ball is None and value._ball is None:
            return True
        raise self._undecided(value)

    def __hash__(self) -> int:
        if self._ball is not None:
            return hash((self._ball, self._dimension))
        number = self._exact
        if self._dimension == _NONE:
            return hash(number)
        return hash((number, self._dimension))

    def __lt__(self, other: object) -> bool:
        if isinstance(other, OwnArithmetic):
            return NotImplemented
        value = self._matching(other, "compare")
        most, least = self._gaps(value)
        if most < 0:
            return True
        if least >= 0:
            return False
        raise self._undecided(value)

    def __le__(self, other: object) -> bool:
        if isinstance(other, OwnArithmetic):
            return NotImplemented
        value = self._matching(other, "compare")
        most, least = self._gaps(value)
        if most <= 0:
            return True
        if least > 0:
            return False
        raise self._undecided(value)

    def __gt__(self, other: object) -> bool:
        return not self <= other

    def __ge__(self, other: object) -> bool:
        return not self < other

    def __str__(self) -> str:
        number = _number(self.value, self.error)
        if self._kind is not None:
            return f"{number} {_KIND_UNITS[self._kind]}"
        return number if self.dimension == _NONE else f"{number} {_unit_name(self.dimension)}"


@dataclass(frozen=True)
class TemperaturePoint(OwnArithmetic):
    """An absolute temperature point, held as kelvins from absolute zero.

    Use `celsius` to make one. A temperature difference remains an ordinary `Quantity` in K.
    Points may be subtracted or shifted by a temperature difference, but two points cannot be
    added.
    """

    _kelvin: Quantity

    @property
    def kelvin(self) -> Quantity:
        """The absolute temperature, in K, with its bound and provenance."""
        return self._kelvin

    def as_quantity(self) -> Quantity | None:
        """An absolute point is not a quantity that may enter ordinary arithmetic."""
        return None

    def agrees(self, other: object) -> bool | None:
        """Only temperature points can be compared for agreement."""
        return None

    def __add__(self, other: object) -> TemperaturePoint:
        if isinstance(other, TemperaturePoint):
            raise ChemError("cannot add two temperature points; add a temperature difference")
        delta = as_quantity(other)
        if delta is None or delta.dimension != self._kelvin.dimension:
            raise ChemError("a temperature point can only be shifted by a difference in K")
        return TemperaturePoint(self._kelvin + delta)

    __radd__ = __add__

    @overload
    def __sub__(self, other: TemperaturePoint, /) -> Quantity: ...

    @overload
    def __sub__(self, other: Quantity | int | Fraction, /) -> TemperaturePoint: ...

    def __sub__(self, other: object) -> TemperaturePoint | Quantity:
        if isinstance(other, TemperaturePoint):
            return self._kelvin - other._kelvin
        delta = as_quantity(other)
        if delta is None or delta.dimension != self._kelvin.dimension:
            raise ChemError("a temperature point can only subtract a difference in K")
        return TemperaturePoint(self._kelvin - delta)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, TemperaturePoint):
            return False
        return self._kelvin == other._kelvin

    def __lt__(self, other: object) -> bool:
        if not isinstance(other, TemperaturePoint):
            raise ChemError("temperature points can only be ordered against temperature points")
        return self._kelvin < other._kelvin

    def __str__(self) -> str:
        return f"{self._kelvin.show('K')} absolute"


@dataclass(frozen=True)
class LogReading:
    """A bounded logarithmic reading such as pH or a power ratio in dB.

    The reading is not a dimensionless `Quantity`: logarithmic scales have a reference and
    cannot be combined as ordinary linear numbers.
    """

    scale: str
    level: Quantity

    def __post_init__(self) -> None:
        if self.scale not in {"pH", "dB"} or any(self.level.dimension):
            raise ChemError(
                "a logarithmic reading needs the pH or dB scale and a plain-number level"
            )

    def __str__(self) -> str:
        return f"{self.level.show('')} {self.scale}"


def celsius(value: object) -> TemperaturePoint:
    """Make an absolute temperature point from an exact or bounded number of degrees Celsius.

    `value` is the Celsius coordinate as a plain number or a dimensionless `Quantity`. Its
    bound and measured sources are retained when it is shifted to kelvins. A `Quantity` in K is
    a temperature difference, not an absolute point.
    """
    coordinate = as_quantity(value)
    if coordinate is None or coordinate.dimension != _NONE:
        raise ChemError("celsius needs a plain number of degrees, not a quantity with units")
    kelvin = coordinate * parse_unit("K") + quantity("273.15 K")
    return TemperaturePoint(kelvin)


def _log10(value: Quantity) -> Quantity:
    """Take a base-ten log with an enclosure from the bounded natural logarithm."""
    from totum.numbers.functions import log

    return log(value) / log(10)


def ph(concentration: Quantity) -> LogReading:
    """Make pH from a positive hydrogen concentration in mol/L with bounded logarithms."""
    reference = parse_unit("mol/L")
    if not isinstance(concentration, Quantity) or concentration.dimension != reference.dimension:
        raise ChemError("pH needs a concentration in mol/L")
    ratio = concentration / reference
    return LogReading("pH", -_log10(ratio))


def decibels(power_ratio: Quantity) -> LogReading:
    """Make a power-ratio level in dB; dB = 10 log10(ratio), with a bounded logarithm."""
    if not isinstance(power_ratio, Quantity) or power_ratio.dimension != _NONE:
        raise ChemError("dB needs a dimensionless power ratio")
    return LogReading("dB", 10 * _log10(power_ratio))


def _number(value: Fraction, error: Fraction) -> str:
    """Print a number to ten digits. A printed error also covers the digits left out."""
    text, shown = _digits(value, 10, up=False)
    if not error:
        return text
    error += abs(value - shown)
    return f"{text} ± {printed(error, 2, up=True)}"


def printed(value: Fraction, digits: int, *, up: bool = False) -> str:
    """Print a number to `digits` significant digits, like `f"{x:.{digits}g}"`, but exactly.

    A `float` runs out below about 1e-308 and above about 1e308, where it would print 0 or
    raise `OverflowError`, and it rounds before it prints. This works on the fraction itself, so
    it prints any size. It rounds to the nearest digit, and halves to the even one, or with
    `up` always away from zero, which is how a bound is printed so that it is never too small.
    """
    return _digits(value, digits, up=up)[0]


def _digits(value: Fraction, digits: int, *, up: bool) -> tuple[str, Fraction]:
    """The text of `printed`, and the exact number that the text stands for."""
    if not value:
        return "0", Fraction(0)
    sign = -1 if value < 0 else 1
    size = abs(value)
    # The exponent of the leading digit: 10**power <= size < 10**(power + 1).
    # It is guessed from the number of bits, as Python does not write very long numbers as text, and
    # 0.30103 is the logarithm of 2. Then it is corrected until it is right.
    power = (size.numerator.bit_length() - size.denominator.bit_length()) * 30103 // 100000
    while size < Fraction(10) ** power:
        power -= 1
    while size >= Fraction(10) ** (power + 1):
        power += 1
    scaled = size / Fraction(10) ** (power - digits + 1)
    whole = -(-scaled.numerator // scaled.denominator) if up else round(scaled)
    if whole == 10**digits:
        whole //= 10
        power += 1
    shown = sign * Fraction(whole) * Fraction(10) ** (power - digits + 1)
    kept = str(whole).rstrip("0")
    # The same layout as the `g` format: fixed from 1e-4 up to `digits` digits, else scientific.
    if -4 <= power < digits:
        if power < 0:
            body = "0." + "0" * (-power - 1) + kept
        elif len(kept) <= power + 1:
            body = kept + "0" * (power + 1 - len(kept))
        else:
            body = kept[: power + 1] + "." + kept[power + 1 :]
    else:
        body = kept[0] + ("." + kept[1:] if len(kept) > 1 else "")
        body += f"e{'-' if power < 0 else '+'}{abs(power):02d}"
    return ("-" if sign < 0 else "") + body, shown


def _provenance(result: Quantity, *inputs: Quantity) -> Quantity:
    """Keep the measurement mark and source set from each input."""
    result._measured = any(one._measured for one in inputs)
    result._sources = frozenset(source for one in inputs for source in one._sources)
    if any(one._contexts for one in inputs):
        result._contexts = frozenset(context for one in inputs for context in one._contexts)
    result._data = frozenset(identity for one in inputs for identity in one._data)
    result._fit_data = frozenset(identity for one in inputs for identity in one._fit_data)
    return result


def _with_data(value: Quantity, identity: DataIdentity) -> Quantity:
    """Mark a table cell with the exact data point it came from."""
    result = _copy(value)
    result._data |= {identity}
    return result


def _with_fit_data(value: Quantity, identities: frozenset[DataIdentity]) -> Quantity:
    """Mark a fitted result with the data used to choose its formula."""
    result = _copy(value)
    result._fit_data |= identities
    return result


def _copy(value: Quantity) -> Quantity:
    """Copy a quantity without losing its value or its provenance."""
    if value._ball is None:
        result = _exactly(value._exact, value._dimension, value._sources, value._kind)
    else:
        result = _from_ball(value._ball, value._dimension, value._sources, value._kind)
    if value._affine is None and not value._retains_shared_causes:
        result._affine = None
    else:
        affine = value._affine_form
        result._affine = (affine[0], affine[1].copy())
    result._measured = value._measured
    result._data = value._data
    result._fit_data = value._fit_data
    result._contexts = value._contexts
    return result


def _exactly(
    value: Fraction,
    dimension: Dimension,
    measured: bool | frozenset[Source],
    kind: str | None = None,
) -> Quantity:
    """`Quantity(value, dimension, measured=measured)`, for a value already known to be one.

    It must be an `int` or a `Fraction` and not a `bool`, as the sum, difference, product, or
    whole power of the values of exact quantities always is.
    """
    result = Quantity.__new__(Quantity)
    result._dimension = dimension
    result._kind = _checked_kind(kind, dimension)
    result._data = frozenset()
    result._fit_data = frozenset()
    result._measured = bool(measured)
    result._contexts = frozenset()
    result._sources = measured if isinstance(measured, frozenset) else frozenset()
    result._exact = checked_exact(value)
    result._ball = None
    result._affine = (Fraction(value), {})
    return result


def _from_ball(
    ball: Ball,
    dimension: Dimension,
    measured: bool | frozenset[Source],
    kind: str | None = None,
) -> Quantity:
    """`Quantity.from_ball(ball, dimension, measured)`, without looking up the class method."""
    result = Quantity.__new__(Quantity)
    result._dimension = dimension
    result._kind = _checked_kind(kind, dimension)
    result._data = frozenset()
    result._fit_data = frozenset()
    result._measured = bool(measured)
    result._contexts = frozenset()
    result._exact = _ZERO
    result._ball = ball
    result._affine = None
    result._sources = measured if isinstance(measured, frozenset) else frozenset()
    return result


def as_quantity(value: object) -> Quantity | None:
    """Read a whole number, fraction, or quantity as a quantity, or return `None`."""
    # Looking at the type alone is much faster, and settles nearly every case.
    if type(value) is Quantity:
        return value
    if type(value) is Fraction:
        return _exactly(value, _NONE, False)
    if type(value) is int:
        return _exactly(_coprime(value, 1), _NONE, False)
    if isinstance(value, Quantity):
        return value
    if isinstance(value, int | Fraction) and not isinstance(value, bool):
        return Quantity(Fraction(value))
    return value.as_quantity() if isinstance(value, OwnArithmetic) else None


def _operand(value: object) -> Quantity | None:
    """Read one side of a product, or return `None` if that side should do the work."""
    if type(value) is Quantity:
        return value
    return None if isinstance(value, OwnArithmetic) else as_quantity(value)


def _has_own_sum(value: object) -> bool:
    """Whether `value` is of a kind, such as an amplitude, that knows how to add a quantity."""
    kind = type(value)
    if kind is Quantity or kind is Fraction or kind is int:
        return False
    if isinstance(value, OwnArithmetic):
        return True
    known = as_quantity(value) is not None or isinstance(value, float | complex)
    return not known and hasattr(value, "__radd__")


def _unit_name(dimension: Dimension) -> str:
    parts = zip(_BASE, dimension, strict=True)
    names = [unit if power == 1 else f"{unit}^{power}" for unit, power in parts if power]
    return " ".join(names) or "a plain number"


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


_FEWEST, _MOST = 48, 3000
"""How many digits can be asked for. The bounds in `functions.py` were argued up to the most."""


def digits(n: int) -> balls.Keeping:
    """Keep `n` significant digits of every inexact number worked out in a `with` block.

    Otherwise 48 are kept. Rounding is always part of a bound, so more digits do not make a result
    more right. They make its bound tighter, if rounding is what widens it. Without `with` it does
    nothing:

        with digits(100):
            assert sqrt(2) ** 2 < 2 + 10**-80
    """
    if type(n) is not int or not _FEWEST <= n <= _MOST:
        raise ChemError(f"ask for a whole number of digits from {_FEWEST} to {_MOST}, not {n!r}")
    # One digit is worth 3.32193 bits, and this is never less.
    return balls.Keeping(n * 3322 // 1000 + 1)


def middle(x: int | Fraction | Quantity) -> Fraction | Quantity:
    """The middle of a number's bound, to 24 digits. This is where the error is left behind.

    Only for estimates that say they are. A short fraction stays as it is, and a quantity that
    rests on a measurement still says so.
    """
    number = x if type(x) is Quantity else as_quantity(x)
    if number is None:
        raise ChemError(f"{x!r} is not an exact number or quantity")
    value = number.value
    numerator, denominator = value.numerator, value.denominator
    above, below = numerator.bit_length(), denominator.bit_length()
    if above > 80 or below > 80:
        # In whole numbers, which takes far less work than rounding a fraction times a fraction.
        up = 80 - above + below
        top, bottom = numerator << max(up, 0), denominator << max(-up, 0)
        whole, rest = divmod(top, bottom)
        whole += 2 * rest > bottom or (2 * rest == bottom and whole % 2)
        value = _fraction(whole, -up)
    if not isinstance(x, Quantity):
        return value
    return _provenance(_exactly(value, number._dimension, False, number.kind), number)


def agrees(a: object, b: object, *, within: object = None) -> bool:
    """Whether two quantities could be equal, given their errors.

    This is weaker than equality: it says only that no difference was found. A large error
    would make that easy to pass, so the two errors together may be at most a tenth of the
    larger value, or else `agrees` raises `ChemError`. To allow more, or to set a limit when
    comparing with zero, give the most that the errors may add up to as `within`.
    """
    for one, other in ((a, b), (b, a)):
        if isinstance(one, OwnArithmetic):
            settled = one.agrees(other)
            if settled is not None:
                return settled
    left = as_quantity(a)
    if left is None:
        raise ChemError(f"cannot compare: {a!r} is not an exact number or quantity")
    right = left._matching(b, "compare")
    most, least = left._gaps(right)
    if most < 0 or least > 0:
        return False
    if left._ball is None and right._ball is None:
        return True
    note(agreement=True)
    errors = left.error + right.error
    if within is not None:
        limit = left._matching(within, "use `within`")
        if errors > limit.least:
            raise _too_wide(left, right, errors, f"`within` allows only {limit}")
    elif _is_zero(left) or _is_zero(right):
        pass  # Nothing here says how small is small.
    elif errors > max(abs(left.value), abs(right.value)) * _WIDEST:
        raise _too_wide(left, right, errors, "that is over a tenth of the larger one")
    return True


def _is_zero(x: Quantity) -> bool:
    return x._ball is None and not x._exact


def _too_wide(a: Quantity, b: Quantity, errors: Fraction, why: str) -> ChemError:
    total = Quantity(errors, a.dimension)
    return ChemError(
        f"{a} and {b} are too uncertain to show that they agree: their errors add up to "
        f"{total}, and {why}; if that is close enough, say so with agrees(a, b, within=...)"
    )
