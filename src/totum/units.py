"""Quantities with units, and a bound on the error of any that are not exact.

A quantity is held in SI base units. Adding or comparing quantities of different kinds
raises `ChemError`, so a law applied to the wrong inputs fails instead of misleading.

Most quantities are exact. A measured number, a root, or a wave is not, so it carries an
`error`: the true value is never further than that from `value`. Arithmetic widens the
error to keep this true. A comparison that the error leaves open raises `ChemError`.
"""

import re
from collections.abc import Callable
from fractions import Fraction

from totum import balls
from totum.balls import Ball, Point
from totum.errors import ChemError
from totum.evidence import note

_BASE = ("kg", "m", "s", "A", "K", "mol", "cd")
Dimension = tuple[int, ...]
_NONE: Dimension = (0,) * len(_BASE)
_ZERO = Fraction(0)

# Each unit as its size in base units, followed by the base units themselves.
_DEFINITIONS = {
    "g": ("1/1000", "kg"),
    "m": ("1", "m"),
    "s": ("1", "s"),
    "A": ("1", "A"),
    "K": ("1", "K"),
    "mol": ("1", "mol"),
    "cd": ("1", "cd"),
    "Hz": ("1", "s^-1"),
    "N": ("1", "kg m s^-2"),
    "Pa": ("1", "kg m^-1 s^-2"),
    "J": ("1", "kg m^2 s^-2"),
    "W": ("1", "kg m^2 s^-3"),
    "C": ("1", "A s"),
    "V": ("1", "kg m^2 s^-3 A^-1"),
    "L": ("1/1000", "m^3"),
    "bar": ("100000", "kg m^-1 s^-2"),
    "atm": ("101325", "kg m^-1 s^-2"),
    "cal": ("4.184", "kg m^2 s^-2"),
    "eV": ("1.602176634e-19", "kg m^2 s^-2"),
    "T": ("1", "kg s^-2 A^-1"),
    "Wb": ("1", "kg m^2 s^-2 A^-1"),
    "F": ("1", "kg^-1 m^-2 s^4 A^2"),
    "H": ("1", "kg m^2 s^-2 A^-2"),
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
}
_UNPREFIXED = {"min", "h", "day", "yr", "au", "ly", "atm"}
_FACTOR = re.compile(r"([A-Za-zµ]+)(?:\^(-?\d+))?", re.ASCII)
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

    __slots__ = ("_ball", "_dimension", "_exact", "_measured")
    _ball: Ball | None
    _dimension: Dimension
    _exact: Fraction
    _measured: bool

    def __init__(
        self,
        value: Fraction,
        dimension: Dimension = _NONE,
        error: Fraction = _ZERO,
        measured: bool = False,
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
        self._measured = measured
        self._exact, self._ball = value, None
        if error is _ZERO:  # Most quantities are made exact, so they skip the checks below.
            return
        if error < 0:
            raise ChemError(f"an error cannot be negative, but this one is {error}")
        if error:
            self._ball = balls.around(
                value.numerator, value.denominator, error.numerator, error.denominator
            )

    @classmethod
    def bounded(cls, value: Fraction, dimension: Dimension, error: Fraction) -> Quantity:
        """Build a quantity, rounding it if it is inexact and counting that as error."""
        return cls(value, dimension, error)

    @classmethod
    def from_ball(
        cls, ball: Ball, dimension: Dimension = _NONE, measured: bool = False
    ) -> Quantity:
        """Build an inexact quantity from a ball that holds its true value."""
        result = cls.__new__(cls)
        result._dimension, result._exact, result._ball = dimension, _ZERO, ball
        result._measured = measured
        return result

    @property
    def ball(self) -> Ball | None:
        """The ball that holds an inexact quantity, or `None` if it is exact."""
        return self._ball

    @property
    def measured(self) -> bool:
        """Whether a measured number went into this quantity."""
        return self._measured

    @property
    def dimension(self) -> Dimension:
        """The power of each SI base unit."""
        return self._dimension

    @property
    def value(self) -> Fraction:
        """The middle of the bounds, in SI base units."""
        if self._measured:
            note(measured=True)  # A plain fraction cannot remember where it came from.
        return self._exact if self._ball is None else _fraction(self._ball[0], self._ball[2])

    @property
    def error(self) -> Fraction:
        """The furthest the true value can be from `value`, in SI base units."""
        if self._measured:
            note(measured=True)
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
        return f"Quantity({self.value!r}, {self._dimension!r}, {self.error!r})"

    def to(self, unit: str) -> Fraction:
        """The exact number of `unit` in this quantity, such as `energy.to("kJ/mol")`."""
        size = self._matching(parse_unit(unit), f"express in '{unit}'")
        if self.error:
            raise ChemError(
                f"{self} is not exact, so it is not one number of '{unit}'; "
                f'print it with .show("{unit}"), or divide it by quantity("1 {unit}")'
            )
        return self.value / size.value

    def show(self, unit: str) -> str:
        """Print this quantity in `unit`, with its error if it has one."""
        size = self._matching(parse_unit(unit), f"express in '{unit}'").value
        return f"{_number(self.value / size, self.error / size)} {unit}".rstrip()

    def _matching(self, other: object, action: str) -> Quantity:
        """Read `other` as a quantity of the same kind as this one."""
        value = as_quantity(other)
        if value is None:
            raise ChemError(f"cannot {action}: {other!r} is not an exact number or quantity")
        if value._dimension != self._dimension:
            kinds = f"{_unit_name(self.dimension)} and {_unit_name(value.dimension)}"
            raise ChemError(f"cannot {action}: the units are {kinds}")
        return value

    def __add__(self, other: object) -> Quantity:
        if type(other) is Quantity and (
            other._dimension is self._dimension or other._dimension == self._dimension
        ):
            return self._plus(other)
        if _has_own_sum(other):
            return NotImplemented
        return self._plus(self._matching(other, "add"))

    def _plus(self, value: Quantity) -> Quantity:
        """This plus a quantity of the same kind."""
        a, b = self._ball, value._ball
        measured = self._measured or value._measured
        if a is None:
            if b is None:
                return _exactly(self._exact + value._exact, self._dimension, measured)
            a, value = b, self
        elif b is not None:
            return _from_ball(balls.add(a, b), self._dimension, measured)
        exact = value._exact
        found = balls.add_fraction(a, exact.numerator, exact.denominator)
        return _from_ball(found, self._dimension, measured)

    def __radd__(self, other: object) -> Quantity:
        # `sum` starts from a plain 0, which adds nothing to any kind of quantity.
        return self if isinstance(other, int) and other == 0 else self + other

    def __sub__(self, other: object) -> Quantity:
        if type(other) is Quantity and (
            other._dimension is self._dimension or other._dimension == self._dimension
        ):
            value = other
        elif _has_own_sum(other):
            return NotImplemented
        else:
            value = self._matching(other, "subtract")
        if self._ball is None and value._ball is None:
            # The same number as adding the negative, which is how any other difference is found.
            measured = self._measured or value._measured
            return _exactly(self._exact - value._exact, self._dimension, measured)
        return self._plus(-value)

    def __rsub__(self, other: object) -> Quantity:
        return -self + other

    def __neg__(self) -> Quantity:
        ball = self._ball
        if ball is None:
            return _exactly(-self._exact, self._dimension, self._measured)
        middle, radius, exponent = ball
        return _from_ball((-middle, radius, exponent), self._dimension, self._measured)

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
        a, b = self._ball, value._ball
        dimension = _product(self._dimension, value._dimension)
        measured = self._measured or value._measured
        if a is None:
            if b is None:
                return _exactly(self._exact * value._exact, dimension, measured)
            a, value = b, self
        elif b is not None:
            return _from_ball(balls.multiply(a, b), dimension, measured)
        exact = value._exact
        if not exact.numerator:
            return _exactly(_ZERO, dimension, measured)
        return _from_ball(balls.scale(a, exact.numerator, exact.denominator), dimension, measured)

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
            # A power that was measured leaves its mark, as a factor that was measured does.
            return found * Quantity(Fraction(1), measured=True) if self._measured else found
        power = self if self._ball is not None else self._exact
        raise ChemError(
            f"{base} to the power {power} is not exact; use sqrt(x), or exp(y * log(x)) for x ** y"
        )

    def _to_whole(self, power: int) -> Quantity:
        if power < 0:
            return self._inverse()._to_whole(-power)
        dimension = tuple(d * power for d in self._dimension)
        if self._ball is None or not power:
            return _exactly(self._exact**power, dimension, self._measured)
        return _from_ball(balls.power(self._ball, power), dimension, self._measured)

    def _inverse(self) -> Quantity:
        dimension = _inverted(self._dimension)
        ball = self._ball
        if ball is None:
            exact = self._exact
            if not exact:
                raise ChemError("division by zero")
            if type(exact) is not Fraction:
                return Quantity(1 / exact, dimension, measured=self._measured)
            # Turning a fraction over leaves it in lowest terms. Only the sign may need to move.
            top, bottom = exact.numerator, exact.denominator
            inverse = _coprime(bottom, top) if top > 0 else _coprime(-bottom, -top)
            return _exactly(inverse, dimension, self._measured)
        if abs(ball[0]) <= ball[1]:
            raise ChemError(f"division by {self}, which could be zero")
        return _from_ball(balls.inverse(ball), dimension, self._measured)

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
        if self._measured or other._measured:
            note(measured=True)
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
        return hash(number) if self._dimension == _NONE else hash((number, self._dimension))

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
        return number if self.dimension == _NONE else f"{number} {_unit_name(self.dimension)}"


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


def _exactly(value: Fraction, dimension: Dimension, measured: bool) -> Quantity:
    """`Quantity(value, dimension, measured=measured)`, for a value already known to be one.

    It must be an `int` or a `Fraction` and not a `bool`, as the sum, difference, product, or
    whole power of the values of exact quantities always is.
    """
    result = Quantity.__new__(Quantity)
    result._dimension = dimension
    result._measured = measured
    result._exact = value
    result._ball = None
    return result


def _from_ball(ball: Ball, dimension: Dimension, measured: bool) -> Quantity:
    """`Quantity.from_ball(ball, dimension, measured)`, without looking up the class method."""
    result = Quantity.__new__(Quantity)
    result._dimension = dimension
    result._exact = _ZERO
    result._ball = ball
    result._measured = measured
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


def _lookup(name: str) -> Quantity:
    if name in _UNITS:
        return Quantity(*_UNITS[name])
    prefix, unit = name[0], name[1:]
    if prefix in _PREFIXES and unit in _UNITS and unit not in _UNPREFIXED:
        size, dimension = _UNITS[unit]
        return Quantity(Fraction(_PREFIXES[prefix]) * size, dimension)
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


def quantity(text: str) -> Quantity:
    """Write an exact number with its unit, such as `quantity("8.314 J/mol/K")`.

    The text is a decimal or a fraction, then a unit made of names, `*`, `/`, and `^` powers. The
    number is exact, with no error. For a number that was measured, use `measured`, which needs
    its source. It raises `ChemError` if the text cannot be read, and for a unit it does not know.
    """
    match = _QUANTITY.fullmatch(text)
    if match is None:
        raise ChemError(f"cannot read '{text}' as a number with a unit")
    return Fraction(match[1]) * parse_unit(match[2])


def measured(text: str, source: str) -> Quantity:
    """Write a measured number, such as `measured("9.1093837139(28)e-31 kg", "CODATA 2022")`.

    The digits in brackets are the standard uncertainty in the last digits before them.
    The error allows for three times that, so a result is sound only if the true value is
    no further off. `source` says where the number comes from, and is required.
    """
    if not source.strip():
        raise ChemError(f"say where '{text}' was measured, as in measured(..., \"CODATA 2022\")")
    match = _MEASURED.fullmatch(text)
    if match is None:
        raise ChemError(f"cannot read '{text}' as a measured number, such as '1.234(5) kg'")
    number, decimals, uncertainty, exponent, unit = match.groups()
    scale = parse_unit(unit) * Fraction(10) ** int(exponent or 0)
    last_digit = Fraction(1, 10 ** len(decimals or ""))
    error = _COVERAGE * int(uncertainty) * last_digit
    return Quantity(Fraction(number), _NONE, error, measured=True) * scale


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
    return _exactly(value, number._dimension, number._measured)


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
