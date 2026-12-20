"""Quantities with units, and a bound on the error of any that are not exact.

A quantity is held in SI base units. Adding or comparing quantities of different kinds
raises `ChemError`, so a law applied to the wrong inputs fails instead of misleading.

Most quantities are exact. A measured number, a root, or a wave is not, so it carries an
`error`: the true value is never further than that from `value`. Arithmetic widens the
error to keep this true. A comparison that the error leaves open raises `ChemError`.
"""

from fractions import Fraction

from totum.checking.evidence import note
from totum.errors import ChemError
from totum.numbers import balls
from totum.numbers.affine import (
    Affine,
    _affine_radius,
    _bounded_causes,
    _fresh_affine,
    _has_persistent_cause,
    _next_noise,
)
from totum.numbers.balls import Ball, Point
from totum.numbers.dimensions import (
    _KIND_UNITS,
    _NONE,
    Dimension,
    _checked_kind,
    _inverted,
    _kinds_for,
    _product,
    _unit_name,
)
from totum.numbers.exact_limits import check_power_size, checked_exact
from totum.numbers.fast_fractions import _coprime, _fraction
from totum.numbers.printing import _number
from totum.numbers.sources import MeasurementContext, Source

DataIdentity = tuple[str, str, int, str]
_ZERO = Fraction(0)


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


def _product_kind(a: Quantity, b: Quantity) -> str | None:
    """Keep a named kind only when the other factor is dimensionless."""
    if not any(a.dimension):
        return b.kind
    if not any(b.dimension):
        return a.kind
    return None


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
        from totum.numbers.unit_parsing import parse_unit  # unit_parsing builds Quantities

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
        from totum.numbers.unit_parsing import parse_unit  # unit_parsing builds Quantities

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
