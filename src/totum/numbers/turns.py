"""Exact amplitudes, made of turns around a circle.

Most amplitudes in quantum mechanics are sums of `turn(share)`, the point that lies some share of
the way around a circle of size one, each times a fraction. Such sums are closed: adding,
multiplying, or dividing two of them gives a third. So nothing has to be rounded, and whether two
are equal is a fact. The square root of every fraction is among them, such as
`turn(1/8) + turn(-1/8)`, which is the root of 2.

With z the first of n equal steps around the circle, a number here is a list of fractions c, and
stands for c0 + c1 z + c2 z^2 + ... Every list can be shortened to fewer than `_degree(n)` powers,
as z solves an equation of that degree and no smaller one (the cyclotomic polynomial). Then two
lists are equal exactly when the numbers are.
"""

from fractions import Fraction
from functools import cache
from math import gcd, lcm

from totum.errors import ChemError
from totum.numbers.amplitudes import Amplitude
from totum.numbers.balls import precision
from totum.numbers.functions import cosine_of_turn
from totum.numbers.printing import printed
from totum.numbers.units import OwnArithmetic, Quantity, as_quantity

_LARGEST_DEGREE = 256
"""How many fractions one number may need. Multiplying two takes the square of that in steps."""

_NONE = (0,) * 7
_HALF = Fraction(1, 2)


@cache
def _factors(n: int) -> tuple[int, ...]:
    """The primes that divide `n`."""
    found, p = [], 2
    while p * p <= n:
        if n % p == 0:
            found.append(p)
            while n % p == 0:
                n //= p
        p += 1
    return (*found, n) if n > 1 else tuple(found)


@cache
def _degree(n: int) -> int:
    """How many of the numbers below `n` share no factor with it (Euler)."""
    for p in _factors(n):
        n = n // p * (p - 1)
    return n


@cache
def _equation(n: int) -> tuple[int, ...]:
    """The cyclotomic polynomial that the first of `n` steps solves, from its lowest power."""
    # The equation for 1 is z - 1 = 0. Each new prime p divides the one at z^p by the one at z,
    # and repeating a prime only spreads the powers out.
    found, product = [-1, 1], 1
    for p in _factors(n):
        top = [0] * ((len(found) - 1) * p + 1)
        top[::p] = found
        quotient = [0] * (len(top) - len(found) + 1)
        for i in reversed(range(len(quotient))):
            quotient[i] = top[i + len(found) - 1]
            for j, c in enumerate(found):
                top[i + j] -= quotient[i] * c
        found, product = quotient, product * p
    spread = [0] * ((len(found) - 1) * (n // product) + 1)
    spread[:: n // product] = found
    return tuple(spread)


@cache
def _powers(n: int) -> tuple[tuple[tuple[int, int], ...], ...]:
    """Each power of the first of `n` steps, once around, as places in the short list."""
    equation, size = _equation(n), _degree(n)
    now, found = [1, *[0] * (size - 1)], []
    for _ in range(n):
        found.append(tuple((i, c) for i, c in enumerate(now) if c))
        top, now = now[-1], [0, *now[:-1]]
        if top:
            now = [x - top * c for x, c in zip(now, equation[:-1], strict=True)]
    return tuple(found)


def _sign_of_order(m: int) -> Fraction:
    """The average of every turn k / m in lowest terms."""
    squares = any(m % (p * p) == 0 for p in _factors(m))
    return Fraction(0) if squares else Fraction((-1) ** len(_factors(m)), _degree(m))


class Algebraic(OwnArithmetic):
    """An exact number made of turns, which may be complex. Make one with `turn`.

    Arithmetic with whole numbers, fractions, and others of its kind stays exact. With a number
    that has a unit or an error it gives a `Quantity` or an `Amplitude`.
    """

    __slots__ = ("_bottom", "_steps", "_tops")
    _steps: int
    _tops: tuple[int, ...]
    _bottom: int

    def __init__(self, steps: int, tops: list[int] | tuple[int, ...], bottom: int = 1) -> None:
        """Hold the sum of `tops[k] / bottom` times the turn `k / steps`."""
        shared = gcd(bottom, *tops)
        if shared > 1:
            tops, bottom = [x // shared for x in tops], bottom // shared
        self._steps, self._tops, self._bottom = steps, tuple(tops), bottom

    @staticmethod
    def _gathered(steps: int, terms: dict[int, int], bottom: int) -> Algebraic:
        """The sum of any powers, each written as a place in one round and its size."""
        tops, powers = [0] * _degree(steps), _powers(steps)
        for k, size in terms.items():
            for place, c in powers[k % steps]:
                tops[place] += size * c
        return Algebraic(steps, tops, bottom)

    def _in(self, steps: int) -> Algebraic:
        """The same number, written with smaller steps."""
        if steps == self._steps:
            return self
        ratio = steps // self._steps
        terms = {k * ratio: x for k, x in enumerate(self._tops) if x}
        return Algebraic._gathered(steps, terms, self._bottom)

    def _shared(self, other: Algebraic) -> tuple[Algebraic, Algebraic]:
        if self._steps == other._steps:
            return self, other
        steps = lcm(self._steps, other._steps)
        _must_be_small(steps)
        return self._in(steps), other._in(steps)

    def _moved(self, by: int) -> Algebraic:
        """Every turn made `by` times as far, which keeps sums and products as they are."""
        terms = {k * by % self._steps: x for k, x in enumerate(self._tops) if x}
        return Algebraic._gathered(self._steps, terms, self._bottom)

    @property
    def conjugate(self) -> Algebraic:
        """The same amplitude with its phase reversed."""
        return self._moved(-1)

    @property
    def probability(self) -> Algebraic:
        """The squared size: the chance of the outcome this amplitude is for (Born rule)."""
        return self._times(self.conjugate)

    @property
    def re(self) -> Algebraic:
        """The real part."""
        return self._plus(self.conjugate)._scaled(_HALF)

    @property
    def im(self) -> Algebraic:
        """The imaginary part, which is itself a real number."""
        return self._plus(-self.conjugate)._times(turn(Fraction(-1, 4)))._scaled(_HALF)

    @property
    def is_real(self) -> bool:
        """Whether the imaginary part is zero."""
        return self.fraction is not None or self == self.conjugate

    @property
    def fraction(self) -> Fraction | None:
        """This number as a fraction, if it is one."""
        return None if any(self._tops[1:]) else Fraction(self._tops[0], self._bottom)

    def _bounds(self, bits: int, quarter: int = 0) -> tuple[int, int]:
        """The real part and its error in ulps of 2^-bits, not yet divided by the bottom.

        The imaginary part is the real part after turning a quarter back, so `quarter` is 1 for it.
        """
        value = error = 0
        for k, x in enumerate(self._tops):
            if x:
                value += x * cosine_of_turn(4 * k - quarter * self._steps, 4 * self._steps, bits)
                error += 2 * abs(x)
        return value, error

    def _part(self, quarter: int) -> Quantity:
        """The real or imaginary part, which must not be zero, with its usual relative precision."""
        bits = kept = precision()
        while True:
            value, error = self._bounds(bits, quarter)
            if abs(value) >> kept // 2 > error:
                scale = self._bottom << bits
                return Quantity(Fraction(value, scale), _NONE, Fraction(error, scale))
            bits *= 2

    def rounded(self) -> Quantity | Amplitude:
        """This number with a bound on its error, as a quantity if it is real."""
        if self.fraction is not None:
            return Quantity(self.fraction)
        if self.is_real:
            return self._part(0)
        zero = Quantity(Fraction(0))
        return Amplitude(self._part(0) if self.re else zero, self._part(1))

    def as_quantity(self) -> Quantity | None:
        """The same for use where only a real number will do, or `None`."""
        found = self.rounded()
        return found if isinstance(found, Quantity) else None

    def agrees(self, other: object) -> bool | None:
        """Whether two exact numbers are equal, or `None` if the other is not exact."""
        value = _exact(other)
        return None if value is None else self == value

    def _plus(self, other: Algebraic) -> Algebraic:
        a, b = self._shared(other)
        pairs = zip(a._tops, b._tops, strict=True)
        if a._bottom == b._bottom:
            return Algebraic(a._steps, [x + y for x, y in pairs], a._bottom)
        tops = [x * b._bottom + y * a._bottom for x, y in pairs]
        return Algebraic(a._steps, tops, a._bottom * b._bottom)

    def _times(self, other: Algebraic) -> Algebraic:
        a, b = self._shared(other)
        tops, powers, steps = [0] * len(a._tops), _powers(a._steps), a._steps
        second = [(j, y) for j, y in enumerate(b._tops) if y]
        for i, x in enumerate(a._tops):
            if x:
                for j, y in second:
                    size = x * y
                    for place, c in powers[(i + j) % steps]:
                        tops[place] += size * c
        return Algebraic(steps, tops, a._bottom * b._bottom)

    def _scaled(self, by: Fraction) -> Algebraic:
        tops = [x * by.numerator for x in self._tops]
        return Algebraic(self._steps, tops, self._bottom * by.denominator)

    def __add__(self, other: object) -> Algebraic | Quantity | Amplitude:
        value = _exact(other)
        if value is None:
            return NotImplemented if _unknown(other) else self.rounded() + _inexact(other)
        return self._plus(value)

    __radd__ = __add__

    def __neg__(self) -> Algebraic:
        return Algebraic(self._steps, [-x for x in self._tops], self._bottom)

    def __sub__(self, other: object) -> Algebraic | Quantity | Amplitude:
        return NotImplemented if _unknown(other) else self + -other  # type: ignore[operator]

    def __rsub__(self, other: object) -> Algebraic | Quantity | Amplitude:
        return NotImplemented if _unknown(other) else -self + other

    def __mul__(self, other: object) -> Algebraic | Quantity | Amplitude:
        value = _exact(other)
        if value is None:
            return NotImplemented if _unknown(other) else self.rounded() * _inexact(other)
        return self._times(value)

    __rmul__ = __mul__

    def _inverse(self) -> Algebraic:
        if not self:
            raise ChemError("division by zero")
        # Making every turn k times as far, for each k that can be undone, gives the other
        # solutions of the equation that this number solves. Their product is a fraction.
        others = turn(0)
        for k in range(2, self._steps):
            if gcd(k, self._steps) == 1:
                others = others._times(self._moved(k))
        whole = self._times(others).fraction
        assert whole is not None
        return others._scaled(1 / whole)

    def __truediv__(self, other: object) -> Algebraic | Quantity | Amplitude:
        value = _exact(other)
        if value is None:
            return NotImplemented if _unknown(other) else self.rounded() / _inexact(other)
        whole = value.fraction
        return self._scaled(1 / whole) if whole else self._times(value._inverse())

    def __rtruediv__(self, other: object) -> Algebraic | Quantity | Amplitude:
        return NotImplemented if _unknown(other) else self._inverse() * other

    def __pow__(self, power: int) -> Algebraic:
        if isinstance(power, bool):
            raise ChemError(f"a power is a whole number or a quantity, not {power}")
        if not isinstance(power, int):
            return NotImplemented
        base, result = self if power >= 0 else self._inverse(), turn(0)
        for digit in bin(abs(power))[2:]:
            result = result._times(result)
            if digit == "1":
                result = result._times(base)
        return result

    def __bool__(self) -> bool:
        return any(self._tops)

    def _sign(self) -> int:
        """Whether a real number is below, at, or above zero."""
        if not self.is_real:
            raise ChemError(f"{self} is complex, so it is not more or less than anything")
        if not self:
            return 0
        bits = 64
        # It is not zero, so enough digits will show on which side it lies.
        while True:
            value, error = self._bounds(bits)
            if abs(value) > error:
                return 1 if value > 0 else -1
            bits *= 2

    def __abs__(self) -> Algebraic:
        return -self if self._sign() < 0 else self

    def __eq__(self, other: object) -> bool:
        value = _exact(other)
        if value is None:
            return self.rounded() == _inexact(other)
        a, b = self._shared(value)
        return a._tops == b._tops and a._bottom == b._bottom

    def __hash__(self) -> int:
        # Equal numbers can be written with different steps. The average over all that solve the
        # same equation does not depend on that, and nor does the average of the squared size.
        whole = self.fraction
        if whole is not None:
            return hash(whole)
        if self._steps % 4 == 0:  # Only then can it be a + b i, which may equal an `Amplitude`.
            re, im = self.re.fraction, self.im.fraction
            if re is not None and im is not None:
                return hash((re, im))
        return hash((self._average(), self.probability._average()))

    def _average(self) -> Fraction:
        sizes = ((x, self._steps // gcd(k, self._steps)) for k, x in enumerate(self._tops) if x)
        return sum((x * _sign_of_order(m) for x, m in sizes), Fraction(0)) / self._bottom

    def _side(self, other: object) -> int | None:
        """The sign of the gap to another number, or `None` if bounds have to settle it."""
        value = _exact(other)
        if value is None:
            return None
        for x in (self, value):
            if not x.is_real:
                raise ChemError(f"{x} is complex, so it is not more or less than anything")
        return self._plus(-value)._sign()

    def __lt__(self, other: object) -> bool:
        side = self._side(other)
        return _compared(self) < _inexact(other) if side is None else side < 0

    def __le__(self, other: object) -> bool:
        side = self._side(other)
        return _compared(self) <= _inexact(other) if side is None else side <= 0

    def __gt__(self, other: object) -> bool:
        return not self <= other

    def __ge__(self, other: object) -> bool:
        return not self < other

    def __float__(self) -> float:
        """A rounded value, which is only for printing."""
        return float(_compared(self).value)

    def __str__(self) -> str:
        if self.fraction is not None:
            return str(self.fraction)
        if self.is_real:
            return f"{printed(_compared(self).value, 10)}..."
        if self._steps % 4 == 0:
            return f"({self.re}) + i ({self.im})"
        # The imaginary part would need finer steps, perhaps too fine. It is no fraction: that
        # times i would be a sum of these steps, and then i would be one too.
        return f"({self.re}) + i ({printed(self._part(1).value, 10)}...)"

    def __repr__(self) -> str:
        return f"Algebraic({self._steps}, {self._tops}, {self._bottom})"


def _must_be_small(steps: int) -> None:
    # The degree for n steps is never below the root of n / 2. So very fine steps are refused
    # without a search for their primes, which could take forever.
    if steps > 2 * _LARGEST_DEGREE**2 or _degree(steps) > _LARGEST_DEGREE:
        raise ChemError(
            f"an exact amplitude cannot hold {steps} steps around the circle, "
            "as it would be too slow; use phase(angle), which has a bound on its error"
        )


def _exact(value: object) -> Algebraic | None:
    """Read anything exact and without a unit, or return `None`."""
    if isinstance(value, Algebraic):
        return value
    if isinstance(value, Amplitude):
        re, im = _exact(value.re), _exact(value.im)
        return None if re is None or im is None else re._plus(im._times(turn(Fraction(1, 4))))
    number = as_quantity(value)
    if number is None or number.ball is not None or number.measured or any(number.dimension):
        return None
    return Algebraic(1, [number.value.numerator], number.value.denominator)


def _unknown(value: object) -> bool:
    return not isinstance(value, Algebraic | Amplitude) and as_quantity(value) is None


def _inexact(value: object) -> Quantity | Amplitude:
    """Read a number that has a unit, an error, or a source."""
    found = value if isinstance(value, Amplitude) else as_quantity(value)
    if found is None:
        raise ChemError(f"cannot compare: {value!r} is not an exact number or quantity")
    return found


def _compared(x: Algebraic) -> Quantity:
    found = x.as_quantity()
    if found is None:
        raise ChemError(f"{x} is complex, so it is not more or less than anything")
    return found


def turn(share: int | Fraction | Quantity) -> Algebraic:
    """The exact amplitude of size one, a share of the way around: `turn(1 / 4)` is i.

    `turn(1 / 8) + turn(-1 / 8)` is the square root of 2. For an angle in radians use `phase`,
    whose result has a bound on its error.
    """
    number = as_quantity(share)
    if number is None or number.ball is not None or number.measured or any(number.dimension):
        raise ChemError(
            f"cannot turn by {share!r}: give an exact share of a whole turn, such as turn(1 / 8)"
        )
    top, steps = number.value.numerator, number.value.denominator
    _must_be_small(steps)
    return Algebraic._gathered(steps, {top: 1}, 1)
