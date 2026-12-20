"""Arithmetic on inexact numbers, each held as a ball that surely contains the true value.

A ball `(middle, radius, exponent)` holds every number from `(middle - radius) * 2**exponent`
to `(middle + radius) * 2**exponent`. All three are whole numbers, so nothing here needs a
greatest common divisor, which is what makes fractions slow.

Each function returns a ball that holds every result its inputs allow. Where it drops
digits, it widens the radius by at least as much, and each comment says why that is enough.

How many bits are kept can change while a program runs, so a ball may have more of them than the
work at hand keeps. No bound here relies on how long a ball is.
"""

from contextlib import ContextDecorator

from totum.errors import ChemError

Ball = tuple[int, int, int]

PRECISION = 160
"""How many significant bits an inexact value keeps, unless a program asks for more."""

_SPARE = 8
"""Bits worked out beyond those kept, so that a lost unit there hardly widens the result."""

_bits = PRECISION


def precision() -> int:
    """How many significant bits an inexact value keeps right now."""
    return _bits


class Keeping(ContextDecorator):
    """Keep this many bits inside the `with` block, and as many as before after it.

    One of these can be used again, also inside itself.
    """

    def __init__(self, bits: int) -> None:
        """Say how many bits to keep. Nothing changes until the block begins."""
        self._kept, self._before = bits, list[int]()

    def __enter__(self) -> None:
        global _bits
        self._before.append(_bits)
        _bits = self._kept

    def __exit__(self, *failure: object) -> None:
        global _bits
        _bits = self._before.pop()


def rounded(middle: int, radius: int, exponent: int) -> Ball:
    """The same ball, or one just around it, scaled so that its larger part has the bits we keep."""
    # The larger of two sizes, without calling `max`: this runs for nearly every inexact result.
    size, reach = middle.bit_length(), radius.bit_length()
    shift = (size if size > reach else reach) - _bits
    if shift <= 0:
        return middle << -shift, radius << -shift, exponent + shift
    kept = (middle + (1 << (shift - 1))) >> shift
    # The radius takes on whatever the middle lost. `-(-x >> n)` divides by 2**n, rounding up.
    return kept, -(-(radius + abs(middle - (kept << shift))) >> shift), exponent + shift


def around(top: int, bottom: int, error_top: int, error_bottom: int) -> Ball:
    """A ball around `top / bottom` that reaches as far as `error_top / error_bottom`, not 0."""
    sizes = (
        n.bit_length() - d.bit_length() for n, d in ((top, bottom), (error_top, error_bottom)) if n
    )
    shift = _bits + _SPARE - max(sizes)
    middle, middle_rest = _scaled(top, bottom, shift)
    radius, radius_rest = _scaled(error_top, error_bottom, shift)
    # Both divisions round down by less than one unit.
    return rounded(middle, radius + bool(middle_rest) + bool(radius_rest), -shift)


def _scaled(top: int, bottom: int, shift: int) -> tuple[int, int]:
    """`top / bottom * 2**shift` rounded down, and what is left over."""
    return divmod(top << shift, bottom) if shift >= 0 else divmod(top, bottom << -shift)


def add(a: Ball, b: Ball) -> Ball:
    """The sum of two balls."""
    if a[2] < b[2]:
        a, b = b, a
    (x, dx, high), (y, dy, low) = a, b
    gap = high - low
    if gap > 2 * _bits and gap > max(y.bit_length(), dy.bit_length()) + _SPARE:
        # |y| + dy < 2 * 2**(gap - _SPARE - 1), so all of b is below one unit of the result here.
        return rounded(x << _SPARE, (dx << _SPARE) + 1, high - _SPARE)
    return rounded((x << gap) + y, (dx << gap) + dy, low)


def add_fraction(a: Ball, top: int, bottom: int) -> Ball:
    """The sum of a ball and an exact fraction."""
    middle, radius, exponent = a
    exponent -= _SPARE
    found, rest = _scaled(top, bottom, -exponent)
    # The fraction is rounded down by less than one unit.
    return rounded((middle << _SPARE) + found, (radius << _SPARE) + bool(rest), exponent)


def multiply(a: Ball, b: Ball) -> Ball:
    """The product of two balls."""
    (x, dx, p), (y, dy, q) = a, b
    # |(x + s)(y + t) - xy| <= |x||t| + |y||s| + |s||t| with |s| <= dx and |t| <= dy.
    return rounded(x * y, abs(x) * dy + (abs(y) + dy) * dx, p + q)


def scale(a: Ball, top: int, bottom: int) -> Ball:
    """The product of a ball and an exact fraction."""
    middle, radius, exponent = a[0] * top, a[1] * abs(top), a[2]
    # Dividing by a power of two only moves the exponent, so the division itself rounds nothing.
    # `rounded` can still round the product, and widens the radius when it does.
    if bottom & (bottom - 1) == 0:
        return rounded(middle, radius, exponent - bottom.bit_length() + 1)
    size, reach = middle.bit_length(), radius.bit_length()
    size = (size if size > reach else reach) - bottom.bit_length()
    shift = _bits + _SPARE - size
    if shift < 0:
        shift = 0
    # The middle and the radius are each rounded down by less than one unit.
    return rounded((middle << shift) // bottom, (radius << shift) // bottom + 2, exponent - shift)


def inverse(a: Ball) -> Ball:
    """One over a ball, which must not hold zero."""
    middle, radius, exponent = a
    size = abs(middle)
    # Enough bits that the quotient keeps _bits + _SPARE significant ones.
    shift = size.bit_length() + _bits + _SPARE
    found = (1 << shift) // size
    # |1/(m + s) - 1/m| = |s| / (m |m + s|), which is largest when s brings m nearest to zero.
    # The middle and the radius are each rounded down by less than one unit.
    error = (radius << shift) // (size * (size - radius)) + 2
    return rounded(found if middle > 0 else -found, error, -exponent - shift)


def power(a: Ball, n: int) -> Ball:
    """A ball to a power of at least one, by repeated squaring."""
    result = None
    while True:
        if n & 1:
            result = a if result is None else multiply(result, a)
        n >>= 1
        if not n:
            assert result is not None
            return result
        a = multiply(a, a)


Point = tuple[int, int, int]
"""The exact number `top / bottom * 2**exponent`. The bottom is above zero."""


def order(a: Point, b: Point) -> int:
    """Below zero if `a < b`, zero if they are equal, and above zero if `a > b`."""
    left, right = a[0] * b[1], b[0] * a[1]
    gap = a[2] - b[2]
    return (left << gap) - right if gap >= 0 else left - (right << -gap)


_FEWEST, _MOST = 48, 3000
"""How many digits can be asked for. The bounds in `functions.py` were argued up to the most."""


def digits(n: int) -> Keeping:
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
    return Keeping(n * 3322 // 1000 + 1)
