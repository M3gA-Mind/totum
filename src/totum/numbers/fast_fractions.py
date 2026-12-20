"""Fractions built without a search for common divisors, for results already in lowest terms."""

from collections.abc import Callable
from fractions import Fraction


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
