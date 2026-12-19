"""Bound materialized exact results without introducing rounding."""

from fractions import Fraction

from totum.errors import ChemError

EXACT_BITS = 1_000_000
"""Largest bit length of an integer or either part of a reduced fraction."""


def _too_large() -> ChemError:
    return ChemError(
        f"exact result exceeds {EXACT_BITS} bits; keep the calculation in smaller numbers"
    )


def checked_exact[T: (int, Fraction)](value: T, /) -> T:
    """Return an exact result if its reduced representation fits."""
    if value.numerator.bit_length() > EXACT_BITS or value.denominator.bit_length() > EXACT_BITS:
        raise _too_large()
    return value


def check_power_size(base: int | Fraction, exponent: int, /) -> None:
    """Refuse a power that cannot fit before allocating its numerator or denominator."""
    # A reduced fraction stays reduced when raised to a whole power. A k-bit part has magnitude
    # at least 2**(k - 1), so its p-th power needs at least p * (k - 1) + 1 bits.
    bits = max(base.numerator.bit_length(), base.denominator.bit_length())
    if bits > 1 and abs(exponent) > (EXACT_BITS - 1) // (bits - 1):
        raise _too_large()
