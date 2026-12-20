"""Shared bounded causes: affine forms that keep correlated errors from widening.

An affine form is a centre and a coefficient for each cause. Two results that share a cause
keep it, so `x - x` is exactly zero even when `x` is only bounded. A negative symbol is an input
cause that is shared across results; a nonnegative one is a local remainder.
"""

from fractions import Fraction
from itertools import count

from totum.numbers import balls
from totum.numbers.balls import Ball
from totum.numbers.fast_fractions import _fraction


_NOISE_IDS = count()
Affine = tuple[Fraction, dict[int, Fraction]]
_PI_NOISE_IDS: dict[int, int] = {}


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
