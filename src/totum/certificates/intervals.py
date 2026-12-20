"""Exact interval arithmetic and bounds on `e` and logs, with whole numbers only.

An `Interval` is a pair of fractions. This adds, multiplies, and raises intervals to powers,
brackets `exp` and `log` of a point with series, and takes the derivative of a polynomial.
No float appears. Every bound is outward: what it says holds for every number in the interval.

Trusts: the standard library, and the other modules of this folder. Nothing of the prover.
"""

import re
from fractions import Fraction
from math import ceil, floor

from .core import _MOST_POWER, Interval, Json, Polynomial, _ask


def _interval_sum(a: Interval, b: Interval) -> Interval:
    return a[0] + b[0], a[1] + b[1]


def _dyadic_interval(low: Fraction, high: Fraction, one: int) -> Interval:
    return Fraction(floor(low * one), one), Fraction(ceil(high * one), one)


def _exp_point(x: Fraction, one: int) -> Interval:
    """Enclose exp(x) using its positive Taylor series on [0, 1/2], then square."""
    _ask(x <= 1024, "an exponential argument is too large to follow")
    if x <= -one.bit_length():
        # e > 2, so this is smaller than one grid unit.
        return Fraction(0), Fraction(1, one)
    y = abs(x)
    shifts = max(0, y.numerator.bit_length() - y.denominator.bit_length() + 2)
    y /= 1 << shifts
    fine = one << (shifts + 8)
    a, b = _dyadic_interval(y, y, fine)
    low = high = term_low = term_high = Fraction(1)
    n = 0
    while term_high > Fraction(1, fine):
        n += 1
        term_low, term_high = _dyadic_interval(term_low * a / n, term_high * b / n, fine)
        low, high = low + term_low, high + term_high
    # The next term and the rest sum to at most the last term: b <= 1/2.
    high += term_high
    for _ in range(shifts):
        low, high = _dyadic_interval(low * low, high * high, fine)
    if x < 0:
        low, high = 1 / high, 1 / low
    return _dyadic_interval(low, high, one)


def _log_unit(x: Fraction, one: int) -> Interval:
    """Enclose log(x) for 1 <= x <= 2 by the odd series in (x - 1)/(x + 1)."""
    z = (x - 1) / (x + 1)
    a, b = _dyadic_interval(z, z, one)
    low = high = Fraction(0)
    power_low, power_high = a, b
    n = 1
    while power_high > Fraction(1, one):
        low, high = low + 2 * power_low / n, high + 2 * power_high / n
        power_low, power_high = _dyadic_interval(power_low * a * a, power_high * b * b, one)
        n += 2
    # b <= 1/2, so 2 times the first omitted power times 4/3 bounds the tail.
    return low, high + 3 * power_high


def _log_point(x: Fraction, one: int) -> Interval:
    """Enclose log(x) by scaling to [1, 2] and bounding log(2) by the same series."""
    _ask(x > 0, "a log argument may be zero or negative")
    shift = x.numerator.bit_length() - x.denominator.bit_length()
    y = x / (1 << shift) if shift >= 0 else x * (1 << -shift)
    if y < 1:
        shift, y = shift - 1, 2 * y
    fine = one << (abs(shift).bit_length() + 8)
    low, high = _log_unit(y, fine)
    if shift:
        a, b = _scaled(_log_unit(Fraction(2), fine), Fraction(shift))
        low, high = low + a, high + b
    return _dyadic_interval(low, high, one)


def _fraction(text: Json, why: str) -> Fraction:
    """An exact number, written as a whole number or a fraction of two. Nothing else is read."""
    _ask(isinstance(text, str) and re.fullmatch(r"-?[0-9]+(/[0-9]+)?", text) is not None, why)
    _ask(not text.endswith("/0"), why)
    return Fraction(text)


def _rational_log_bounds(x: Fraction) -> Interval:
    """Enclose the log of a positive rational using log(x) = log(m) + k log(2)."""
    if x == 1:
        return Fraction(0), Fraction(0)
    k = x.numerator.bit_length() - x.denominator.bit_length()
    reduced = x * Fraction(2) ** -k
    if reduced < 1:
        reduced *= 2
        k -= 1
    low, high = _log_series_bounds(reduced)
    two_low, two_high = _log_series_bounds(Fraction(2))
    return (
        low + k * (two_low if k >= 0 else two_high),
        high + k * (two_high if k >= 0 else two_low),
    )


def _log_series_bounds(argument: Fraction) -> Interval:
    """Enclose log of a rational from 1 to 2, via the series for twice atanh(z)."""
    scale = 2**160
    z = (argument - 1) / (argument + 1)
    power = int(z * scale)
    square = int(z**2 * scale)
    total = 0
    for n in range(48):
        total += power // (2 * n + 1)
        power = power * square // scale
    # 0 <= z <= 1/3. Each power loses less than 3 units: the previous loss is
    # divided by at least 9, and rounding the square and product costs less than 2.
    # The term division loses less than one more unit. The geometric tail of
    # twice the series is at most 2 * (1/3)^97 / (1 - 1/9) < 2^-151.
    return Fraction(2 * total, scale), Fraction(2 * total + 2 * 48 * 4 + 512, scale)


def _scaled(a: Interval, number: Fraction) -> Interval:
    one, two = a[0] * number, a[1] * number
    return (min(one, two), max(one, two))


def _times_interval(a: Interval, b: Interval) -> Interval:
    products = [x * y for x in a for y in b]
    return (min(products), max(products))


def _power_interval(a: Interval, power: int) -> Interval:
    """All powers that a number in the interval may have, as tight as an interval can be."""
    low, high = a[0] ** power, a[1] ** power
    if power % 2 == 0 and a[0] < 0 < a[1]:
        return (Fraction(0), max(low, high))
    if power % 2 == 0 and a[1] <= 0:
        return (high, low)
    return (low, high)


def _interval_of(
    a: Polynomial, box: dict[int, Interval], *, most_power: int | None = _MOST_POWER
) -> Interval:
    """An interval that holds the formula at every point of the box. It may be wider than needed."""
    low = high = Fraction(0)
    for monomial, number in a.items():
        part: Interval = (Fraction(1), Fraction(1))
        for atom, power in monomial:
            _ask(most_power is None or power <= most_power, "a power is too high to be followed")
            part = _times_interval(part, _power_interval(box[atom], power))
        part = _scaled(part, number)
        low, high = low + part[0], high + part[1]
    return (low, high)


def _derivative(a: Polynomial, atom: int) -> Polynomial:
    found: Polynomial = {}
    for monomial, number in a.items():
        powers = dict(monomial)
        power = powers.get(atom, 0)
        if power:
            powers[atom] = power - 1
            rest = tuple(sorted((n, p) for n, p in powers.items() if p))
            found[rest] = found.get(rest, Fraction(0)) + number * power
    return {monomial: number for monomial, number in found.items() if number}
