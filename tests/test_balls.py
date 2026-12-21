"""The bounds of inexact arithmetic, checked against exact fractions of wildly different sizes."""

import operator
import random
from collections.abc import Callable
from fractions import Fraction

import pytest

from totum import ChemError, Quantity, measured, quantity, source
from totum.numbers.balls import PRECISION, Ball, rounded, scale

NONE = (0,) * 7
Case = tuple[Quantity, list[Fraction]]


def cases(seed: int, n: int) -> list[Case]:
    """Quantities, each with some values its true value could have. Every third is exact."""
    numbers = random.Random(seed)

    def number() -> Fraction:
        top = numbers.getrandbits(numbers.choice([2, 60, 160, 300])) + 1
        bottom = numbers.choice([1, 2**40, numbers.getrandbits(70) + 1])
        size = Fraction(2) ** numbers.choice([-900, -330, -170, -20, 0, 0, 20, 170, 330])
        return numbers.choice([-1, 1]) * size * Fraction(top, bottom)

    def case(i: int) -> Case:
        value = number()
        if i % 3 == 0:
            return Quantity(value), [value]
        error = abs(value) * Fraction(
            numbers.randint(1, 99), 2 ** numbers.choice([7, 60, 161, 300])
        )
        if i % 10 == 1:
            value = Fraction(0)
        return Quantity(value, NONE, error), [value - error, value, value + error]

    return [case(i) for i in range(n)]


@pytest.mark.parametrize("operation", [operator.add, operator.sub, operator.mul, operator.truediv])
def test_no_difference_in_size_loses_the_true_value(
    operation: Callable[[object, object], Quantity],
) -> None:
    for (a, inside_a), (b, inside_b) in zip(cases(1, 3000), cases(2, 3001)[1:], strict=True):
        if operation is operator.truediv and b.least <= 0 <= b.most:
            continue
        result = operation(a, b)
        for x in inside_a:
            for y in inside_b:
                assert result.least <= operation(x, y) <= result.most, (a, b)


def test_scaling_by_a_fraction_counts_every_lost_digit() -> None:
    numbers = random.Random(6)
    for _ in range(5000):
        middle, radius = numbers.getrandbits(160) | 1 << 159, numbers.randint(1, 3)
        top, bottom = numbers.randint(1, 999), numbers.choice([3, 7, 11, 641, 2**61 - 1])
        kept, reach, exponent = scale((middle, radius, 0), top, bottom)
        size = Fraction(2) ** exponent
        assert (kept - reach) * size <= Fraction((middle - radius) * top, bottom)
        assert Fraction((middle + radius) * top, bottom) <= (kept + reach) * size


def test_powers_and_rounding_never_lose_the_true_value() -> None:
    for a, inside in cases(3, 500):
        for n in (1, 2, 3, 7, 12):
            result = a**n
            assert all(result.least <= x**n <= result.most for x in inside)


def test_comparisons_never_contradict_the_true_values() -> None:
    answered = 0
    for (a, inside_a), (b, inside_b) in zip(cases(4, 2000), cases(5, 2000), strict=True):
        for compare in (operator.lt, operator.le, operator.eq):
            try:
                answer = compare(a, b)
            except ChemError:
                continue
            answered += 1
            assert all(compare(x, y) == answer for x in inside_a for y in inside_b)
    assert answered > 3000


def test_bounds_are_hardly_wider_than_they_must_be() -> None:
    """A sound bound is no use if it is far too wide."""
    third = Fraction(1, 3)
    x = Quantity(third, NONE, Fraction(1, 10**9))
    allowed = 1 + Fraction(1, 10**9)
    assert x.error <= Fraction(1, 10**9) * allowed
    assert (x + third).error <= Fraction(1, 10**9) * allowed
    assert (x * 7 / 11).error <= Fraction(7, 11 * 10**9) * allowed
    assert (1 / x).error <= Fraction(9, 10**9) * (1 + Fraction(1, 10**8))


def test_rounding_keeps_the_precision_it_promises() -> None:
    balls: list[Ball] = [(3, 1, 0), (2**500 + 1, 1, -7), (1, 2**400 - 1, 3), (-(2**161) + 1, 5, 0)]
    for middle, radius, exponent in balls:
        kept, reach, shifted = rounded(middle, radius, exponent)
        assert PRECISION <= max(kept.bit_length(), reach.bit_length()) <= PRECISION + 1
        size = Fraction(2) ** (shifted - exponent)
        assert (kept - reach) * size <= middle - radius
        assert middle + radius <= (kept + reach) * size


def test_an_error_cannot_be_negative() -> None:
    with pytest.raises(ChemError, match="an error cannot be negative"):
        Quantity(Fraction(1), NONE, Fraction(-1))


def test_a_quantity_shows_how_it_was_made() -> None:
    assert repr(Quantity(Fraction(1, 2), NONE, Fraction(1, 4))) == (
        "Quantity(Fraction(1, 2), (0, 0, 0, 0, 0, 0, 0), Fraction(1, 4))"
    )


def test_a_quantity_minus_itself_is_exactly_zero() -> None:
    reference = source("affine-self-test", "Affine arithmetic self test")
    value = measured("10.0(1) m", reference)

    result = value - value

    assert result.to("m") == 0
    assert result.error == 0
    assert result.measured
    assert result.sources == frozenset({reference})


def test_an_untracked_bounded_quantity_minus_itself_is_exactly_zero() -> None:
    from totum.numbers.functions import sqrt

    value = sqrt(2)

    result = value - value

    assert result.value == 0
    assert result.error == 0


def test_multiplying_pi_by_an_exact_scalar_keeps_pi_center_and_error() -> None:
    from totum.numbers.functions import pi

    result = 2 * pi

    assert result.value == 2 * pi.value
    assert result.error == 2 * pi.error
    assert result.value > 6


def test_shared_cause_survives_a_linear_transformation() -> None:
    reference = source("affine-linear-test", "Affine arithmetic linear test")
    value = measured("10.0(1) m", reference)

    result = (3 * value + quantity("2 m")) - (2 * value + quantity("2 m"))

    assert result.value == value.value
    assert result.error == value.error
    assert result.measured
    assert result.sources == frozenset({reference})


def test_identical_bounds_from_separate_inputs_stay_independent() -> None:
    reference = source("affine-independent-test", "Affine arithmetic independent test")
    left = measured("10.0(1) m", reference)
    right = measured("10.0(1) m", reference)

    result = left - right

    assert result.value == 0
    assert result.least <= Fraction(-3, 5)
    assert result.most >= Fraction(3, 5)
    assert result.measured
    assert result.sources == frozenset({reference})


def test_nonlinear_product_keeps_shared_linear_terms_and_bounds_remainder() -> None:
    value = Quantity(Fraction(10), NONE, Fraction(1), measured=True)

    result = value * value - 20 * value

    assert result.value == -100
    assert result.least <= -101 <= -99 <= result.most
    assert result.error == 1
    assert result.measured


def test_exact_quantity_arithmetic_refuses_oversized_results() -> None:
    half = quantity("0.5 m")
    below_limit = half**1_999_999
    assert below_limit.error == 0
    assert below_limit.value.denominator.bit_length() == 2_000_000
    assert (below_limit / below_limit).value == 1
    with pytest.raises(ChemError, match="exact result exceeds 2000000 bits"):
        below_limit * half
