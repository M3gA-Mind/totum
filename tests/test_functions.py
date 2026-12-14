import math
import random
from collections.abc import Callable
from decimal import Context, Decimal
from fractions import Fraction

import pytest

from totum import ChemError, Quantity, agrees, cos, exp, log, pi, quantity, sin, sqrt

# From published tables, to 50 decimal places.
PI = Fraction("3.14159265358979323846264338327950288419716939937510")
SIN_1 = Fraction("0.84147098480789650665250232163029899962256306079837")
COS_1 = Fraction("0.54030230586813971740093660744297660373231042061792")
NONE = (0,) * 7
WIDE = Context(prec=80)


def holds(result: Quantity, truth: Fraction, slack: Fraction = Fraction(1, 10**49)) -> bool:
    """Whether the bounds contain a reference value that is itself good to `slack`."""
    return abs(result.value - truth) <= result.error + slack


def test_matches_published_digits() -> None:
    for result, truth in [(pi, PI), (sin(1), SIN_1), (cos(1), COS_1)]:
        assert holds(result, truth)
        assert 0 < result.error < Fraction(1, 10**40)


@pytest.mark.parametrize(
    ("function", "reference"),
    [(exp, WIDE.exp), (log, WIDE.ln), (sqrt, WIDE.sqrt)],
)
def test_bounds_contain_the_true_value(
    function: Callable[[object], Quantity], reference: Callable[[Decimal], Decimal]
) -> None:
    """Python's decimal module computes the same functions in an unrelated way."""
    numbers = random.Random(7)
    for _ in range(300):
        text = f"{numbers.uniform(0.01, 60):.12f}"
        truth = Fraction(reference(Decimal(text)))
        result = function(Fraction(text))
        assert holds(result, truth, abs(truth) / 10**75), text
        assert result.error <= abs(result.value) / 10**40, text


def test_an_error_in_the_input_is_covered() -> None:
    numbers = random.Random(8)
    for function in (sin, cos, exp, log, sqrt):
        for _ in range(100):
            middle = Fraction(f"{numbers.uniform(1, 20):.9f}")
            error = Fraction(f"{numbers.uniform(0, 1):.9f}") * Fraction(9, 10)
            wide = function(Quantity(middle, NONE, error))
            for end in (middle - error, middle, middle + error):
                narrow = function(end)
                assert wide.least <= narrow.most, (function, middle, error)
                assert narrow.least <= wide.most, (function, middle, error)


def test_waves_stay_accurate_after_many_turns() -> None:
    for angle in (Fraction(10**6), Fraction(10**30) + Fraction(1, 3), Fraction(-12345, 7)):
        assert agrees(sin(angle) ** 2 + cos(angle) ** 2, 1)
        assert agrees(sin(angle + 2 * pi), sin(angle))
        assert cos(angle).error < Fraction(1, 10**40)
    assert abs(sin(10**6).value - Fraction(math.sin(10**6))) < Fraction(1, 10**12)


def test_a_wave_of_unknown_phase_is_between_minus_one_and_one() -> None:
    lost = sin(Quantity(Fraction(5), NONE, Fraction(100)))
    assert lost.value == 0
    assert 1 <= lost.error < 1 + Fraction(1, 10**9)


def test_tiny_arguments_keep_their_precision() -> None:
    tiny = Fraction(1, 10**60)
    for result in (sin(tiny), log(1 + tiny)):
        assert abs(result.value / tiny - 1) < Fraction(1, 10**40)
        assert result.error < tiny / 10**40


def test_some_results_are_exact() -> None:
    assert sin(0) == 0
    assert cos(0) == 1
    assert exp(0) == 1
    assert log(1) == 0
    assert sqrt(0) == 0
    assert sqrt(Fraction(9, 4)) == Fraction(3, 2)
    assert sqrt(quantity("9 m^2")) == quantity("3 m")


def test_the_functions_undo_each_other() -> None:
    assert agrees(log(exp(Fraction(5, 3))), Fraction(5, 3))
    assert agrees(sqrt(2) ** 2, 2)
    assert agrees(log(1000) / log(10), 3)


def test_hopelessly_small_powers_are_nearly_zero() -> None:
    result = exp(-(10**9))
    assert result.least <= 0 < result.most < Fraction(1, 10**1000)


@pytest.mark.parametrize(
    ("action", "message"),
    [
        (lambda: sin(quantity("1 m")), "cannot take sin of 1 m: divide by a unit first"),
        (lambda: exp(0.5), "0.5: it is not an exact number"),
        (lambda: sqrt(0.5), "0.5: it is not an exact number"),
        (lambda: exp(10**6), "too large to compute"),
        (lambda: log(0), "must be above zero"),
        (lambda: log(Quantity(Fraction(1), NONE, Fraction(2))), "must be above zero"),
        (lambda: sqrt(-1), "it could be below zero"),
        (lambda: sqrt(quantity("2 m")), "its unit is not the square of a unit"),
    ],
)
def test_rejects_impossible_arguments(action: Callable[[], object], message: str) -> None:
    with pytest.raises(ChemError, match=message):
        action()


def test_the_error_of_a_power_covers_both_ends_but_little_more() -> None:
    for power in (Fraction(-40), Fraction(0), Fraction(1, 7), Fraction(300)):
        for error in (Fraction(1, 10**n) for n in (1, 2, 3, 4, 9, 30, 45)):
            result = exp(Quantity(power, NONE, error))
            low, high = exp(power - error), exp(power + error)
            assert result.least <= low.least < high.most <= result.most
            assert result.error < (high.most - low.least) * Fraction(54, 100)
