"""How quantities that are not exact combine, compare, and print."""

import operator
import random
from collections.abc import Callable
from fractions import Fraction

import pytest

from totum import ChemError, Quantity, agrees, exp, measured, pi, quantity, source, sqrt

NONE = (0,) * 7
ELECTRON = measured("9.1093837139(28)e-31 kg", "nist-codata-2022")


def test_a_measured_number_allows_three_standard_uncertainties() -> None:
    assert ELECTRON.least <= Fraction("9.1093837055e-31") < Fraction("9.1093837223e-31")
    assert ELECTRON.most >= Fraction("9.1093837223e-31")
    assert ELECTRON.error < Fraction("0.0000000085e-31")
    # The bracket may hold more digits than follow the decimal point.
    ref = source("test-error-bounds-notation", "Uncertainty notation test data")
    assert abs(measured("80.3692(133)", ref).error - Fraction("0.0399")) < Fraction(1, 10**9)


def test_a_measured_number_needs_a_source_and_an_uncertainty() -> None:
    with pytest.raises(ChemError, match="say where '1\\(1\\) kg' was measured"):
        measured("1(1) kg", " ")
    with pytest.raises(ChemError, match="as a measured number, such as"):
        measured("1.5 kg", source("test-error-bounds-a-guess", "A guess"))


@pytest.mark.parametrize("operation", [operator.add, operator.sub, operator.mul, operator.truediv])
def test_arithmetic_never_loses_the_true_value(
    operation: Callable[[object, object], Quantity],
) -> None:
    numbers = random.Random(3)

    def draw() -> tuple[Quantity, list[Fraction]]:
        value = Fraction(numbers.choice([-1, 1]) * numbers.randint(10**6, 10**9), 10**6)
        error = abs(value) * Fraction(numbers.randint(0, 99), 100)
        return Quantity(value, NONE, error), [value - error, value, value + error]

    for _ in range(200):
        (a, inside_a), (b, inside_b) = draw(), draw()
        result = operation(a, b)
        for x in inside_a:
            for y in inside_b:
                truth = operation(x, y)
                assert result.least <= truth <= result.most


@pytest.mark.parametrize("power", [-3, -1, 0, 1, 2, 5])
def test_powers_never_lose_the_true_value(power: int) -> None:
    for value in (Fraction(3), Fraction(-3)):
        result = Quantity(value, NONE, Fraction(1)) ** power
        for truth in (value - 1, value, value + 1):
            assert result.least <= truth**power <= result.most


def test_exact_quantities_stay_exact() -> None:
    third = quantity("1 m") / 3
    assert third * 3 == quantity("1 m")
    assert third.error == 0


def test_inexact_values_do_not_grow_without_limit() -> None:
    total = pi
    for _ in range(50):
        total = total * pi / 3
    assert total.value.denominator.bit_length() < 400


def test_comparisons_answer_only_when_the_bounds_settle_them() -> None:
    near_three = Quantity(Fraction(3), NONE, Fraction(1, 2))
    assert near_three < 4
    assert near_three > 2
    assert near_three <= Fraction(7, 2)
    assert near_three >= Fraction(5, 2)
    assert not near_three < 2
    assert not near_three <= 2
    assert near_three != 4
    for compare in (operator.lt, operator.le, operator.gt, operator.ge, operator.eq, operator.ne):
        with pytest.raises(ChemError, match=r"their bounds overlap; use agrees\(a, b\)"):
            compare(near_three, 3)


def test_agreement_means_the_bounds_overlap() -> None:
    assert agrees(sqrt(2) ** 2, 2)
    assert not agrees(sqrt(2) ** 2, Fraction(2001, 1000))
    assert agrees(quantity("1 km"), quantity("1000 m"))
    assert not agrees(1, 2)
    with pytest.raises(ChemError, match="the units are m and s"):
        agrees(quantity("1 m"), quantity("1 s"))
    with pytest.raises(ChemError, match=r"cannot compare: 0\.5"):
        agrees(0.5, 1)


def test_dividing_by_something_that_could_be_zero_is_an_error() -> None:
    with pytest.raises(ChemError, match="which could be zero"):
        1 / Quantity(Fraction(1), NONE, Fraction(2))


def test_an_inexact_quantity_is_not_one_number() -> None:
    with pytest.raises(ChemError, match=r'print it with \.show\("g"\)'):
        ELECTRON.to("g")
    with pytest.raises(ChemError, match="cannot express in 's'"):
        ELECTRON.show("s")


def test_printing_never_claims_more_than_is_known() -> None:
    assert quantity("1.5 kJ").show("J") == "1500 J"
    assert str(Quantity(Fraction(3), NONE, Fraction(1, 2))) == "3 ± 0.5"
    # Ten digits are printed, so the digits left out count as error too, and errors round up.
    assert ELECTRON.show("kg") == "9.109383714e-31 ± 8.6e-40 kg"
    assert str(sqrt(2)) == "1.414213562 ± 3.8e-10"


def _printed_bound(text: str) -> tuple[Fraction, Fraction]:
    """The value and the error that a printed `x ± e` states."""
    value, error = text.split(" ± ")
    return Fraction(value), Fraction(error)


def test_a_printed_error_covers_the_true_value_far_below_float_range() -> None:
    # `float` underflows to 0 here, which printed "0 ± 0": a claim of exactness.
    tiny = measured("1(1)e-400", source("test-error-bounds-a-test", "A test"))
    assert str(tiny) == "1e-400 ± 3.1e-400"
    assert str(exp(-1000)) != "0 ± 0"
    value, error = _printed_bound(str(exp(-1000)))
    assert error > 0
    assert abs(value - exp(-1000).value) <= error


def test_printing_far_beyond_float_range_does_not_overflow() -> None:
    assert str(Quantity(Fraction(10) ** 400)) == "1e+400"
    assert str(Quantity(Fraction(10) ** 400, NONE, Fraction(10) ** 399)) == "1e+400 ± 1.1e+399"
    assert str(Quantity(Fraction(-(10**400)))) == "-1e+400"


def test_an_exact_tiny_number_does_not_print_as_zero() -> None:
    assert str(Quantity(Fraction(1, 10**400))) == "1e-400"
    assert str(Quantity(Fraction(0))) == "0"


def test_printing_ordinary_numbers_keeps_every_character() -> None:
    cases = {
        Fraction(1, 3): "0.3333333333",
        Fraction(2, 3): "0.6666666667",
        Fraction(100): "100",
        Fraction(10**10): "1e+10",
        Fraction(12345678901): "1.23456789e+10",
        Fraction(-5, 2): "-2.5",
        Fraction(1, 10**4): "0.0001",
        Fraction(1, 10**5): "1e-05",
        Fraction(99999999999, 10**10): "10",
    }
    for value, text in cases.items():
        assert str(Quantity(value)) == text
    assert str(Quantity(Fraction(1), NONE, Fraction(1, 2))) == "1 ± 0.5"
    assert str(Quantity(Fraction(1), NONE, Fraction(120))) == "1 ± 1.2e+02"
    assert str(Quantity(Fraction(1), NONE, Fraction(1, 10**5))) == "1 ± 1.1e-05"


def test_inexact_quantities_can_be_dictionary_keys() -> None:
    assert {ELECTRON: "electron"}[ELECTRON] == "electron"


def test_a_plain_number_prints_however_long_its_exact_fraction_is() -> None:
    """Python refuses to write a whole number of over 4300 digits as text, and this has 4401."""
    assert str(quantity("1.0001") ** 1100) == "1.116271931"
    assert str(1 / quantity("1.0001") ** 1100) == "0.8958390621"
    assert str(Quantity(Fraction(10) ** 5000)) == "1e+5000"
    assert str(Quantity(Fraction(1, 10**5000))) == "1e-5000"
    assert str(Quantity(Fraction(10**5000 - 1))) == "1e+5000"
