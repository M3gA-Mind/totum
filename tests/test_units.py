from collections.abc import Callable
from fractions import Fraction

import pytest

from totum import ChemError, Quantity, quantity


def test_units_are_exact() -> None:
    assert quantity("1 atm") == quantity("101.325 kPa")
    assert quantity("22.4 L") == quantity("0.0224 m^3")
    assert quantity("8.314 J/mol/K") == quantity("8.314 J mol^-1 K^-1")
    assert quantity("1 kcal").to("J") == 4184
    assert quantity("500 nm").to("um") == Fraction(1, 2)


def test_prefixes_do_not_clash_with_units() -> None:
    assert quantity("1 mmol").to("mol") == Fraction(1, 1000)
    assert quantity("1 min").to("s") == 60
    assert quantity("1 Pa") == quantity("1 N m^-2")


def test_derived_units_fit_together() -> None:
    assert quantity("1 Wb") == quantity("1 V s") == quantity("1 T m^2")
    assert quantity("1 ohm") * quantity("1 F") == quantity("1 s")
    assert quantity("1 H") / quantity("1 ohm") == quantity("1 s")
    assert quantity("1 ly") == quantity("299792458 m/s") * quantity("1 yr")
    assert quantity("1 TeV") == quantity("1000 GeV")


def test_arithmetic_tracks_units() -> None:
    assert quantity("2 kg") * quantity("3 m") / quantity("1 s") ** 2 == quantity("6 N")
    assert 1 / quantity("2 s") == quantity("0.5 Hz")
    assert quantity("1 kJ") - quantity("1 J") == quantity("999 J")
    assert abs(-quantity("3 N")) == quantity("3 N")
    assert sum([quantity("1 m"), quantity("2 m")]) == quantity("3 m")


def test_a_ratio_of_like_quantities_is_a_plain_number() -> None:
    ratio = quantity("1 km") / quantity("1 m")
    assert ratio == 1000
    assert hash(ratio) == hash(1000)
    assert 1001 - ratio == 1
    assert 1 + ratio == 1001


def test_equal_quantities_hash_alike() -> None:
    assert len({quantity("1 L"), quantity("1000 mL")}) == 1


def test_ordering() -> None:
    small, large = quantity("1 J"), quantity("1 kJ")
    assert small < large
    assert small <= large
    assert large > small
    assert large >= small


@pytest.mark.parametrize("action", ["__add__", "__sub__", "__eq__", "__lt__", "__ge__"])
def test_mixing_kinds_is_an_error(action: str) -> None:
    with pytest.raises(ChemError, match="the units are m and s"):
        getattr(quantity("1 m"), action)(quantity("1 s"))


@pytest.mark.parametrize(
    "operation", [lambda q: q * 0.5, lambda q: q / 0.5, lambda q: 0.5 / q, lambda q: q**0.5]
)
def test_floats_cannot_enter_arithmetic(operation: Callable[[Quantity], object]) -> None:
    with pytest.raises(TypeError):
        operation(quantity("1 m"))


def test_rejects_impossible_operations() -> None:
    with pytest.raises(ChemError, match="not an exact number"):
        quantity("1 m") + 0.5
    with pytest.raises(ChemError, match="express in 's'"):
        quantity("1 m").to("s")
    with pytest.raises(ChemError, match="division by zero"):
        quantity("1 m") / quantity("0 s")


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("metre", "as a number with a unit"),
        ("1 parsec", "unknown unit 'parsec'"),
        ("1 kmin", "unknown unit 'kmin'"),
        ("1 J//K", "cannot read the unit"),
        ("1 m^x", "cannot read 'm\\^x'"),
        ("1 J/mol K", "one unit after each '/'"),
    ],
)
def test_rejects_malformed_quantities(text: str, message: str) -> None:
    with pytest.raises(ChemError, match=message):
        quantity(text)


def test_printing() -> None:
    assert str(quantity("1.5 kJ/mol")) == "1500 kg m^2 s^-2 mol^-1"
    assert str(Quantity(Fraction(1, 2))) == "0.5"
