"""`collinear_orbits`: Euler's three masses on a line, and what its theorems say."""

from fractions import Fraction

import pytest

from totum import ChemError, certificates, use
from totum.checking.checker import check
from totum.checking.library import LIBRARY
from totum.prover.witness.book import Book

PROGRAM = LIBRARY / "motion/collinear_orbits.totum.py"


def test_equal_masses_keep_their_shape_with_the_middle_one_halfway() -> None:
    assert use("collinear_orbits").collinear_balance(1, 1, 1, 1)


def test_masses_that_make_a_whole_ratio_keep_their_shape_there_and_only_there() -> None:
    """Masses 1, 1, 167/19 have 2 as the root of the quintic: 64 + 80 + 32 - 4 - 2 - 1 - 12 m3
    - 6 m3 - m3 = 167 - 19 m3."""
    orbits = use("collinear_orbits")
    heavy = Fraction(167, 19)
    assert orbits.collinear_balance(1, 1, heavy, 2)
    assert not orbits.collinear_balance(1, 1, heavy, Fraction(21, 10))
    assert not orbits.collinear_balance(1, 1, heavy, Fraction(19, 10))


def test_a_ratio_or_mass_not_above_zero_is_outside_the_range() -> None:
    orbits = use("collinear_orbits")
    for case in ((1, 1, 1, 0), (1, 1, 1, -1), (0, 1, 1, 1), (1, -1, 1, 1)):
        with pytest.raises(ChemError, match="above zero"):
            orbits.collinear_balance(*case)


def test_the_raw_pulls_and_thequintic_are_zero_together_in_a_case() -> None:
    """The gap of the raw pulls is minus the quintic over ratio^2 (1 + ratio)^2, at one case."""
    orbits = use("collinear_orbits")
    a, b, c, y = 1, 2, 3, Fraction(5, 3)
    gap = orbits.raw_gap(a, b, c, y)
    assert gap * y**2 * (1 + y) ** 2 == -orbits.quintic(a, b, c, y)


def test_it_proves_that_there_is_one_balance_for_every_masses() -> None:
    result = check(PROGRAM.read_text(), str(PROGRAM))
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        book.add(theorem)
    data = book.data()
    assert {one["name"] for one in data["theorems"]} >= {
        "balance_is_the_quintic",
        "the_turning_is_real",
        "the_rising_formula_rises_by_at_least_3_m1_plus_m2",
        "there_is_one_balance_for_every_masses",
    }
    assert [one["rule"] for one in data["statements"]].count("root") == 1
    assert not certificates.check(data).problems
