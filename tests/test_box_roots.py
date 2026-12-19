"""Independent exact Krawczyk certificates for polynomial systems."""

import copy
from fractions import Fraction
from typing import cast

import pytest

from totum import ChemError, Unknown, check_krawczyk_certificate, exact, exp, root_in, unknown


def test_krawczyk_shows_the_only_root_of_x_cubed_minus_two_in_a_box() -> None:
    x, y = unknown("x"), unknown("y")
    found = root_in([x**3 - 2, y - 1], [x, y], [(1, 2), (0, 2)])
    assert found.bounds == ((Fraction(1), Fraction(2)), (Fraction(0), Fraction(2)))
    assert check_krawczyk_certificate(found.certificate)


def test_checker_refuses_a_box_whose_image_is_not_inside() -> None:
    x = unknown("x")
    found = root_in([x**3 - 2], [x], [(1, 2)])
    forged = copy.deepcopy(found.certificate)
    forged["box"] = [["0", "1"]]
    assert not check_krawczyk_certificate(forged)


def test_root_in_rejects_inexact_box_ends() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="exact rational"):
        root_in([x**2 - 2], [x], cast(list[tuple[int | Fraction, int | Fraction]], [(1.0, 2)]))


def test_root_box_follows_the_given_variable_order_for_mixed_terms() -> None:
    x, y = unknown("x"), unknown("y")
    found = root_in(
        [x * y - 2, x - 1],
        [y, x],
        [(exact("1.9"), exact("2.1")), (exact("0.9"), exact("1.1"))],
    )
    assert check_krawczyk_certificate(found.certificate)


def test_a_compound_atom_is_not_a_free_root_variable() -> None:
    x = unknown("x")
    value = exp(x)
    with pytest.raises(ChemError, match="plain dimensionless unknown"):
        root_in([cast(Unknown, value + 1)], [cast(Unknown, value)], [(-2, 0)])
