"""Exact Euclidean coordinates and planar lattice rotations."""

from fractions import Fraction
from textwrap import dedent

import pytest

from totum import (
    ChemError,
    check_crystallographic_certificate,
    cosine,
    crystallographic_restriction,
    distance_squared,
    point,
)
from totum.checker import check
from totum.witness import Book


def test_exact_points_and_squared_distance() -> None:
    origin, place = point(0, 0), point(Fraction(3, 2), 2)
    assert distance_squared(origin, place) == Fraction(25, 4)
    assert distance_squared(point(0, 0, 0), point(1, 2, 2)) == 9


def test_cosine_claims_are_checked_with_nonzero_length_conditions() -> None:
    result = check(
        dedent(
            """
            x, y, z, w = (unknown(name) for name in "xyzw")
            first, second = vector(x, y), vector(z, w)

            @theorem
            def cosine_is_bounded():
                with given(norm_squared(first) > 0):
                    with given(norm_squared(second) > 0):
                        return show(cosine(first, second)**2 <= 1)
            """
        )
    )
    assert result.ok, result.problems
    book = Book()
    assert all(book.add(theorem) for theorem in result.theorems)
    from totum import certificates

    assert not certificates.check(book.data()).problems


def test_crystallographic_restriction() -> None:
    rotation = [[0, -1], [1, 1]]
    hexagonal_metric: list[list[int | Fraction]] = [
        [1, Fraction(1, 2)],
        [Fraction(1, 2), 1],
    ]
    result = crystallographic_restriction(rotation, hexagonal_metric)
    assert (result.trace, result.order) == (1, 6)
    assert check_crystallographic_certificate(result.certificate)
    square = crystallographic_restriction([[0, -1], [1, 0]], [[1, 0], [0, 1]])
    assert (square.trace, square.order) == (0, 4)
    forged = dict(result.certificate)
    forged["order"] = 3
    assert not check_crystallographic_certificate(forged)


def test_crystallographic_restriction_refuses_a_nonisometry() -> None:
    with pytest.raises(ChemError, match="isometry"):
        crystallographic_restriction([[1, 1], [0, 1]], [[1, 0], [0, 1]])


def test_geometry_rejects_mismatched_dimensions_and_zero_cosines() -> None:
    with pytest.raises(ChemError, match="same dimension"):
        distance_squared(point(0, 0), point(0, 0, 0))
    with pytest.raises(ChemError):
        cosine(point(0, 0), point(1, 0))
