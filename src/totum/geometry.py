"""Exact Euclidean coordinates and a checked two-dimensional lattice rotation restriction."""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from totum.certificates import (
    check_crystallographic_certificate as check_crystallographic_certificate,
)
from totum.errors import ChemError
from totum.functions import sqrt
from totum.vectors import Matrix, Vector, dot, norm_squared, vector

Number = int | Fraction


@dataclass(frozen=True)
class CrystallographicRotation:
    """A checked integer lattice rotation and its only possible finite order."""

    trace: int
    order: int
    certificate: dict[str, Any]


def point(*coordinates: object) -> Vector:
    """A point in the exact Euclidean plane or three-dimensional space."""
    if len(coordinates) not in (2, 3):
        raise ChemError("a Euclidean point has two or three coordinates")
    return vector(*coordinates)


def distance_squared(first: Vector, second: Vector) -> Any:
    """The exact squared distance between two points of the same dimension."""
    _pair(first, second, "distance")
    return norm_squared(first - second)


def cosine(first: Vector, second: Vector) -> Any:
    """The cosine between two nonzero vectors, as a scalar formula.

    Claims that use the result must show that both squared lengths are positive. The formula is
    therefore exact, and division by zero is refused by the ordinary scalar proof checker.
    """
    _pair(first, second, "cosine")
    return dot(first, second) / sqrt(norm_squared(first) * norm_squared(second))


def crystallographic_restriction(
    transform: Matrix | Sequence[Sequence[int]],
    metric: Matrix | Sequence[Sequence[Number]],
) -> CrystallographicRotation:
    """Check the allowed order of an orientation-preserving integer isometry of a 2D lattice.

    `metric` is the exact positive-definite Gram matrix of the lattice basis. The checked
    certificate verifies integer entries, determinant one, positive definiteness, and
    `Tᵀ G T = G`. Its trace must then be one of -2, -1, 0, 1, 2, giving rotation orders 2, 3, 4,
    6, or 1 respectively.
    """
    integer_rows = _integer_matrix(transform)
    metric_rows = _rational_matrix(metric)
    trace = integer_rows[0][0] + integer_rows[1][1]
    order = _order(trace)
    certificate: dict[str, Any] = {
        "transform": [list(row) for row in integer_rows],
        "metric": [[str(value) for value in row] for row in metric_rows],
        "trace": trace,
        "order": order,
    }
    if not check_crystallographic_certificate(certificate):
        raise ChemError("the matrix is not a certified orientation-preserving lattice isometry")
    return CrystallographicRotation(trace, order, certificate)


def _pair(first: Vector, second: Vector, what: str) -> None:
    if not isinstance(first, Vector) or not isinstance(second, Vector):
        raise ChemError(f"{what} takes two vectors or points")
    if len(first) != len(second) or len(first) not in (2, 3):
        raise ChemError(f"{what} takes two points of the same dimension, 2 or 3")


def _integer_matrix(value: Matrix | Sequence[Sequence[int]]) -> tuple[tuple[int, int], ...]:
    rows = value.rows if isinstance(value, Matrix) else value
    if len(rows) != 2 or any(len(row) != 2 for row in rows):
        raise ChemError("a planar lattice transform is a 2 by 2 matrix")
    if any(type(entry) is not int for row in rows for entry in row):
        raise ChemError("a lattice transform has exact integer entries")
    return tuple(tuple(row) for row in rows)


def _rational_matrix(
    value: Matrix | Sequence[Sequence[Number]],
) -> tuple[tuple[Fraction, Fraction], ...]:
    rows = value.rows if isinstance(value, Matrix) else value
    if len(rows) != 2 or any(len(row) != 2 for row in rows):
        raise ChemError("a planar lattice metric is a 2 by 2 matrix")
    if any(
        isinstance(entry, bool) or not (type(entry) is int or isinstance(entry, Fraction))
        for row in rows
        for entry in row
    ):
        raise ChemError("a lattice metric has exact rational entries")
    return (
        (Fraction(rows[0][0]), Fraction(rows[0][1])),
        (Fraction(rows[1][0]), Fraction(rows[1][1])),
    )


def _order(trace: int) -> int:
    try:
        return {-2: 2, -1: 3, 0: 4, 1: 6, 2: 1}[trace]
    except KeyError as error:
        raise ChemError("an integer trace of a planar rotation is from -2 to 2") from error
