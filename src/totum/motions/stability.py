"""Exact certificates for local stability and instability of polynomial equilibria.

`stable_at` checks a rational Lyapunov matrix (supplied or found) for the Jacobian at an exact
equilibrium, with Routh-Hurwitz evidence as a second route. `unstable_at` checks a positive rational
eigenpair of the Jacobian. `certificates.py` checks each witness again.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from totum.algebra.box_roots import (
    _derivative,
    _equations,
    _evaluate,
    _variables,
    _write_polynomial,
)
from totum.algebra.elimination import char_poly
from totum.algebra.vectors import Matrix, det
from totum.certificates import (
    check_instability_certificate as check_instability_certificate,
)
from totum.certificates import (
    check_routh_hurwitz_certificate as check_routh_hurwitz_certificate,
)
from totum.certificates import check_stability_certificate as check_stability_certificate
from totum.chemistry.solver import _reduce
from totum.errors import ChemError
from totum.prover import Unknown

Number = int | Fraction


@dataclass(frozen=True)
class StableEquilibrium:
    """A rational equilibrium whose Jacobian has a checked strict Lyapunov witness."""

    point: tuple[Fraction, ...]
    jacobian: tuple[tuple[Fraction, ...], ...]
    lyapunov: tuple[tuple[Fraction, ...], ...]
    certificate: dict[str, Any]

    @property
    def routh_hurwitz(self) -> RouthHurwitzEvidence:
        """Reusable characteristic-polynomial evidence for this equilibrium's Jacobian."""
        evidence = _routh_hurwitz(self.jacobian)
        if not check_routh_hurwitz_certificate(evidence.certificate):
            raise ChemError("the Jacobian failed its independent Routh-Hurwitz check")
        return evidence


@dataclass(frozen=True)
class RouthHurwitzEvidence:
    """Exact characteristic coefficients and Hurwitz determinants for a rational matrix."""

    jacobian: tuple[tuple[Fraction, ...], ...]
    characteristic: tuple[Fraction, ...]
    determinants: tuple[Fraction, ...]
    certificate: dict[str, Any]


@dataclass(frozen=True)
class UnstableEquilibrium:
    """A rational equilibrium with a checked positive rational eigenpair of its Jacobian."""

    point: tuple[Fraction, ...]
    jacobian: tuple[tuple[Fraction, ...], ...]
    eigenvalue: Fraction
    eigenvector: tuple[Fraction, ...]
    certificate: dict[str, Any]


def stable_at(
    rates: Sequence[Unknown],
    variables: Sequence[Unknown],
    point: Sequence[Number],
    lyapunov: Sequence[Sequence[Number]] | None = None,
) -> StableEquilibrium:
    """Check local asymptotic stability using a supplied or discovered rational Lyapunov matrix.

    Rates must be a square system of dimensionless polynomials. The point must be an exact
    equilibrium. A supplied witness P must be symmetric positive definite, and JᵀP + PJ must be
    negative definite for the exact Jacobian J at that point. If omitted, P is found by solving the
    exact Lyapunov equation JᵀP + PJ = -I. The independent certificate checker repeats each
    calculation.
    """
    names = _variables(variables)
    polynomials = _equations(rates, names)
    place = _point(point, len(names))
    jacobian = tuple(
        tuple(_evaluate(_derivative(poly, variable), place) for variable in range(len(names)))
        for poly in polynomials
    )
    p = (
        _find_lyapunov(jacobian)
        if lyapunov is None
        else _matrix(lyapunov, len(names), "Lyapunov matrix")
    )
    certificate = {
        "polynomials": [_write_polynomial(poly) for poly in polynomials],
        "point": [str(value) for value in place],
        "lyapunov": [[str(value) for value in row] for row in p],
    }
    if not check_stability_certificate(certificate):
        raise ChemError("the equilibrium or Lyapunov conditions failed their independent check")
    return StableEquilibrium(place, jacobian, p, certificate)


def unstable_at(
    rates: Sequence[Unknown],
    variables: Sequence[Unknown],
    point: Sequence[Number],
    eigenvalue: Number,
    eigenvector: Sequence[Number],
) -> UnstableEquilibrium:
    """Check a positive rational eigenpair that proves a polynomial equilibrium unstable.

    The rates must be dimensionless rational polynomials, and the exact rational point must be an
    equilibrium. The supplied positive eigenvalue and nonzero rational eigenvector must satisfy
    `J v = eigenvalue * v` for the exact Jacobian at that point. The independent checker repeats
    the equilibrium and eigenpair calculations.
    """
    names = _variables(variables)
    polynomials = _equations(rates, names)
    place = _point(point, len(names))
    growth = _number(eigenvalue, "the eigenvalue")
    if growth <= 0:
        raise ChemError("the instability witness needs a positive eigenvalue")
    direction = tuple(_number(value, "the eigenvector") for value in eigenvector)
    if len(direction) != len(names):
        raise ChemError("the eigenvector has one coordinate per variable")
    if not any(direction):
        raise ChemError("the instability eigenvector is nonzero")
    if any(_evaluate(poly, place) for poly in polynomials):
        raise ChemError("the point is not an equilibrium")
    jacobian = tuple(
        tuple(_evaluate(_derivative(poly, variable), place) for variable in range(len(names)))
        for poly in polynomials
    )
    certificate = {
        "polynomials": [_write_polynomial(poly) for poly in polynomials],
        "point": [str(value) for value in place],
        "eigenvalue": str(growth),
        "eigenvector": [str(value) for value in direction],
    }
    if not check_instability_certificate(certificate):
        raise ChemError("the equilibrium or positive eigenpair failed its independent check")
    return UnstableEquilibrium(place, jacobian, growth, direction, certificate)


def _routh_hurwitz(jacobian: tuple[tuple[Fraction, ...], ...]) -> RouthHurwitzEvidence:
    """Make exact Routh-Hurwitz evidence for the characteristic polynomial of `jacobian`."""
    coefficients = char_poly(Matrix(jacobian))
    size = len(jacobian)
    hurwitz = [
        [
            coefficients[index] if 0 <= index <= size else Fraction(0)
            for index in (2 * column - row + 1 for column in range(size))
        ]
        for row in range(size)
    ]
    determinants = tuple(
        Fraction(det(Matrix([row[:minor] for row in hurwitz[:minor]])))
        for minor in range(1, size + 1)
    )
    characteristic = tuple(Fraction(coefficient) for coefficient in coefficients[1:])
    certificate = {
        "jacobian": [[str(value) for value in row] for row in jacobian],
        "characteristic": [str(value) for value in characteristic],
        "determinants": [str(value) for value in determinants],
    }
    return RouthHurwitzEvidence(jacobian, characteristic, determinants, certificate)


def _find_lyapunov(
    jacobian: Sequence[Sequence[Fraction]],
) -> tuple[tuple[Fraction, ...], ...]:
    """Solve JᵀP + PJ = -I for symmetric P by exact rational row reduction."""
    size = len(jacobian)
    entries = [(row, column) for row in range(size) for column in range(row, size)]
    columns = {entry: index for index, entry in enumerate(entries)}
    equations: list[list[Fraction]] = []
    for row in range(size):
        for column in range(row, size):
            coefficients = [Fraction(0)] * len(entries)
            for inner in range(size):
                left = (min(inner, column), max(inner, column))
                right = (min(row, inner), max(row, inner))
                coefficients[columns[left]] += jacobian[inner][row]
                coefficients[columns[right]] += jacobian[inner][column]
            equations.append([*coefficients, -Fraction(int(row == column))])
    pivots = _reduce(equations)
    if pivots != list(range(len(entries))):
        raise ChemError("the Lyapunov equation has no unique rational solution")
    values = [equation[-1] for equation in equations]
    matrix = [[Fraction(0) for _ in range(size)] for _ in range(size)]
    for (row, column), value in zip(entries, values, strict=True):
        matrix[row][column] = matrix[column][row] = value
    return tuple(tuple(row) for row in matrix)


def _point(values: Sequence[Number], size: int) -> tuple[Fraction, ...]:
    if len(values) != size:
        raise ChemError("the equilibrium has one coordinate per variable")
    return tuple(_number(value, "equilibrium coordinates") for value in values)


def _matrix(
    rows: Sequence[Sequence[Number]], size: int, what: str
) -> tuple[tuple[Fraction, ...], ...]:
    if len(rows) != size or any(len(row) != size for row in rows):
        raise ChemError(f"{what} is a square matrix of size {size}")
    return tuple(tuple(_number(value, what) for value in row) for row in rows)


def _number(value: object, what: str) -> Fraction:
    if isinstance(value, bool) or not (type(value) is int or isinstance(value, Fraction)):
        raise ChemError(f"{what} are exact rational numbers")
    return Fraction(value)
