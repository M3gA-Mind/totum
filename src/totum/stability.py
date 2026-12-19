"""Exact Lyapunov certificates for local stability of polynomial equilibria."""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from totum.box_roots import _derivative, _equations, _evaluate, _variables, _write_polynomial
from totum.certificates import check_stability_certificate as check_stability_certificate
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


def stable_at(
    rates: Sequence[Unknown],
    variables: Sequence[Unknown],
    point: Sequence[Number],
    lyapunov: Sequence[Sequence[Number]],
) -> StableEquilibrium:
    """Check local asymptotic stability using a supplied rational Lyapunov matrix.

    Rates must be a square system of dimensionless polynomials. The point must be an exact
    equilibrium. The witness P must be symmetric positive definite, and JᵀP + PJ must be negative
    definite for the exact Jacobian J at that point. The independent certificate checker repeats
    each calculation.
    """
    names = _variables(variables)
    polynomials = _equations(rates, names)
    place = _point(point, len(names))
    p = _matrix(lyapunov, len(names), "Lyapunov matrix")
    jacobian = tuple(
        tuple(_evaluate(_derivative(poly, variable), place) for variable in range(len(names)))
        for poly in polynomials
    )
    certificate = {
        "polynomials": [_write_polynomial(poly) for poly in polynomials],
        "point": [str(value) for value in place],
        "lyapunov": [[str(value) for value in row] for row in p],
    }
    if not check_stability_certificate(certificate):
        raise ChemError("the equilibrium or Lyapunov conditions failed their independent check")
    return StableEquilibrium(place, jacobian, p, certificate)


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
