"""Exact checks for linear-programming certificates.

A constraint is a pair of coefficients and a bound and means a dot x <= b, with x >= 0.
An optimum certificate gives a feasible point and nonnegative dual weights. An infeasibility
certificate is a nonnegative Farkas ray.
"""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction

Number = Fraction | int
Vector = Sequence[Number]
Constraint = tuple[Vector, Number]


@dataclass(frozen=True)
class OptimumCertificate:
    """A primal point and dual weights that prove a maximum exactly."""

    point: Vector
    dual: Vector


@dataclass(frozen=True)
class FarkasCertificate:
    """Nonnegative weights proving that inequalities have no feasible point."""

    ray: Vector


def optimum(
    objective: Vector, constraints: Sequence[Constraint], certificate: OptimumCertificate
) -> Fraction:
    """Check an optimum for objective dot x under Ax <= b and x >= 0.

    The primal point and dual multipliers are checked from scratch with rational arithmetic.
    Raises ValueError when a certificate is malformed or false.
    """
    rows, bounds = _read_constraints(constraints, len(objective))
    costs = _vector(objective, len(objective), "objective")
    point = _vector(certificate.point, len(costs), "primal point")
    dual = _vector(certificate.dual, len(rows), "dual weights")
    _require(all(value >= 0 for value in point), "the primal point has a negative coordinate")
    _require(all(value >= 0 for value in dual), "a dual weight is negative")
    for row, bound in zip(rows, bounds, strict=True):
        _require(_dot(row, point) <= bound, "the primal point violates a constraint")
    for column, cost in enumerate(costs):
        weighted = sum(
            (weight * row[column] for weight, row in zip(dual, rows, strict=True)), Fraction()
        )
        _require(weighted >= cost, "the dual weights do not bound the objective")
    primal_value = _dot(costs, point)
    _require(primal_value == _dot(dual, bounds), "the primal and dual values differ")
    return primal_value


def infeasible(
    constraints: Sequence[Constraint], certificate: FarkasCertificate, variables: int
) -> bool:
    """Check a Farkas ray proving Ax <= b, x >= 0 infeasible."""
    rows, bounds = _read_constraints(constraints, variables)
    ray = _vector(certificate.ray, len(rows), "Farkas ray")
    _require(all(value >= 0 for value in ray), "a Farkas weight is negative")
    for column in range(variables):
        weighted = sum(
            (weight * row[column] for weight, row in zip(ray, rows, strict=True)), Fraction()
        )
        _require(weighted >= 0, "the Farkas ray has a negative variable coefficient")
    _require(_dot(ray, bounds) < 0, "the Farkas ray does not contradict the bounds")
    return True


def _read_constraints(
    constraints: Sequence[Constraint], variables: int
) -> tuple[list[tuple[Fraction, ...]], tuple[Fraction, ...]]:
    rows: list[tuple[Fraction, ...]] = []
    bounds: list[Fraction] = []
    for coefficients, bound in constraints:
        rows.append(_vector(coefficients, variables, "constraint coefficients"))
        bounds.append(_number(bound, "constraint bound"))
    return rows, tuple(bounds)


def _vector(values: Vector, length: int, what: str) -> tuple[Fraction, ...]:
    _require(len(values) == length, f"{what} has the wrong length")
    return tuple(_number(value, what) for value in values)


def _number(value: Number, what: str) -> Fraction:
    _require(type(value) is int or isinstance(value, Fraction), f"{what} is not exact")
    return Fraction(value)


def _dot(left: Vector, right: Vector) -> Fraction:
    return sum((Fraction(a) * Fraction(b) for a, b in zip(left, right, strict=True)), Fraction())


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)
