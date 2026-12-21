"""Exact checks for linear-programming certificates.

A constraint is a pair of coefficients and a bound and means a dot x <= b, with x >= 0.
An optimum certificate gives a feasible point and nonnegative dual weights. An infeasibility
certificate is a nonnegative Farkas ray.
"""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction

from totum.checking.evidence import keep_shown
from totum.prover import Shown
from totum.prover.polynomials import Polynomial, solve_nonnegative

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
    objective: Vector,
    constraints: Sequence[Constraint],
    certificate: OptimumCertificate | None = None,
) -> Fraction:
    """Check an optimum for objective dot x under Ax <= b and x >= 0.

    The primal point and dual multipliers are checked from scratch with rational arithmetic.
    Raises ValueError when a certificate is malformed or false.
    """
    value, _ = _certified_optimum(objective, constraints, certificate)
    return value


def _certified_optimum(
    objective: Vector,
    constraints: Sequence[Constraint],
    certificate: OptimumCertificate | None = None,
) -> tuple[Fraction, OptimumCertificate]:
    """Check the optimum and retain the exact witness for callers that need it."""
    rows, bounds = _read_constraints(constraints, len(objective))
    costs = _vector(objective, len(objective), "objective")
    if certificate is None:
        certificate = _find_optimum(rows, bounds, costs)
        _require(certificate is not None, "no finite optimum certificate was found")
    assert certificate is not None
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
    _keep_program(
        {
            "kind": "optimum",
            "constraints": _written_constraints(rows, bounds),
            "objective": list(map(str, costs)),
            "primal": list(map(str, point)),
            "dual": list(map(str, dual)),
        }
    )
    return primal_value, OptimumCertificate(point, dual)


def infeasible(
    constraints: Sequence[Constraint],
    certificate: FarkasCertificate | None = None,
    variables: int | None = None,
) -> bool:
    """Check a Farkas ray proving Ax <= b, x >= 0 infeasible."""
    if variables is None:
        variables = len(constraints[0][0]) if constraints else 0
    _require(
        type(variables) is int and variables >= 0,
        "the variable count must be nonnegative and whole",
    )
    rows, bounds = _read_constraints(constraints, variables)
    if certificate is None:
        certificate = _find_ray(rows, bounds, variables)
        _require(certificate is not None, "no Farkas ray was found")
    assert certificate is not None
    ray = _vector(certificate.ray, len(rows), "Farkas ray")
    _require(all(value >= 0 for value in ray), "a Farkas weight is negative")
    for column in range(variables):
        weighted = sum(
            (weight * row[column] for weight, row in zip(ray, rows, strict=True)), Fraction()
        )
        _require(weighted >= 0, "the Farkas ray has a negative variable coefficient")
    _require(_dot(ray, bounds) < 0, "the Farkas ray does not contradict the bounds")
    _keep_program(
        {
            "kind": "infeasible",
            "constraints": _written_constraints(rows, bounds),
            "variables": variables,
            "ray": list(map(str, ray)),
        }
    )
    return True


def _keep_program(witness: dict[str, object]) -> None:
    keep_shown(Shown("linear_program", (), linear_program=witness))


def _written_constraints(
    rows: list[tuple[Fraction, ...]], bounds: tuple[Fraction, ...]
) -> list[list[list[str] | str]]:
    return [[list(map(str, row)), str(bound)] for row, bound in zip(rows, bounds, strict=True)]


def _find_optimum(
    rows: list[tuple[Fraction, ...]], bounds: tuple[Fraction, ...], costs: tuple[Fraction, ...]
) -> OptimumCertificate | None:
    """Solve primal and dual slack equations together; zero gap proves both optimal."""
    m, n = len(rows), len(costs)
    vectors: list[list[Fraction]] = []
    # Primal variables and slacks.
    for j in range(n):
        vectors.append([*(rows[i][j] for i in range(m)), *([Fraction(0)] * n), costs[j]])
    for i in range(m):
        vectors.append(
            [*(Fraction(int(k == i)) for k in range(m)), *([Fraction(0)] * n), Fraction(0)]
        )
    # Dual variables and slacks.
    for i in range(m):
        vectors.append([*([Fraction(0)] * m), *(rows[i][j] for j in range(n)), -bounds[i]])
    for j in range(n):
        vectors.append(
            [*([Fraction(0)] * m), *(Fraction(-int(k == j)) for k in range(n)), Fraction(0)]
        )
    columns = _encode(vectors)
    target_values = [*bounds, *costs, Fraction(0)]
    target = _encode([target_values])[0]
    answer = solve_nonnegative(columns, target, [False] * len(columns))
    if answer is None:
        return None
    return OptimumCertificate(answer[:n], answer[n + m : n + 2 * m])


def _find_ray(
    rows: list[tuple[Fraction, ...]], bounds: tuple[Fraction, ...], variables: int
) -> FarkasCertificate | None:
    """Find y >= 0 with A^T y >= 0 and b^T y = -1 by exact feasibility."""
    m = len(rows)
    vectors = [[*(rows[i][j] for j in range(variables)), bounds[i]] for i in range(m)] + [
        [*(Fraction(-int(k == j)) for k in range(variables)), Fraction(0)] for j in range(variables)
    ]
    columns = _encode(vectors)
    target = _encode([[*(Fraction(0) for _ in range(variables)), Fraction(-1)]])[0]
    answer = solve_nonnegative(columns, target, [False] * len(columns))
    return None if answer is None else FarkasCertificate(answer[:m])


def _encode(vectors: Sequence[Sequence[Fraction]]) -> list[Polynomial]:
    result: list[Polynomial] = []
    for vector in vectors:
        polynomial: dict[tuple[tuple[int, int], ...], Fraction] = {}
        for row, value in enumerate(vector):
            if value:
                polynomial[((row, 1),)] = value
        result.append(polynomial)
    return result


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
