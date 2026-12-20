"""Exact Krawczyk witnesses for roots of finite systems of polynomials.

`root_in` proves that a polynomial system has exactly one root in a rational box, and gives the
root as symbolic coordinates. `certificates.py` checks the witness again with whole numbers.
The polynomial reading helpers here are shared by `hopf`, `periodic`, `stability`, and `shells`.
"""

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from typing import Any

from totum.certificates import check_krawczyk_certificate as check_krawczyk_certificate
from totum.errors import ChemError
from totum.prover import _PLAIN, Unknown, _BoxRoot, _is_ordinary_name, _itself, _named, _names

Interval = tuple[Fraction, Fraction]
Monomial = tuple[tuple[int, int], ...]
Polynomial = Mapping[Monomial, Fraction]
_MAX_DIMENSION = 6


@dataclass(frozen=True)
class RootBox:
    """A certified box with exact symbolic coordinates in the supplied variable order."""

    bounds: tuple[Interval, ...]
    certificate: dict[str, Any]
    coordinates: tuple[Unknown, ...]


def root_in(
    equations: Sequence[Unknown],
    variables: Sequence[Unknown],
    box: Sequence[Sequence[int | Fraction]],
) -> RootBox:
    """Prove a unique root in a rational box by finding and checking a Krawczyk witness.

    Equations must be rational polynomials in exactly the listed dimensionless variables. A
    rational rescaling of the inverse Jacobian at the box midpoint is the preconditioner.
    Use the returned `coordinates` in formulas and proofs. Failure to find a strict Krawczyk
    inclusion raises `ChemError`.
    """
    names = _variables(variables)
    polynomials = _equations(equations, names)
    bounds = _box(box, len(names))
    center = tuple((low + high) / 2 for low, high in bounds)
    jacobian = [
        [_evaluate(_derivative(poly, column), center) for column in range(len(names))]
        for poly in polynomials
    ]
    try:
        preconditioner = _inverse(jacobian)
    except ArithmeticError as error:
        raise ChemError("the Jacobian at the box center is singular") from error
    for power in range(12):
        scale = Fraction(1, 2**power)
        candidate = tuple(tuple(scale * value for value in row) for row in preconditioner)
        certificate = {
            "polynomials": [_write_polynomial(poly) for poly in polynomials],
            "box": [[str(low), str(high)] for low, high in bounds],
            "preconditioner": [[str(value) for value in row] for row in candidate],
        }
        if check_krawczyk_certificate(certificate):
            coordinates = tuple(_named(f"root of {_names[n].text}", _PLAIN) for n in names)
            numbers = tuple(name.number for name in coordinates)
            equations_at_root = tuple(
                {
                    tuple((numbers[i], power) for i, power in term): value
                    for term, value in poly.items()
                }
                for poly in polynomials
            )
            root = _BoxRoot(json.dumps(certificate), numbers, equations_at_root, bounds)
            for name in coordinates:
                name.box_root = root
            return RootBox(bounds, certificate, tuple(_itself(name) for name in coordinates))
    raise ChemError("no scaled Jacobian inverse gives a strict Krawczyk inclusion")


def _times(interval: Interval, number: Fraction) -> Interval:
    ends = interval[0] * number, interval[1] * number
    return min(ends), max(ends)


def _newton_image(
    box: Sequence[Interval],
    values: Sequence[Interval],
    jacobian: Sequence[Sequence[Interval]],
    inverse: Sequence[Sequence[Fraction]],
) -> list[Interval]:
    """Enclose the Krawczyk image of a box from enclosed midpoint values and Jacobian entries.

    Row i is `c_i - sum_j P_ij f_j + sum_j (delta_ij - sum_k P_ik J_kj) (x_j - c_j)`, where `c` is
    the midpoint, `P` the preconditioner, `f` the enclosed value there, and `J` the enclosed
    Jacobian over the whole box. Every interval operation uses exact rationals and rounds outward.
    This stands apart from the checker in `certificates.py`: a test compares them.
    """
    centers = [(low + high) / 2 for low, high in box]
    rows: list[Interval] = []
    for i, center in enumerate(centers):
        low = high = center
        for j, value in enumerate(values):
            step = _times(value, -inverse[i][j])
            low, high = low + step[0], high + step[1]
        for j, (x_low, x_high) in enumerate(box):
            # The interval of delta_ij - sum_k P_ik J_kj.
            gain_low = gain_high = Fraction(int(i == j))
            for k in range(len(box)):
                part = _times(jacobian[k][j], inverse[i][k])
                gain_low, gain_high = gain_low - part[1], gain_high - part[0]
            reach = [
                gain * offset
                for gain in (gain_low, gain_high)
                for offset in (x_low - centers[j], x_high - centers[j])
            ]
            low, high = low + min(reach), high + max(reach)
        rows.append((low, high))
    return rows


def _enclosed_root(
    box: tuple[Interval, Interval],
    values: tuple[Interval, Interval],
    jacobian: tuple[tuple[Interval, Interval], tuple[Interval, Interval]],
    inverse: tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]],
) -> tuple[Interval, Interval]:
    """Check inclusion for a differentiable two-coordinate system with enclosed data.

    The caller bounds the midpoint value and the Jacobian over the whole box.
    The exact interval image calculation is the same as for a polynomial witness.
    """
    (a, b), (c, d) = inverse
    if a * d == b * c:
        raise ChemError("cannot certify exactly one simple pole in the wave number box")
    first, second = _newton_image(box, values, jacobian, inverse)
    image = first, second
    if any(high < a or b < low for (a, b), (low, high) in zip(box, image, strict=True)):
        raise ChemError("the wave number box contains no pole")
    if not all(a < low <= high < b for (a, b), (low, high) in zip(box, image, strict=True)):
        raise ChemError("cannot certify exactly one simple pole in the wave number box")
    return image


def _variables(variables: Sequence[Unknown]) -> tuple[int, ...]:
    if not 1 <= len(variables) <= _MAX_DIMENSION or len(variables) != len(set(map(id, variables))):
        raise ChemError(f"a root box has 1 to {_MAX_DIMENSION} distinct variables")
    numbers = []
    for variable in variables:
        if not isinstance(variable, Unknown) or variable.dimension != _PLAIN or variable.below:
            raise ChemError("each root variable is a plain dimensionless unknown")
        terms = dict(variable.top)
        if len(terms) != 1:
            raise ChemError("a root variable is one plain unknown")
        monomial, coefficient = next(iter(terms.items()))
        if len(monomial) != 1 or monomial[0][1] != 1 or coefficient != 1:
            raise ChemError("a root variable is one plain unknown")
        number = monomial[0][0]
        if not _is_ordinary_name(_names[number]):
            raise ChemError("each root variable is a plain dimensionless unknown")
        numbers.append(number)
    if len(set(numbers)) != len(numbers):
        raise ChemError("each root variable is distinct")
    return tuple(numbers)


def _equations(equations: Sequence[Unknown], names: Sequence[int]) -> tuple[Polynomial, ...]:
    if len(equations) != len(names):
        raise ChemError("a square root system has one equation per variable")
    return _polynomial_system(equations, names, "root equation")


def _polynomial_system(
    equations: Sequence[Unknown], names: Sequence[int], what: str
) -> tuple[Polynomial, ...]:
    indices = {name: index for index, name in enumerate(names)}
    result = []
    for equation in equations:
        if (
            not isinstance(equation, Unknown)
            or equation.dimension != _PLAIN
            or equation.below
            or equation.needs
        ):
            raise ChemError(f"each {what} is a dimensionless polynomial")
        poly = dict(equation.top)
        if any(power > 64 for monomial in poly for _, power in monomial):
            raise ChemError(f"{what}s have powers no higher than 64")
        if any(name not in names for monomial in poly for name, _ in monomial):
            raise ChemError(f"{what}s use only the listed variables")
        result.append(
            {
                tuple(sorted((indices[name], power) for name, power in monomial)): coefficient
                for monomial, coefficient in poly.items()
            }
        )
    return tuple(result)


def _box(value: Sequence[Sequence[int | Fraction]], size: int) -> tuple[Interval, ...]:
    if len(value) != size:
        raise ChemError("the root box has one interval per variable")
    result = []
    for ends in value:
        if len(ends) != 2:
            raise ChemError("each root interval has two ends")
        low, high = (_number(end) for end in ends)
        if low >= high:
            raise ChemError("each root interval has its lower end before its upper end")
        result.append((low, high))
    return tuple(result)


def _number(value: object) -> Fraction:
    if isinstance(value, bool) or not (type(value) is int or isinstance(value, Fraction)):
        raise ChemError("a root box uses exact rational ends")
    return Fraction(value)


def _derivative(poly: Polynomial, variable: int) -> dict[tuple[tuple[int, int], ...], Fraction]:
    result = {}
    for monomial, coefficient in poly.items():
        powers = dict(monomial)
        power = powers.get(variable, 0)
        if power:
            powers[variable] = power - 1
            rest = tuple(sorted((name, exponent) for name, exponent in powers.items() if exponent))
            result[rest] = coefficient * power
    return result


def _evaluate(poly: Polynomial, point: Sequence[Fraction]) -> Fraction:
    total = Fraction(0)
    for monomial, coefficient in poly.items():
        term = coefficient
        for variable, power in monomial:
            term *= point[variable] ** power
        total += term
    return total


def _inverse(rows: Sequence[Sequence[Fraction]]) -> tuple[tuple[Fraction, ...], ...]:
    size = len(rows)
    work = [list(row) + [Fraction(int(i == j)) for j in range(size)] for i, row in enumerate(rows)]
    for column in range(size):
        pivot = next((row for row in range(column, size) if work[row][column]), None)
        if pivot is None:
            raise ArithmeticError("singular matrix")
        work[column], work[pivot] = work[pivot], work[column]
        scale = work[column][column]
        work[column] = [value / scale for value in work[column]]
        for row in range(size):
            if row != column:
                scale = work[row][column]
                work[row] = [a - scale * b for a, b in zip(work[row], work[column], strict=True)]
    return tuple(tuple(row[size:]) for row in work)


def _write_polynomial(poly: Polynomial) -> list[list[Any]]:
    return [
        [str(coefficient), [[name, power] for name, power in monomial]]
        for monomial, coefficient in sorted(poly.items())
    ]
