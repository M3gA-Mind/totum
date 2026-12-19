"""Exact and rigorously bounded matrix exponentials for small rational linear systems."""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from math import factorial
from typing import Any

from totum.certificates import (
    check_exponential_certificate as check_exponential_certificate,
)
from totum.certificates import (
    check_linear_motion_certificate as check_linear_motion_certificate,
)
from totum.errors import ChemError
from totum.vectors import Matrix, Vector, matrix, vector

Number = int | Fraction
_MAX_SIZE = 6
_MAX_DEGREE = 64


@dataclass(frozen=True)
class MatrixExponential:
    """A matrix exponential value with an exact error bound in the infinity norm."""

    value: Matrix
    error_bound: Fraction
    exact: bool
    certificate: dict[str, Any]


@dataclass(frozen=True)
class MotionState:
    """A linear motion's state and a per-coordinate absolute error bound."""

    values: tuple[Fraction, ...]
    error_bound: Fraction
    certificate: dict[str, Any]


@dataclass(frozen=True)
class LinearMotion:
    """The solution of x' = A x from one exact initial vector."""

    generator: Matrix
    initial: tuple[Fraction, ...]

    def at(self, time: Number, degree: int | None = None) -> MotionState:
        """Return the state at an exact time, with a checked Taylor remainder if needed."""
        exponential = expm(self.generator, time, degree)
        state = exponential.value @ vector(self.initial)
        assert isinstance(state, Vector)
        size = max((abs(value) for value in self.initial), default=Fraction(0))
        values = tuple(Fraction(value) for value in state.entries)
        error = size * exponential.error_bound
        certificate = {
            "exponential": exponential.certificate,
            "initial": [str(value) for value in self.initial],
            "values": [str(value) for value in values],
            "error_bound": str(error),
        }
        if not check_linear_motion_certificate(certificate):
            raise ChemError("the linear motion failed its independent certificate check")
        return MotionState(
            values,
            error,
            certificate,
        )


def expm(
    generator: Matrix | Sequence[Sequence[Number]],
    time: Number,
    degree: int | None = None,
) -> MatrixExponential:
    """Compute `exp(generator * time)` exactly when nilpotent, otherwise with a proved bound.

    A bounded Taylor result is available only when the induced infinity norm satisfies
    `||generator|| * |time| < 1`. Its tail bound uses `exp(z) <= 1 / (1-z)` for `0 <= z < 1`.
    The series degree is at most 64 and the matrix size at most six.
    """
    rows = _rational_matrix(generator.rows if isinstance(generator, Matrix) else generator)
    at = _number(time, "time")
    nilpotent_degree = _nilpotent_degree(rows)
    if at == 0:
        selected_degree, exact = 0, True
    elif degree is None:
        if nilpotent_degree is None:
            raise ChemError("a nonnilpotent matrix exponential needs a Taylor degree")
        selected_degree, exact = nilpotent_degree, True
    else:
        selected_degree = _degree(degree)
        exact = nilpotent_degree is not None and selected_degree >= nilpotent_degree
    if selected_degree < 0:
        raise ChemError("an exponential degree is a whole number from 0 to 64")
    value = _taylor(rows, at, selected_degree)
    norm = max(
        (sum((abs(number) for number in row), Fraction()) for row in rows), default=Fraction(0)
    )
    z = norm * abs(at)
    error = Fraction(0)
    if not exact:
        if z >= 1:
            raise ChemError("a bounded Taylor exponential needs ||A||∞ times |time| below one")
        error = z ** (selected_degree + 1) / (factorial(selected_degree + 1) * (1 - z))
    certificate = {
        "generator": [[str(number) for number in row] for row in rows],
        "time": str(at),
        "degree": selected_degree,
        "value": [[str(number) for number in row] for row in value],
        "exact": exact,
        "error_bound": str(error),
    }
    if not check_exponential_certificate(certificate):
        raise ChemError("the matrix exponential failed its independent certificate check")
    return MatrixExponential(matrix(*value), error, exact, certificate)


def linear_motion(
    generator: Matrix | Sequence[Sequence[Number]], initial: Sequence[Number]
) -> LinearMotion:
    """Make a linear motion `x' = A x` from an exact rational generator and initial state."""
    rows = _rational_matrix(generator.rows if isinstance(generator, Matrix) else generator)
    start = _rational_vector(initial, len(rows), "initial state")
    return LinearMotion(matrix(*rows), start)


def _degree(value: object) -> int:
    if type(value) is not int or not 0 <= value <= _MAX_DEGREE:
        raise ChemError(f"a Taylor degree is a whole number from 0 to {_MAX_DEGREE}")
    return value


def _number(value: object, what: str) -> Fraction:
    if isinstance(value, bool) or not (type(value) is int or isinstance(value, Fraction)):
        raise ChemError(f"{what} is an exact rational number")
    return Fraction(value)


def _rational_vector(values: Sequence[Number], size: int, what: str) -> tuple[Fraction, ...]:
    if len(values) != size:
        raise ChemError(f"{what} has one entry per matrix row")
    return tuple(_number(value, what) for value in values)


def _rational_matrix(rows: Sequence[Sequence[Number]]) -> tuple[tuple[Fraction, ...], ...]:
    size = len(rows)
    if not 1 <= size <= _MAX_SIZE or any(len(row) != size for row in rows):
        raise ChemError(f"a linear system has a square matrix of size 1 to {_MAX_SIZE}")
    return tuple(tuple(_number(value, "matrix entries") for value in row) for row in rows)


def _zero(rows: Sequence[Sequence[Fraction]]) -> bool:
    return all(value == 0 for row in rows for value in row)


def _nilpotent_degree(rows: Sequence[Sequence[Fraction]]) -> int | None:
    power = _identity(len(rows))
    for degree in range(1, _MAX_DEGREE + 2):
        power = _multiply(power, rows)
        if _zero(power):
            return degree - 1
    return None


def _identity(size: int) -> tuple[tuple[Fraction, ...], ...]:
    return tuple(tuple(Fraction(int(i == j)) for j in range(size)) for i in range(size))


def _multiply(
    left: Sequence[Sequence[Fraction]], right: Sequence[Sequence[Fraction]]
) -> tuple[tuple[Fraction, ...], ...]:
    size = len(left)
    return tuple(
        tuple(sum((left[i][k] * right[k][j] for k in range(size)), Fraction()) for j in range(size))
        for i in range(size)
    )


def _taylor(
    rows: Sequence[Sequence[Fraction]], time: Fraction, degree: int
) -> tuple[tuple[Fraction, ...], ...]:
    size = len(rows)
    total = [list(row) for row in _identity(size)]
    term = _identity(size)
    for order in range(1, degree + 1):
        term = tuple(tuple(time * value / order for value in row) for row in _multiply(term, rows))
        total = [[total[i][j] + term[i][j] for j in range(size)] for i in range(size)]
    return tuple(tuple(row) for row in total)
