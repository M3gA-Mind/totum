"""Vectors and small matrices, written out as the scalar formulas that they stand for.

A vector or a matrix here is a fixed list of numbers or formulas. Every operation on one is worked
out at once, entry by entry, with scalar arithmetic. The dot product conjugates the left entry when
a vector contains exact algebraic values. The cross product uses real entries, and the determinant
uses a cofactor sum. The certificate records operands of symbolic cross products and determinants
when it can record the arithmetic that formed their entries. The independent checker verifies a
rational rank witness from a nonzero minor and independent null vectors. Formula matrices use
scalar claims for a left inverse of the pivot columns and for the normalized null vectors.

The sizes are fixed when a vector is made, and a mismatch is an error. There is no
broadcasting, and no float entry.
"""

from collections.abc import Iterable, Iterator, Sequence
from fractions import Fraction
from functools import reduce
from typing import Any, overload

from totum.errors import ChemError
from totum.numbers.turns import Algebraic
from totum.numbers.units import Quantity
from totum.prover import Scaled, Unknown, _formula

_LARGEST_DETERMINANT = 6
"""A cofactor sum has n! terms. Six is enough for a Jacobian of two bodies, and is still quick."""


def _entry(x: object, *, allow_algebraic: bool = False) -> Any:
    """Check one exact entry, optionally admitting algebraic turns in vectors."""
    allowed = (
        (int, Fraction, Quantity, Unknown, Algebraic)
        if allow_algebraic
        else (
            int,
            Fraction,
            Quantity,
            Unknown,
        )
    )
    if isinstance(x, bool) or not isinstance(x, allowed):
        raise ChemError(
            f"cannot use {x!r} as an entry: it is not an exact number, quantity, or formula"
        )
    if isinstance(x, Quantity) and not _real_value(x):
        raise ChemError(f"cannot use {x!r} as an entry: its value is not a real number")
    return x


def _real_value(q: Quantity) -> bool:
    """Whether a quantity holds a plain rational, and not a complex amplitude inside it."""
    exact = q._exact
    return isinstance(exact, int | Fraction) and not isinstance(exact, bool)


def _real_vector(u: object, action: str) -> Vector:
    """A vector whose every entry is still real, checked again by each operation."""
    if not isinstance(u, Vector):
        raise ChemError(f"{action} takes a vector")
    for x in u.entries:
        _entry(x, allow_algebraic=True)
        if isinstance(x, Algebraic) and not x.is_real:
            raise ChemError(f"{action} takes real vectors; use dot for complex exact vectors")
    return u


def _vector_entries(u: object, action: str) -> tuple[Any, ...]:
    """Validate vector entries and return them, allowing exact algebraic complex values."""
    if not isinstance(u, Vector):
        raise ChemError(f"{action} takes a vector")
    entries = tuple(_entry(value, allow_algebraic=True) for value in u.entries)
    _check_algebraic_mix(entries, action)
    return entries


def _check_algebraic_mix(entries: Sequence[object], action: str) -> None:
    """Keep exact algebraic arithmetic separate from formulas and quantities."""
    if any(isinstance(value, Algebraic) for value in entries) and any(
        isinstance(value, Quantity | Unknown) for value in entries
    ):
        raise ChemError(f"{action} cannot mix exact algebraic values with quantities or formulas")


def _real_matrix(m: object, action: str) -> Matrix:
    """A matrix whose every entry is still real, checked again by each operation."""
    if not isinstance(m, Matrix):
        raise ChemError(f"{action} takes a matrix")
    for row in m.rows:
        for x in row:
            _entry(x)
    return m


def _refuse_float(x: object, what: str) -> None:
    """A float is rounded, so it can scale nothing exactly."""
    if isinstance(x, float | complex):
        raise ChemError(f"{what} is scaled by an exact number, not the float {x!r}: use exact(...)")


def _is_scalar(x: object) -> bool:
    return not isinstance(x, Vector | Matrix) and not isinstance(x, Iterable | str)


def _divided(a: Any, b: Any) -> Any:
    """`a / b`, exactly: Python would round a quotient of two whole numbers to a float."""
    if isinstance(a, int | Fraction) and isinstance(b, int | Fraction):
        return Fraction(a) / Fraction(b)
    return a / b


def _sum(terms: Iterable[Any]) -> Any:
    """The sum of at least one term, without starting from a plain 0 that a unit could refuse."""
    return reduce(lambda a, b: a + b, terms)


class Vector(Scaled):
    """A fixed number of entries. Add, subtract, negate, and scale it; `dot`, `cross` do more."""

    __slots__ = ("entries",)
    kind = "a vector"
    entries: tuple[Any, ...]
    __hash__ = None  # type: ignore[assignment]  # `==` below is a claim, so it cannot be a key.

    def __init__(self, entries: Iterable[object]) -> None:
        """Make a vector from one or more entries. Use `vector(...)`."""
        made = tuple(_entry(x, allow_algebraic=True) for x in entries)
        if not made:
            raise ChemError("a vector needs at least one entry")
        _check_algebraic_mix(made, "a vector")
        object.__setattr__(self, "entries", made)

    def __setattr__(self, name: str, value: object) -> None:
        raise AttributeError("a vector does not change")

    def __len__(self) -> int:
        return len(self.entries)

    def __iter__(self) -> Iterator[Any]:
        return iter(self.entries)

    def __getitem__(self, i: int) -> Any:
        if not isinstance(i, int) or isinstance(i, bool):
            raise ChemError("a vector is indexed by a whole number")
        return self.entries[i]

    def __repr__(self) -> str:
        return "vector(" + ", ".join(str(x) for x in self.entries) + ")"

    def _same_size(self, other: object, action: str) -> Vector:
        if not isinstance(other, Vector):
            raise ChemError(
                f"cannot {action} a vector and {other!r}: {action} a vector only with a vector, "
                "or multiply it by a number to scale it"
            )
        if len(other) != len(self):
            raise ChemError(f"cannot {action} vectors of size {len(self)} and {len(other)}")
        return other

    def __add__(self, other: object) -> Vector:
        o = self._same_size(other, "add")
        left, right = _vector_entries(self, "add"), _vector_entries(o, "add")
        _check_algebraic_mix((*left, *right), "add")
        return Vector(a + b for a, b in zip(self.entries, o.entries, strict=True))

    def __sub__(self, other: object) -> Vector:
        o = self._same_size(other, "subtract")
        left, right = _vector_entries(self, "subtract"), _vector_entries(o, "subtract")
        _check_algebraic_mix((*left, *right), "subtract")
        return Vector(a - b for a, b in zip(self.entries, o.entries, strict=True))

    def __neg__(self) -> Vector:
        _vector_entries(self, "negate")
        return Vector(-a for a in self.entries)

    def __mul__(self, other: object) -> Vector:
        _refuse_float(other, "a vector")
        if not _is_scalar(other):
            raise ChemError("a vector is scaled by a number: use dot(u, v) or cross(u, v)")
        entries = _vector_entries(self, "scale")
        _check_algebraic_mix((*entries, other), "scale")
        return Vector(a * other for a in self.entries)

    def __rmul__(self, other: object) -> Vector:
        return self.__mul__(other)

    def __truediv__(self, other: object) -> Vector:
        if not _is_scalar(other):
            raise ChemError("a vector is divided by a number")
        entries = _vector_entries(self, "divide")
        _check_algebraic_mix((*entries, other), "divide")
        return Vector(_divided(a, other) for a in self.entries)

    def __rtruediv__(self, other: object) -> Vector:
        raise ChemError(f"cannot divide {other} by a vector: a vector is divided by a number")

    def __eq__(self, other: object) -> bool:
        """Whether every entry is equal, as each entry's own `==` decides it."""
        if not isinstance(other, Vector):
            return NotImplemented
        o = self._same_size(other, "compare")
        return all(a == b for a, b in zip(self.entries, o.entries, strict=True))


class Matrix(Scaled):
    """A fixed grid of entries, with a row at a time. Multiply with `@`."""

    __slots__ = ("rows",)
    kind = "a matrix"
    rows: tuple[tuple[Any, ...], ...]
    __hash__ = None  # type: ignore[assignment]

    def __init__(self, rows: Iterable[Iterable[object]]) -> None:
        """Make a matrix from rows of the same size. Use `matrix(...)`."""
        made = tuple(tuple(_entry(x) for x in row) for row in rows)
        if not made or not made[0]:
            raise ChemError("a matrix needs at least one entry")
        if any(len(row) != len(made[0]) for row in made):
            raise ChemError("the rows of a matrix must all have the same size")
        object.__setattr__(self, "rows", made)

    def __setattr__(self, name: str, value: object) -> None:
        raise AttributeError("a matrix does not change")

    @property
    def shape(self) -> tuple[int, int]:
        """The number of rows and of columns."""
        return len(self.rows), len(self.rows[0])

    def __repr__(self) -> str:
        return (
            "matrix(" + ", ".join("[" + ", ".join(str(x) for x in r) + "]" for r in self.rows) + ")"
        )

    def _same_shape(self, other: object, action: str) -> Matrix:
        if not isinstance(other, Matrix):
            raise ChemError(
                f"cannot {action} a matrix and {other!r}: {action} a matrix only with a matrix, "
                "or multiply it by a number to scale it"
            )
        if other.shape != self.shape:
            raise ChemError(f"cannot {action} matrices of shape {self.shape} and {other.shape}")
        return other

    def __add__(self, other: object) -> Matrix:
        o = self._same_shape(other, "add")
        return Matrix(
            [a + b for a, b in zip(r, s, strict=True)]
            for r, s in zip(self.rows, o.rows, strict=True)
        )

    def __sub__(self, other: object) -> Matrix:
        o = self._same_shape(other, "subtract")
        return Matrix(
            [a - b for a, b in zip(r, s, strict=True)]
            for r, s in zip(self.rows, o.rows, strict=True)
        )

    def __neg__(self) -> Matrix:
        return Matrix([-a for a in r] for r in self.rows)

    def __mul__(self, other: object) -> Matrix:
        _refuse_float(other, "a matrix")
        if not _is_scalar(other):
            raise ChemError("a matrix is scaled by a number: multiply matrices with @")
        return Matrix([a * other for a in r] for r in self.rows)

    def __rmul__(self, other: object) -> Matrix:
        return self.__mul__(other)

    def __truediv__(self, other: object) -> Matrix:
        if not _is_scalar(other):
            raise ChemError("a matrix is divided by a number")
        return Matrix([_divided(a, other) for a in r] for r in self.rows)

    def __rtruediv__(self, other: object) -> Matrix:
        raise ChemError(f"cannot divide {other} by a matrix: a matrix is divided by a number")

    @overload
    def __matmul__(self, other: Vector) -> Vector: ...

    @overload
    def __matmul__(self, other: Matrix) -> Matrix: ...

    @overload
    def __matmul__(self, other: object) -> Matrix | Vector: ...

    def __matmul__(self, other: object) -> Matrix | Vector:
        """A matrix times a vector, which is a vector, or times a matrix, which is a matrix."""
        _real_matrix(self, "multiply")
        if isinstance(other, Vector):
            _real_vector(other, "multiply")
        elif isinstance(other, Matrix):
            _real_matrix(other, "multiply")
        if isinstance(other, Vector):
            if len(other) != self.shape[1]:
                raise ChemError(
                    f"cannot multiply a matrix of shape {self.shape} and a vector of {len(other)}"
                )
            return Vector(
                _sum(a * b for a, b in zip(r, other.entries, strict=True)) for r in self.rows
            )
        if isinstance(other, Matrix):
            if other.shape[0] != self.shape[1]:
                raise ChemError(f"cannot multiply matrices of shape {self.shape} and {other.shape}")
            columns = list(zip(*other.rows, strict=True))
            return Matrix(
                [_sum(a * b for a, b in zip(r, c, strict=True)) for c in columns] for r in self.rows
            )
        raise ChemError(f"cannot multiply a matrix and {other!r}")

    def __eq__(self, other: object) -> bool:
        """Whether every entry is equal, as each entry's own `==` decides it."""
        if not isinstance(other, Matrix):
            return NotImplemented
        o = self._same_shape(other, "compare")
        return all(
            a == b
            for r, s in zip(self.rows, o.rows, strict=True)
            for a, b in zip(r, s, strict=True)
        )


def vector(*entries: object) -> Vector:
    """A vector of these entries: `vector(x, y, z)`, or `vector([x, y, z])`."""
    if len(entries) == 1 and isinstance(entries[0], Sequence) and not isinstance(entries[0], str):
        return Vector(entries[0])
    return Vector(entries)


def matrix(*rows: Iterable[object]) -> Matrix:
    """A matrix from its rows: `matrix([a, b], [c, d])`."""
    return Matrix(rows)


def dot(u: Vector, v: Vector) -> Any:
    """The Hermitian dot product for exact algebraic values, and the real dot product otherwise."""
    if not isinstance(u, Vector) or not isinstance(v, Vector):
        raise ChemError("dot takes two vectors")
    u._same_size(v, "take the dot product of")
    left, right = _vector_entries(u, "dot"), _vector_entries(v, "dot")
    algebraic = any(isinstance(value, Algebraic) for value in (*left, *right))
    if algebraic:
        _check_algebraic_mix((*left, *right), "dot")
        return _sum(
            (a.conjugate if isinstance(a, Algebraic) else a) * b
            for a, b in zip(left, right, strict=True)
        )
    _real_vector(u, "dot")
    _real_vector(v, "dot")
    return _sum(a * b for a, b in zip(u.entries, v.entries, strict=True))


def cross(u: Vector, v: Vector) -> Vector:
    """The cross product of two vectors of size 3, and of no other size."""
    if not isinstance(u, Vector) or not isinstance(v, Vector):
        raise ChemError("cross takes two vectors")
    _real_vector(u, "cross")
    _real_vector(v, "cross")
    if len(u) != 3 or len(v) != 3:
        raise ChemError(f"cross is only for vectors of size 3, not {len(u)} and {len(v)}")
    (a, b, c), (d, e, f) = u.entries, v.entries
    entries = (b * f - c * e, c * d - a * f, a * e - b * d)
    exact = all(not isinstance(entry, Quantity) or entry.ball is None for entry in (*u, *v))
    if exact and any(isinstance(entry, Unknown) for entry in entries):
        left = tuple(_formula(entry) for entry in u.entries)
        right = tuple(_formula(entry) for entry in v.entries)
        for axis, entry in enumerate(entries):
            if isinstance(entry, Unknown):
                entry._construction = ("cross", axis, left, right)
    return Vector(entries)


def norm_squared(u: Vector) -> Any:
    """The square of the length: the dot product of a vector with itself."""
    return dot(u, u)


def transpose(m: Matrix) -> Matrix:
    """The rows as columns: `transpose(matrix([a, b], [c, d]))` is `matrix([a, c], [b, d])`."""
    _real_matrix(m, "transpose")
    return Matrix(zip(*m.rows, strict=True))


def _cofactor_sum(rows: tuple[tuple[Any, ...], ...]) -> Any:
    """The determinant by its first row, with the signs alternating."""
    if len(rows) == 1:
        return rows[0][0]
    terms = []
    for j, entry in enumerate(rows[0]):
        rest = tuple(row[:j] + row[j + 1 :] for row in rows[1:])
        part = entry * _cofactor_sum(rest)
        terms.append(part if j % 2 == 0 else -part)
    return _sum(terms)


def det(m: Matrix) -> Any:
    """The determinant of a square matrix of size up to 6, by cofactors along the first row."""
    _real_matrix(m, "det")
    n, columns = m.shape
    if n != columns:
        raise ChemError(f"det is only for square matrices, not {n} by {columns}")
    if n > _LARGEST_DETERMINANT:
        raise ChemError(
            f"det is only for matrices up to {_LARGEST_DETERMINANT} by {_LARGEST_DETERMINANT}"
        )

    value = _cofactor_sum(m.rows)
    if (
        n > 1
        and isinstance(value, Unknown)
        and all(
            not isinstance(entry, Quantity) or entry.ball is None for row in m.rows for entry in row
        )
    ):
        rows = tuple(tuple(_formula(entry) for entry in row) for row in m.rows)
        value._construction = ("det", rows)
    return value

