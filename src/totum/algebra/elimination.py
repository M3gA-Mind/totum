"""Exact elimination on matrices: inverse, rank, null space, and characteristic polynomial.

These work on the `Matrix` and `Vector` of `vectors.py`. Rational matrices are row reduced
exactly. A formula matrix has its inverse, rank, and null vectors proved by ordinary scalar
claims in the current proof context. `rank_certificate` writes an exact rank witness (a nonzero
minor and independent null vectors) that `certificates/` checks again without this code.
"""

from fractions import Fraction
from typing import Any

from totum.algebra.vectors import (
    _LARGEST_DETERMINANT,
    Matrix,
    Vector,
    _cofactor_sum,
    _divided,
    _real_matrix,
    _sum,
    transpose,
)
from totum.certificates import check_rank_certificate
from totum.certificates.rational import _determinant as _rational_determinant
from totum.checking.evidence import STATED_ONLY, keep_shown, stating
from totum.chemistry.solver import _reduce as _row_reduce
from totum.errors import ChemError
from totum.prover import Proof, Shown, Unknown, _formula
from totum.prover.motion import MatrixRank


def _exact_rows(m: object, action: str, *, formulas: bool = False) -> list[list[Any]]:
    """Copy a matrix whose entries form a field for exact row reduction."""
    made = _real_matrix(m, action)
    allowed = (int, Fraction, Unknown) if formulas else (int, Fraction)
    if any(isinstance(x, bool) or not isinstance(x, allowed) for row in made.rows for x in row):
        entries = "exact numbers or formulas" if formulas else "exact rational numbers"
        raise ChemError(f"{action} takes a matrix of {entries}")
    return [[Fraction(x) if isinstance(x, int) else x for x in row] for row in made.rows]


def _square_rows(m: object, action: str, *, formulas: bool = False) -> list[list[Any]]:
    """Validate and copy a square matrix for an exact linear algebra operation."""
    rows = _exact_rows(m, action, formulas=formulas)
    if len(rows) != len(rows[0]):
        raise ChemError(f"{action} is only for square matrices, not {len(rows)} by {len(rows[0])}")
    return rows


def _rational_reduction(
    m: Matrix, action: str
) -> tuple[list[list[Fraction]], list[list[Fraction]], list[int]]:
    """Return the source rows, exact reduced rows, and pivot columns of a rational matrix."""
    original = _exact_rows(m, action)
    reduced = [row[:] for row in original]
    pivots = _row_reduce(reduced)
    return original, reduced, pivots


def inverse(m: Matrix) -> Matrix:
    """The inverse of an exact rational or symbolic matrix.

    Rational entries use exact row reduction. Formula entries use the adjugate divided by the
    determinant, so the current proof context must establish that determinant is nonzero. The
    identity is still proved entry by entry as ordinary scalar claims; no pivot choices are made.
    """
    rows = _square_rows(m, "inverse", formulas=True)
    size = len(rows)
    if any(isinstance(x, Unknown) for row in rows for x in row):
        # The cofactor formula avoids choosing a pivot whose value may depend on unknowns. Scalar
        # division itself refuses a denominator that has not been shown nonzero in this context.
        if size > _LARGEST_DETERMINANT:
            raise ChemError(
                f"inverse of a formula matrix is only for matrices up to "
                f"{_LARGEST_DETERMINANT} by {_LARGEST_DETERMINANT}"
            )
        determinant = _cofactor_sum(tuple(tuple(row) for row in rows))
        reciprocal = _divided(1, determinant)
        cofactors = []
        for row_index in range(size):
            made_row = []
            for column_index in range(size):
                minor = tuple(
                    tuple(value for j, value in enumerate(row) if j != row_index)
                    for i, row in enumerate(rows)
                    if i != column_index
                )
                cofactor = 1 if size == 1 else _cofactor_sum(minor)
                made_row.append(cofactor if (row_index + column_index) % 2 == 0 else -cofactor)
            cofactors.append(made_row)
        return Matrix([[value * reciprocal for value in row] for row in cofactors])

    augmented = [row + [Fraction(i == j) for j in range(size)] for i, row in enumerate(rows)]
    pivots = _row_reduce(augmented)
    if pivots[:size] != list(range(size)):
        raise ChemError("inverse is only for nonsingular matrices")
    found = Matrix(row[size:] for row in augmented)
    identity = Matrix([[int(i == j) for j in range(size)] for i in range(size)])
    if m @ found != identity or found @ m != identity:
        raise AssertionError("exact row reduction produced an incorrect matrix inverse")
    return found


def _null_vectors(
    rows: list[list[Any]], pivots: list[int], free: list[int], columns: int
) -> list[list[Any]]:
    """Set one free coordinate to one and solve for the pivot coordinates."""
    vectors = []
    for column in free:
        values: list[Any] = [Fraction(0)] * columns
        values[column] = Fraction(1)
        for row, pivot in enumerate(pivots):
            values[pivot] = -rows[row][column]
        vectors.append(values)
    return vectors


def _known_nonzero(value: Any) -> bool:
    """Choose a pivot only if it is nonzero throughout the current proof context."""
    return (value != 0).holds() if isinstance(value, Unknown) else value != 0


def _rank_and_basis(
    m: Matrix, action: str, *, basis_needed: bool = True
) -> tuple[int, tuple[Vector, ...]]:
    """Find pivots and a normalized kernel, checking formula results by multiplication."""
    rows = _exact_rows(m, action, formulas=True)
    height, width = m.shape
    symbolic = any(isinstance(x, Unknown) for row in rows for x in row)
    if symbolic:
        if stating():
            raise ChemError(STATED_ONLY)
        # The right block records the linear combinations that give the pivot rows.
        reduced = [row + [Fraction(i == j) for j in range(height)] for i, row in enumerate(rows)]
        pivots = _row_reduce(reduced, columns=width, nonzero=_known_nonzero)
    else:
        reduced = rows
        pivots = _row_reduce(reduced)
        if not basis_needed:
            return len(pivots), ()

    free = [column for column in range(width) if column not in pivots]
    basis = tuple(Vector(values) for values in _null_vectors(reduced, pivots, free, width))
    if symbolic:
        _prove_rank(m, action, reduced, pivots, basis)
    return len(pivots), basis


def _rank_formula(value: object) -> Unknown:
    """Put exact rational entries and formulas in the same scalar representation."""
    result = _formula(value)
    assert result is not None
    return result


def _prove_rank(
    m: Matrix,
    action: str,
    reduced: list[list[Any]],
    pivots: list[int],
    basis: tuple[Vector, ...],
) -> None:
    """Prove the two product identities and keep their operands for independent replay."""
    _, width = m.shape
    inverse_rows = tuple(tuple(row[width:]) for row in reduced[: len(pivots)])
    gaps: list[Unknown] = []
    if pivots:
        pivot_columns = Matrix([row[j] for j in pivots] for row in m.rows)
        product = Matrix(inverse_rows) @ pivot_columns
        gaps.extend(
            _rank_formula(value) - int(i == j)
            for i, row in enumerate(product.rows)
            for j, value in enumerate(row)
        )
    gaps.extend(_rank_formula(entry) for v in basis for entry in m @ v)
    proofs: list[Proof] = []
    for gap in gaps:
        claim = gap == 0
        proof = claim.proof()
        if proof is None:
            raise ChemError(
                f"{action} cannot certify a fixed rank and kernel basis here; "
                "give conditions on the entries in a with given(...) block"
            )
        proofs.append(proof)
    keep_shown(
        Shown(
            "numbers",
            proofs[0].given,
            tuple(proof.claim for proof in proofs),
            proofs=tuple(proofs),
            matrix_rank=MatrixRank(
                tuple(tuple(map(_rank_formula, row)) for row in m.rows),
                tuple(pivots),
                tuple(tuple(map(_rank_formula, row)) for row in inverse_rows),
                tuple(tuple(map(_rank_formula, v)) for v in basis),
            ),
        )
    )


def rank(m: Matrix) -> int:
    """The rank of an exact matrix, if the current givens suffice to certify it."""
    return _rank_and_basis(m, "rank", basis_needed=False)[0]


def null_space(m: Matrix) -> tuple[Vector, ...]:
    """A normalized null basis of an exact matrix, valid throughout the current givens."""
    return _rank_and_basis(m, "null_space")[1]


def rank_certificate(m: Matrix) -> dict[str, Any]:
    """Write an exact rational rank certificate from a minor and a normalized null basis.

    Certificates are limited to 32 by 32 matrices. The independent checker verifies both rank
    bounds from the written data, using rational elimination to check the minor.
    """
    sized = _real_matrix(m, "rank_certificate")
    row_count, column_count = sized.shape
    if row_count > 32 or column_count > 32:
        raise ChemError("rank_certificate is only for matrices up to 32 by 32")
    original, reduced, pivots = _rational_reduction(m, "rank_certificate")
    rank = len(pivots)
    free_columns = [column for column in range(column_count) if column not in pivots]
    null_vectors = _null_vectors(reduced, pivots, free_columns, column_count)
    if rank:
        rows_by_pivot_column = [
            [original[row][column] for row in range(row_count)] for column in pivots
        ]
        minor_rows = _row_reduce(rows_by_pivot_column)
        minor_columns = pivots
        minor = [[original[row][column] for column in minor_columns] for row in minor_rows]
        if not _rational_determinant(minor):
            raise AssertionError("exact row reduction did not find a nonzero rank minor")
    else:
        minor_rows = []
        minor_columns = []
    certificate = {
        "kind": "rational_matrix_rank",
        "matrix": [[str(value) for value in row] for row in original],
        "rank": rank,
        "minor_rows": minor_rows,
        "minor_columns": minor_columns,
        "null_vectors": [[str(value) for value in vector] for vector in null_vectors],
        "free_columns": free_columns,
    }
    if not check_rank_certificate(certificate):
        raise AssertionError("the exact rank certificate failed its independent check")
    return certificate


def left_kernel(m: Matrix) -> tuple[Vector, ...]:
    """A basis of vectors `w` with `transpose(m) @ w == 0` throughout the current givens."""
    _real_matrix(m, "left_kernel")
    return _rank_and_basis(transpose(m), "left_kernel")[1]


def char_poly(m: Matrix) -> tuple[Any, ...]:
    """The characteristic polynomial coefficients, highest degree first.

    For a square matrix of exact numbers or formulas, return coefficients of
    `x**n + c[1]*x**(n-1) + ... + c[n]`. The divisions in the Faddeev-LeVerrier recurrence are
    by positive whole numbers, so exact scalar formulas stay exact. Quantities are refused because
    powers of a dimensioned matrix cannot be added in that recurrence.
    """
    rows = _square_rows(m, "char_poly", formulas=True)
    size = len(rows)
    matrix_rows = Matrix(rows)
    identity = Matrix([[int(i == j) for j in range(size)] for i in range(size)])
    power = identity
    coefficients: list[Any] = [1]
    for k in range(1, size + 1):
        product = matrix_rows @ power
        trace = _sum(product.rows[i][i] for i in range(size))
        coefficient = _divided(-trace, k)
        coefficients.append(coefficient)
        power = product + identity * coefficient
    return tuple(coefficients)
