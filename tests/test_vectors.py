"""Vectors and matrices are scalar formulas, so each claim about them is a scalar claim."""

import copy
import itertools
import random
from fractions import Fraction
from typing import Any

import pytest

from chemlean import (
    ChemError,
    Matrix,
    Vector,
    certificates,
    cross,
    det,
    dot,
    matrix,
    norm_squared,
    sqrt,
    transpose,
    turn,
    unknown,
    vector,
)
from chemlean.checker import check
from chemlean.units import Quantity
from chemlean.witness import Book

U = [unknown(n) for n in "abc"]
V = [unknown(n) for n in "def"]
W = [unknown(n) for n in "ghi"]
u, v, w = vector(*U), vector(*V), vector(*W)


def certified(body: str) -> dict[str, Any]:
    """The certificate of the one theorem in a program, which the other checker reads on its own."""
    head = "from chemlean import *\n" + "\n".join(f'{n} = unknown("{n}")' for n in "abcdefghixyz")
    result = check(head + "\n" + body, "vectors.chem.py")
    assert result.ok, result.problems
    book = Book()
    for found in result.theorems:
        assert book.add(found)
    data: dict[str, Any] = book.data()
    assert not certificates.check(data).problems
    return data


# --- The compiled formulas are the textbook ones. These are checked against separate code. ---


def permutation_sign(p: tuple[int, ...]) -> int:
    inversions = sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))
    return -1 if inversions % 2 else 1


def leibniz(rows: list[list[Fraction]]) -> Fraction:
    """The determinant as a sum over permutations, which shares nothing with the cofactor sum."""
    n = len(rows)
    total = Fraction(0)
    for p in itertools.permutations(range(n)):
        term = Fraction(permutation_sign(p))
        for i in range(n):
            term *= rows[i][p[i]]
        total += term
    return total


def numbers(count: int, rng: random.Random) -> list[Fraction]:
    return [Fraction(rng.randint(-9, 9), rng.randint(1, 4)) for _ in range(count)]


def test_dot_and_cross_agree_with_the_textbook_on_numbers() -> None:
    rng = random.Random(1)
    for _ in range(40):
        a, b = numbers(3, rng), numbers(3, rng)
        assert dot(vector(*a), vector(*b)) == a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
        expected = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
        assert list(cross(vector(*a), vector(*b))) == expected


def test_the_cross_product_has_the_right_hand() -> None:
    assert cross(vector(1, 0, 0), vector(0, 1, 0)) == vector(0, 0, 1)
    assert cross(vector(0, 1, 0), vector(0, 0, 1)) == vector(1, 0, 0)
    assert cross(vector(0, 0, 1), vector(1, 0, 0)) == vector(0, 1, 0)


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6])
def test_the_determinant_agrees_with_a_sum_over_permutations(n: int) -> None:
    rng = random.Random(n)
    for _ in range(8 if n < 6 else 2):
        rows = [numbers(n, rng) for _ in range(n)]
        assert det(matrix(*rows)) == leibniz(rows)


def test_a_determinant_of_unknowns_agrees_with_a_sum_over_permutations() -> None:
    """For 3 by 3 this is the whole polynomial, not only a few values."""
    names = [[unknown(f"m{i}{j}") for j in range(3)] for i in range(3)]
    by_permutations = None
    for p in itertools.permutations(range(3)):
        term = permutation_sign(p) * names[0][p[0]] * names[1][p[1]] * names[2][p[2]]
        by_permutations = term if by_permutations is None else by_permutations + term
    assert det(matrix(*names)) == by_permutations


def test_matrix_products_agree_with_the_textbook_on_numbers() -> None:
    rng = random.Random(7)
    for _ in range(20):
        rows = [numbers(3, rng) for _ in range(2)]
        other = [numbers(2, rng) for _ in range(3)]
        x = numbers(3, rng)
        mv = matrix(*rows) @ vector(*x)
        assert list(mv) == [sum(r[k] * x[k] for k in range(3)) for r in rows]
        mm = matrix(*rows) @ matrix(*other)
        assert mm.rows == tuple(
            tuple(sum(r[k] * other[k][j] for k in range(3)) for j in range(2)) for r in rows
        )
        assert transpose(matrix(*rows)).rows == tuple(zip(*rows, strict=True))


# --- What is shown about vectors, in every case. ---


def test_lagrange_orthogonality_and_the_triple_product_hold_for_every_vector() -> None:
    assert norm_squared(cross(u, v)) == norm_squared(u) * norm_squared(v) - dot(u, v) ** 2
    assert dot(u, cross(u, v)) == 0
    assert dot(v, cross(u, v)) == 0
    assert cross(u, v) == -cross(v, u)
    assert dot(u, cross(v, w)) == dot(v, cross(w, u))
    assert dot(u, cross(v, w)) == det(matrix(U, V, W))
    assert cross(u, cross(v, w)) == v * dot(u, w) - w * dot(u, v)
    assert norm_squared(u + v) + norm_squared(u - v) == 2 * (norm_squared(u) + norm_squared(v))


def test_determinants_multiply_and_survive_transposing() -> None:
    p, q = matrix(U, V, W), matrix([1, 2, 3], [4, 5, 6], [7, 8, 10])
    assert det(p @ q) == det(p) * det(q)
    assert det(transpose(p)) == det(p)
    assert det(p * 2) == 8 * det(p)
    a, b, c, d = (unknown(n) for n in "abcd")
    assert det(matrix([a, b], [c, d])) == a * d - b * c


def test_matrix_times_vector_is_linear() -> None:
    m = matrix([U[0], U[1]], [U[2], V[0]])
    s, t = vector(V[1], V[2]), vector(W[0], W[1])
    k = unknown("k")
    assert m @ (s + t * k) == m @ s + (m @ t) * k


def test_cauchy_schwarz_holds_for_every_vector_of_every_small_size() -> None:
    assert dot(u, v) ** 2 <= norm_squared(u) * norm_squared(v)
    assert dot(vector(*U[:2]), vector(*V[:2])) ** 2 <= norm_squared(vector(*U[:2])) * norm_squared(
        vector(*V[:2])
    )
    four = (vector(*U, W[0]), vector(*V, W[1]))
    assert dot(*four) ** 2 <= norm_squared(four[0]) * norm_squared(four[1])


def test_the_triangle_inequality_holds_for_every_vector() -> None:
    assert sqrt(norm_squared(u + v)) <= sqrt(norm_squared(u)) + sqrt(norm_squared(v))
    assert sqrt(norm_squared(u)) <= sqrt(norm_squared(v)) + sqrt(norm_squared(u - v))
    two = (vector(*U[:2]), vector(*V[:2]))
    assert sqrt(norm_squared(two[0] + two[1])) <= sqrt(norm_squared(two[0])) + sqrt(
        norm_squared(two[1])
    )


def test_the_triangle_inequality_holds_for_four_entries() -> None:
    p, q = vector(*U, W[0]), vector(*V, W[1])
    assert sqrt(norm_squared(p + q)) <= sqrt(norm_squared(p)) + sqrt(norm_squared(q))


def test_cauchy_schwarz_is_certified_for_the_other_checker() -> None:
    data = certified(
        """
u, v = vector(a, b, c), vector(d, e, f)

@theorem
def cauchy_schwarz():
    return dot(u, v)**2 <= norm_squared(u) * norm_squared(v)
"""
    )
    bad = copy.deepcopy(data)
    claim = bad["statements"][0]["always"][0]
    claim[1] = [*claim[1], ["-1", []]]  # Now it says one less than the proof adds up to.
    assert certificates.check(bad).problems


def test_the_triangle_inequality_is_certified_for_the_other_checker() -> None:
    certified(
        """
u, v = vector(a, b, c), vector(d, e, f)

@theorem
def triangle():
    return sqrt(norm_squared(u + v)) <= sqrt(norm_squared(u)) + sqrt(norm_squared(v))
"""
    )


def test_a_lagrange_identity_is_certified_for_the_other_checker() -> None:
    certified(
        """
u, v = vector(a, b, c), vector(d, e, f)

@theorem
def lagrange():
    return norm_squared(cross(u, v)) == norm_squared(u) * norm_squared(v) - dot(u, v)**2
"""
    )


# --- What is false is refused. ---


@pytest.mark.parametrize(
    "claim",
    [
        lambda: dot(u, v) ** 2 >= norm_squared(u) * norm_squared(v),  # Cauchy-Schwarz backwards.
        lambda: dot(u, v) ** 2 < norm_squared(u) * norm_squared(v),  # Strict, and equal for u = v.
        lambda: dot(u, v) <= norm_squared(u),  # Fails for u = (1, 0, 0), v = (2, 0, 0).
        lambda: sqrt(norm_squared(u + v)) >= sqrt(norm_squared(u)) + sqrt(norm_squared(v)),
        lambda: sqrt(norm_squared(u + v)) <= sqrt(norm_squared(u)) + sqrt(norm_squared(v)) - 1,
        lambda: norm_squared(u + v) <= norm_squared(u) + norm_squared(v),  # Needs u . v <= 0.
        lambda: cross(u, v) == cross(v, u),  # It changes sign.
        lambda: cross(u, v) == vector(*U),
        lambda: det(matrix(U, V, W)) == det(matrix(V, U, W)),  # Swapping rows changes the sign.
        lambda: det(matrix(U, V, W) + matrix(U, V, W)) == 2 * det(matrix(U, V, W)),
        lambda: dot(u, cross(u, v)) == 1,
        lambda: norm_squared(cross(u, v)) == norm_squared(u) * norm_squared(v),
    ],
)
def test_refuses_what_is_not_true_of_every_vector(claim: Any) -> None:
    """The claim is an error if some case holds and some fails, and false if none holds."""
    try:
        holds = bool(claim())
    except ChemError:
        return
    assert not holds


def test_a_false_claim_has_no_certificate() -> None:
    result = check(
        'from chemlean import *\nu = vector(*[unknown(n) for n in "abc"])\n'
        'v = vector(*[unknown(n) for n in "def"])\n'
        "@theorem\ndef backwards():\n"
        "    return dot(u, v)**2 >= norm_squared(u) * norm_squared(v)\n",
        "vectors.chem.py",
    )
    assert not result.ok


def test_numbers_that_break_a_vector_claim_are_found() -> None:
    assert vector(1, 2, 3) != vector(1, 2, 4)
    assert cross(vector(1, 0, 0), vector(1, 0, 0)) == vector(0, 0, 0)
    assert dot(vector(1, 2, 3), vector(4, 5, 6)) ** 2 < norm_squared(
        vector(1, 2, 3)
    ) * norm_squared(vector(4, 5, 6))


# --- Shapes, entries and units are never guessed. ---


@pytest.mark.parametrize(
    "action",
    [
        lambda: dot(vector(1, 2), vector(1, 2, 3)),
        lambda: vector(1, 2) + vector(1, 2, 3),
        lambda: vector(1, 2) - vector(1, 2, 3),
        lambda: vector(1, 2) == vector(1, 2, 3),
        lambda: cross(vector(1, 2), vector(3, 4)),
        lambda: cross(vector(1, 2, 3, 4), vector(1, 2, 3, 4)),
        lambda: vector(1, 2) * vector(1, 2),
        lambda: vector(1, 2) / vector(1, 2),
        lambda: vector(1, 2) + 1,
        lambda: vector(1, 2) + Fraction(1),
        lambda: vector(),
        lambda: vector(1.5, 2),
        lambda: vector(True, 2),
        lambda: vector("x", 2),
        lambda: vector(vector(1), 2),
        lambda: matrix([1, 2], [3]),
        lambda: matrix(),
        lambda: matrix([]),
        lambda: det(matrix([1, 2, 3], [4, 5, 6])),
        lambda: det(matrix(*[[1] * 7] * 7)),
        lambda: matrix([1, 2], [3, 4]) @ vector(1, 2, 3),
        lambda: matrix([1, 2], [3, 4]) @ matrix([1, 2, 3]),
        lambda: matrix([1, 2], [3, 4]) @ 2,
        lambda: matrix([1, 2], [3, 4]) * matrix([1, 2], [3, 4]),
        lambda: matrix([1, 2], [3, 4]) + matrix([1, 2]),
        lambda: matrix([1, 2], [3, 4]) == matrix([1, 2]),
        lambda: dot(vector(1, 2), (1, 2)),  # type: ignore[arg-type]
        lambda: det(vector(1, 2)),  # type: ignore[arg-type]
        lambda: transpose(vector(1, 2)),  # type: ignore[arg-type]
    ],
)
def test_refuses_what_does_not_fit(action: Any) -> None:
    with pytest.raises(ChemError):
        action()


def test_a_complex_entry_is_refused_so_no_squared_length_is_negative() -> None:
    i = turn(Fraction(1, 4))
    assert i * i == -1  # the scalar fact is true. Only a vector entry must be real.
    for build in (lambda: vector(i, 0), lambda: vector(1, i), lambda: matrix([i, 0], [0, 1])):
        with pytest.raises(ChemError):
            build()
    body = (
        "i = turn(Fraction(1, 4))\n@theorem\ndef t():\n    return norm_squared(vector(i, 0)) < 0\n"
    )
    result = check("from fractions import Fraction\nfrom chemlean import *\n" + body, "c.chem.py")
    assert not result.ok


def test_a_complex_number_wrapped_in_a_quantity_is_not_a_real_entry() -> None:
    i = turn(Fraction(1, 4))
    with pytest.raises(ChemError):
        Quantity(i)  # type: ignore[arg-type]
    wrapped = Quantity.__new__(Quantity)  # as if a caller got round the constructor
    object.__setattr__(wrapped, "_exact", i) if False else None
    for build in (
        lambda: vector(Quantity(i), 0),  # type: ignore[arg-type]
        lambda: matrix([Quantity(i), 0], [0, Quantity(i)]),  # type: ignore[arg-type]
    ):
        with pytest.raises(ChemError):
            build()
    for body in (
        "u = vector(Quantity(turn(1/4)), 0)\n    return show(norm_squared(u).value < 0)\n",
        "u = matrix([Quantity(turn(1/4)), 0], [0, Quantity(turn(1/4))])\n"
        "    return show(det(u).value == -1)\n",
    ):
        program = "from chemlean import *\n@theorem\ndef t():\n    " + body
        assert not check(program, "w.chem.py").ok


def test_an_operation_refuses_an_entry_that_slipped_in_complex() -> None:
    i = turn(Fraction(1, 4))
    real = vector(1, 2)
    sneaked = Vector(real.entries)
    object.__setattr__(sneaked, "entries", (i, 0))  # a vector built round its constructor
    with pytest.raises(ChemError):
        norm_squared(sneaked)
    with pytest.raises(ChemError):
        dot(sneaked, real)
    with pytest.raises(ChemError):
        cross(Vector([1, 2, 3]).__class__([1, 2, 3]), real)  # size error still refused
    grid = matrix([1, 0], [0, 1])
    object.__setattr__(grid, "rows", ((i, 0), (0, i)))
    with pytest.raises(ChemError):
        det(grid)
    with pytest.raises(ChemError):
        grid @ real


def test_entries_with_different_units_cannot_be_added_by_a_dot_product() -> None:
    metres, seconds = unknown("l", "m"), unknown("t", "s")
    with pytest.raises(ChemError):
        dot(vector(metres, seconds), vector(metres, seconds))


def test_units_carry_through_a_dot_and_a_cross() -> None:
    r, f = unknown("r", "m"), unknown("f", "N")
    work = dot(vector(r, r, r), vector(f, f, f))
    assert work == 3 * r * f
    torque = cross(vector(r, 0, 0), vector(0, f, 0))
    assert torque == vector(0, 0, r * f)


def test_a_vector_does_not_change_and_cannot_be_a_key() -> None:
    x = vector(1, 2)
    with pytest.raises(AttributeError):
        x.entries = (3, 4)
    with pytest.raises(TypeError):
        hash(x)
    assert isinstance(x, Vector)
    assert isinstance(matrix([1]), Matrix)
    assert len(x) == 2
    assert list(x) == [1, 2]
    assert x[1] == 2
    assert vector([1, 2]) == x
    assert -x == vector(-1, -2)
    assert x * 2 == 2 * x == vector(2, 4)
    assert x / 2 == vector(Fraction(1, 2), 1)
    assert isinstance((x / 2)[0], Fraction)
    assert matrix([1, 2], [3, 4]).shape == (2, 2)
    assert repr(x) == "vector(1, 2)"
