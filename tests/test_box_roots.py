"""Independent exact Krawczyk certificates for polynomial systems."""

import copy
from fractions import Fraction
from typing import Any, cast

import pytest

from totum import (
    ChemError,
    Unknown,
    certificates,
    check_krawczyk_certificate,
    exact,
    exp,
    root_in,
    unknown,
)
from totum.checker import check
from totum.witness import Book


def test_krawczyk_shows_the_only_root_of_x_cubed_minus_two_in_a_box() -> None:
    x, y = unknown("x"), unknown("y")
    found = root_in([x**3 - 2, y - 1], [x, y], [(1, 2), (0, 2)])
    assert found.bounds == ((Fraction(1), Fraction(2)), (Fraction(0), Fraction(2)))
    assert check_krawczyk_certificate(found.certificate)


def test_checker_refuses_a_box_whose_image_is_not_inside() -> None:
    x = unknown("x")
    found = root_in([x**3 - 2], [x], [(1, 2)])
    forged = copy.deepcopy(found.certificate)
    forged["box"] = [["0", "1"]]
    assert not check_krawczyk_certificate(forged)


def test_root_in_rejects_inexact_box_ends() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="exact rational"):
        root_in([x**2 - 2], [x], cast(list[tuple[int | Fraction, int | Fraction]], [(1.0, 2)]))


def test_root_box_follows_the_given_variable_order_for_mixed_terms() -> None:
    x, y = unknown("x"), unknown("y")
    found = root_in(
        [x * y - 2, x - 1],
        [y, x],
        [(exact("1.9"), exact("2.1")), (exact("0.9"), exact("1.1"))],
    )
    assert check_krawczyk_certificate(found.certificate)


def test_a_compound_atom_is_not_a_free_root_variable() -> None:
    x = unknown("x")
    value = exp(x)
    with pytest.raises(ChemError, match="plain dimensionless unknown"):
        root_in([cast(Unknown, value + 1)], [cast(Unknown, value)], [(-2, 0)])


NAMED_ROOTS = """
x, y = unknown("x"), unknown("y")
box = root_in([x * y - 2, x - 1], [y, x], [(19/10, 21/10), (9/10, 11/10)])
r, s = box.coordinates

@theorem
def root_equations():
    return show(r * s == 2) and show(s == 1) and show(r > 19/10) and show(s < 11/10)

@theorem
def consequence():
    return show(r * s + 1 == 3, using=[root_equations])
"""


def _named_root_proofs(program: str = NAMED_ROOTS) -> dict[str, Any]:
    result = check(program, "named_roots.totum.py")
    assert result.ok, result.problems
    book = Book()
    for theorem in result.theorems:
        assert book.add(theorem)
    return book.data()


def test_later_theorems_can_use_the_exact_root_coordinates() -> None:
    assert not certificates.check(_named_root_proofs()).problems


def test_proof_file_rechecks_the_box_before_using_a_coordinate() -> None:
    proof = _named_root_proofs()
    roots = [
        atom["box_root"]
        for statement in proof["statements"]
        for atom in statement["atoms"]
        if "box_root" in atom
    ]
    first = next(root for root in roots if isinstance(root[1], dict))
    first[1]["box"][0] = ["3", "4"]
    assert any(
        "image lies strictly inside" in problem for problem in certificates.check(proof).problems
    )


def test_proof_file_rejects_out_of_order_coordinates() -> None:
    proof = _named_root_proofs()
    steps = [
        step for statement in proof["statements"] for run in statement["proofs"] for step in run
    ]
    equation = next(step for step in steps if step[0] == "box_equation")
    equation[1].reverse()
    assert any("same box in order" in problem for problem in certificates.check(proof).problems)


def test_mutating_the_public_certificate_does_not_change_the_root() -> None:
    program = NAMED_ROOTS.replace(
        "r, s = box.coordinates", 'r, s = box.coordinates\nbox.certificate["box"][0] = ["3", "4"]'
    )
    assert not certificates.check(_named_root_proofs(program)).problems


def test_a_root_coordinate_cannot_be_replaced_by_an_arbitrary_number() -> None:
    result = check(
        NAMED_ROOTS
        + """
@theorem
def misplaced():
    return show(x * s == 2, using=[root_equations.where([(r, x)])])
""",
        "misplaced.totum.py",
    )
    assert any("it is not free" in problem.message for problem in result.problems)


def test_a_cited_coordinate_cannot_be_replaced_by_a_different_certified_root() -> None:
    proof = _named_root_proofs()
    consequence = proof["statements"][-1]
    assert any(step[0] == "use" for run in consequence["proofs"] for step in run)
    [system] = [
        atom["box_root"][1]
        for atom in consequence["atoms"]
        if "box_root" in atom and isinstance(atom["box_root"][1], dict)
    ]
    system["polynomials"][0][0][0] = "-201/100"
    assert check_krawczyk_certificate(system)
    assert any("may stand only for itself" in msg for msg in certificates.check(proof).problems)
