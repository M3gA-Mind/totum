"""Independent exact Krawczyk certificates for polynomial systems."""

import copy
import random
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
    quantity,
    root_in,
    unknown,
)
from totum.algebra import box_roots, shells
from totum.checking.checker import check
from totum.prover.witness.book import Book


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


def _random_interval(rng: random.Random) -> tuple[Fraction, Fraction]:
    low = Fraction(rng.randint(-20, 20), rng.randint(1, 6))
    return low, low + Fraction(rng.randint(0, 20), rng.randint(1, 6))


def test_the_interval_newton_image_agrees_with_the_checker_on_random_witnesses() -> None:
    rng = random.Random(537)
    for _ in range(200):
        size = rng.randint(1, 3)
        box = [
            (low, low + Fraction(rng.randint(1, 20), rng.randint(1, 6)))
            for low, _ in (_random_interval(rng) for _ in range(size))
        ]
        values = [_random_interval(rng) for _ in range(size)]
        jacobian = [[_random_interval(rng) for _ in range(size)] for _ in range(size)]
        inverse = [
            [Fraction(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(size)]
            for _ in range(size)
        ]
        assert box_roots._newton_image(box, values, jacobian, inverse) == (
            certificates.box_roots._krawczyk_image(box, values, jacobian, inverse)
        )


def test_the_finders_of_poles_share_no_newton_kernel_with_the_checker() -> None:
    assert box_roots._newton_image is not certificates.box_roots._krawczyk_image
    assert not hasattr(box_roots, "_krawczyk_image")
    assert not hasattr(shells, "_krawczyk_image")
    assert vars(shells)["_newton_image"] is box_roots._newton_image


_UNIT_BOX = ((Fraction(0), Fraction(2)), (Fraction(0), Fraction(2)))
_ONE = (Fraction(1), Fraction(1))
_ZERO = (Fraction(0), Fraction(0))
_IDENTITY = ((Fraction(1), Fraction(0)), (Fraction(0), Fraction(1)))


def test_an_enclosed_root_is_certified_when_the_derivative_excludes_zero() -> None:
    jacobian = ((_ONE, _ZERO), (_ZERO, _ONE))
    image = box_roots._enclosed_root(_UNIT_BOX, (_ZERO, _ZERO), jacobian, _IDENTITY)
    assert image == (_ONE, _ONE)


def test_an_enclosed_root_is_refused_when_the_derivative_enclosure_contains_zero() -> None:
    wide = (Fraction(-1), Fraction(1))
    jacobian = ((wide, _ZERO), (_ZERO, wide))
    with pytest.raises(ChemError, match="cannot certify exactly one simple pole"):
        box_roots._enclosed_root(_UNIT_BOX, (_ZERO, _ZERO), jacobian, _IDENTITY)


def test_an_enclosed_root_says_when_the_box_has_no_root() -> None:
    far = (Fraction(-4), Fraction(-4))
    jacobian = ((_ONE, _ZERO), (_ZERO, _ONE))
    with pytest.raises(ChemError, match="the wave number box contains no pole"):
        box_roots._enclosed_root(_UNIT_BOX, (far, far), jacobian, _IDENTITY)


def test_an_enclosed_root_refuses_a_singular_inverse() -> None:
    jacobian = ((_ONE, _ZERO), (_ZERO, _ONE))
    singular = ((Fraction(1), Fraction(1)), (Fraction(1), Fraction(1)))
    with pytest.raises(ChemError, match="cannot certify exactly one simple pole"):
        box_roots._enclosed_root(_UNIT_BOX, (_ZERO, _ZERO), jacobian, singular)


def test_an_energy_window_gives_wave_numbers_that_enclose_the_square_roots() -> None:
    low, high = shells._energy_span(quantity("4"), Fraction(3))
    assert low == 1
    assert high >= Fraction(2645, 1000)  # sqrt(7) = 2.6457...
    assert high**2 > 7


def test_an_energy_window_reaching_below_zero_has_no_real_wave_number_span() -> None:
    with pytest.raises(ChemError, match="reaches below zero"):
        shells._energy_span(quantity("4"), Fraction(5))
