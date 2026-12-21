"""Exact dual and Farkas certificates for linear programs."""

from fractions import Fraction

import pytest

from totum import certificates, check_linear_program_certificate
from totum.algebra.linear_programs import FarkasCertificate, OptimumCertificate, infeasible, optimum
from totum.checking.checker import check
from totum.prover.witness.book import Book


def test_optimum_is_checked_by_its_dual() -> None:
    constraints = [((1, 1), 4), ((1, 0), 2), ((0, 1), 3)]
    certificate = OptimumCertificate((2, 2), (2, 1, 0))

    assert optimum((3, 2), constraints, certificate) == 10


def test_optimum_refuses_a_forged_dual() -> None:
    constraints = [((1, 1), 4), ((1, 0), 2), ((0, 1), 3)]
    certificate = OptimumCertificate((2, 2), (0, 0, 0))

    with pytest.raises(ValueError, match="dual weights do not bound"):
        optimum((3, 2), constraints, certificate)


def test_infeasible_is_checked_by_a_farkas_ray() -> None:
    constraints = [((1,), 1), ((-1,), -2)]

    assert infeasible(constraints, FarkasCertificate((1, 1)), 1)


def test_infeasibility_refuses_a_ray_that_does_not_contradict_the_bounds() -> None:
    constraints = [((1,), 1), ((-1,), -2)]

    with pytest.raises(ValueError, match="does not contradict"):
        infeasible(constraints, FarkasCertificate((1, 0)), 1)


def test_certificates_retain_exact_fraction_values() -> None:
    constraints = [((1,), Fraction(1, 3))]
    result = optimum((1,), constraints, OptimumCertificate((Fraction(1, 3),), (1,)))

    assert result == Fraction(1, 3)


def test_optimum_finds_primal_and_dual_witnesses() -> None:
    assert optimum((3, 2), [((1, 1), 4), ((1, 0), 2), ((0, 1), 3)]) == 10


def test_infeasible_finds_a_farkas_ray() -> None:
    assert infeasible([((1,), 1), ((-1,), -2)], variables=1)


def test_serialized_primal_and_dual_are_checked_independently() -> None:
    witness = {
        "kind": "optimum",
        "objective": ["3", "2"],
        "constraints": [[["1", "1"], "4"], [["1", "0"], "2"], [["0", "1"], "3"]],
        "primal": ["2", "2"],
        "dual": ["2", "1", "0"],
    }
    assert check_linear_program_certificate(witness)
    witness["dual"] = ["0", "0", "0"]
    assert not check_linear_program_certificate(witness)


def test_serialized_farkas_ray_is_checked_independently() -> None:
    assert check_linear_program_certificate(
        {
            "kind": "infeasible",
            "variables": 1,
            "constraints": [[["1"], "1"], [["-1"], "-2"]],
            "ray": ["1", "1"],
        }
    )


def test_a_theorem_writes_an_independently_checked_linear_program() -> None:
    result = check(
        """
@theorem
def packing_has_maximum_ten():
    return optimum((3, 2), [((1, 1), 4), ((1, 0), 2), ((0, 1), 3)]) == 10

@theorem
def inconsistent_bounds_are_infeasible():
    return infeasible([((1,), 1), ((-1,), -2)])
"""
    )
    assert result.ok, result.problems
    book = Book()
    assert all(book.add(theorem) for theorem in result.theorems)
    data = book.data()
    replayed = certificates.check(data)
    assert not replayed.problems
    assert replayed.theorems[0][1][0][-1] == "so, the maximum of (3, 2) dot x is 10"
    assert replayed.theorems[1][1][0][-1] == "so, no point meets the constraints"
    data["statements"][0]["linear_program"]["dual"][0] = "0"
    assert "the dual does not bound the objective" in certificates.check(data).problems[0]
