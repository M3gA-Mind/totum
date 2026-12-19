"""Independent certificates for exact rational matrix rank."""

import copy
from fractions import Fraction

import pytest

from totum import ChemError, check_rank_certificate, matrix, rank_certificate, unknown


def test_rank_certificate_checks_a_rectangular_singular_matrix() -> None:
    certificate = rank_certificate(matrix([1, 2, 3], [2, 4, 6]))
    assert certificate["rank"] == 1
    assert check_rank_certificate(certificate)


def test_rank_certificate_checks_zero_and_full_rank_matrices() -> None:
    zero = rank_certificate(matrix([0, 0, 0], [0, 0, 0]))
    assert zero["rank"] == 0
    assert check_rank_certificate(zero)

    full_rank = rank_certificate(matrix([2, 1], [1, 1]))
    assert full_rank["rank"] == 2
    assert check_rank_certificate(full_rank)


def test_rank_certificate_rejects_a_forged_minor_or_null_vector() -> None:
    certificate = rank_certificate(matrix([1, 0, 0], [0, 0, 0]))
    wrong_minor = copy.deepcopy(certificate)
    wrong_minor["minor_columns"] = [1]
    assert not check_rank_certificate(wrong_minor)

    wrong_null_vector = copy.deepcopy(certificate)
    wrong_null_vector["null_vectors"][0][0] = "1"
    assert not check_rank_certificate(wrong_null_vector)

    wrong_rank = copy.deepcopy(certificate)
    wrong_rank["rank"] = 2
    assert not check_rank_certificate(wrong_rank)


def test_rank_certificate_uses_exact_rational_data() -> None:
    certificate = rank_certificate(matrix([Fraction(1, 3), 0], [0, 0]))
    assert check_rank_certificate(certificate)
    certificate["matrix"][0][0] = "0.3333333333333333"
    assert not check_rank_certificate(certificate)


def test_rank_certificate_refuses_symbolic_matrices_and_supports_rank_above_six() -> None:
    with pytest.raises(ChemError, match="exact rational"):
        rank_certificate(matrix([unknown("x")]))
    identity = matrix(*[[int(row == column) for column in range(32)] for row in range(32)])
    certificate = rank_certificate(identity)
    assert certificate["rank"] == 32
    assert check_rank_certificate(certificate)
