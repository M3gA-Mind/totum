"""Rational matrix exponentials and linear motions."""

import copy
from fractions import Fraction
from typing import cast

import pytest

from totum import (
    ChemError,
    check_exponential_certificate,
    check_linear_motion_certificate,
    expm,
    linear_motion,
)


def test_nilpotent_matrix_exponential_is_exact() -> None:
    result = expm([[0, 1], [0, 0]], 2)
    assert result.value.rows == ((1, 2), (0, 1))
    assert result.exact
    assert result.error_bound == 0
    assert check_exponential_certificate(result.certificate)


def test_two_compartment_drug_level_is_checked_by_its_rate() -> None:
    motion = linear_motion([[-3, 1], [2, -2]], [1, 0])
    state = motion.at(Fraction(1, 10), degree=4)
    assert state.values == (Fraction(179651, 240000), Fraction(3751, 24000))
    assert state.error_bound == Fraction(4, 28125)
    assert check_linear_motion_certificate(state.certificate)
    forged = copy.deepcopy(state.certificate)
    forged["values"][0] = "0"
    assert not check_linear_motion_certificate(forged)


def test_checker_refuses_a_tail_bound_that_is_too_small() -> None:
    result = expm([[-3, 1], [2, -2]], Fraction(1, 10), degree=4)
    forged = copy.deepcopy(result.certificate)
    forged["error_bound"] = "0"
    assert not check_exponential_certificate(forged)


def test_non_nilpotent_taylor_requires_a_small_rational_norm() -> None:
    with pytest.raises(ChemError, match="below one"):
        expm([[2]], 1, degree=2)


def test_exponential_rejects_inexact_matrix_entries() -> None:
    with pytest.raises(ChemError, match="exact rational"):
        expm(cast(list[list[int | Fraction]], [[0.5]]), 1)
