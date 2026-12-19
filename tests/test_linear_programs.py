"""Exact dual and Farkas certificates for linear programs."""

from fractions import Fraction

import pytest

from totum.linear_programs import FarkasCertificate, OptimumCertificate, infeasible, optimum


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
