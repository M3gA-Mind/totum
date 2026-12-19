"""Exact local stability of polynomial equilibria."""

import copy
from fractions import Fraction

import pytest

from totum import (
    ChemError,
    check_routh_hurwitz_certificate,
    check_stability_certificate,
    stable_at,
    unknown,
)


def test_a_damped_oscillator_is_stable_at_rest() -> None:
    x, y = unknown("x"), unknown("y")
    witness = stable_at(
        [y, -x - 2 * y],
        [x, y],
        [0, 0],
        [[Fraction(3, 2), Fraction(1, 2)], [Fraction(1, 2), Fraction(1, 2)]],
    )
    assert witness.jacobian == ((Fraction(0), Fraction(1)), (Fraction(-1), Fraction(-2)))
    assert check_stability_certificate(witness.certificate)


def test_a_damped_oscillator_finds_its_lyapunov_matrix() -> None:
    x, y = unknown("x"), unknown("y")
    witness = stable_at([y, -x - 2 * y], [x, y], [0, 0])

    assert witness.lyapunov == (
        (Fraction(3, 2), Fraction(1, 2)),
        (Fraction(1, 2), Fraction(1, 2)),
    )
    assert check_stability_certificate(witness.certificate)


def test_stable_equilibrium_has_reusable_routh_hurwitz_evidence() -> None:
    x, y = unknown("x"), unknown("y")
    witness = stable_at([y, -x - 2 * y], [x, y], [0, 0])

    assert witness.routh_hurwitz.characteristic == (Fraction(2), Fraction(1))
    assert witness.routh_hurwitz.determinants == (Fraction(2), Fraction(2))
    assert check_routh_hurwitz_certificate(witness.routh_hurwitz.certificate)


def test_checker_rejects_mutated_routh_hurwitz_evidence() -> None:
    x, y = unknown("x"), unknown("y")
    witness = stable_at([y, -x - 2 * y], [x, y], [0, 0])
    forged = copy.deepcopy(witness.routh_hurwitz.certificate)
    forged["determinants"][1] = "-2"

    assert not check_routh_hurwitz_certificate(forged)


def test_routh_hurwitz_evidence_covers_a_three_dimensional_jacobian() -> None:
    x, y, z = unknown("x"), unknown("y"), unknown("z")
    witness = stable_at([-x, -2 * y, -3 * z], [x, y, z], [0, 0, 0])

    assert witness.routh_hurwitz.characteristic == (Fraction(6), Fraction(11), Fraction(6))
    assert witness.routh_hurwitz.determinants == (
        Fraction(6),
        Fraction(60),
        Fraction(360),
    )
    assert check_routh_hurwitz_certificate(witness.routh_hurwitz.certificate)


def test_an_unstable_equilibrium_does_not_get_a_positive_lyapunov_matrix() -> None:
    x, y = unknown("x"), unknown("y")
    with pytest.raises(ChemError, match="Lyapunov conditions failed"):
        stable_at([x, y], [x, y], [0, 0])


def test_checker_refuses_a_wrong_hurwitz_sign() -> None:
    x, y = unknown("x"), unknown("y")
    witness = stable_at(
        [y, -x - 2 * y],
        [x, y],
        [0, 0],
        [[Fraction(3, 2), Fraction(1, 2)], [Fraction(1, 2), Fraction(1, 2)]],
    )
    forged = copy.deepcopy(witness.certificate)
    forged["lyapunov"][0][0] = "-3/2"
    forged["lyapunov"][1][1] = "-1/2"
    assert not check_stability_certificate(forged)


def test_stable_at_requires_an_exact_equilibrium() -> None:
    x = unknown("x")
    with pytest.raises(ChemError, match="equilibrium"):
        stable_at([-x], [x], [1], [[1]])
