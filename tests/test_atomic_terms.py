"""The configuration counts and projections in atomic_terms."""

import pytest

from totum import ChemError, exact, use


def test_half_integer_spins_and_unequal_angular_momenta() -> None:
    atom = use("atomic_terms")
    half = exact("1/2")
    assert atom.terms([(1, 1)]) == [(1, half, 1)]
    assert atom.lande_factor(1, half, half) == exact("2/3")
    assert atom.lande_factor(1, half, 3 * half) == exact("4/3")
    assert atom.spin_projection(1, half, half, -half / 2, exact("2/3"))


def test_a_truth_value_is_not_an_angular_momentum() -> None:
    atom = use("atomic_terms")
    with pytest.raises(ChemError, match="True"):
        atom.lande_factor(1, 1, True)


def test_impossible_occupations_and_couplings_are_refused() -> None:
    atom = use("atomic_terms")
    with pytest.raises(ChemError, match="available spin orbitals"):
        atom.terms([(1, 7)])
    with pytest.raises(ChemError, match="nonnegative integer orbital"):
        atom.terms([(-1, 1)])
    with pytest.raises(ChemError, match="positive allowed total"):
        atom.lande_factor(1, 1, 0)
    with pytest.raises(ChemError, match="positive allowed total"):
        atom.lande_factor(1, 1, 3)


def test_hund_ordering_counts_open_s_electrons_and_refuses_ambiguous_coupling() -> None:
    atom = use("atomic_terms")
    assert atom.hund_ground_term([(2, 5), (0, 1)]) == (0, 3, 3)
    assert atom.hund_ground_term([(2, 10), (0, 1)]) == (0, exact("1/2"), exact("1/2"))
    assert atom.hund_ground_term([(1, 2)]) == (1, 1, 0)
    assert atom.hund_ground_term([(1, 4)]) == (1, 1, 2)
    with pytest.raises(ChemError, match="one open subshell"):
        atom.hund_ground_term([(1, 1), (0, 1)])
