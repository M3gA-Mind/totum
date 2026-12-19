"""Atoms that sway together, on cases the library does not try."""

import pytest

from totum import ChemError, exact, use


def test_the_energy_of_three_argon_atoms_in_a_line_matches_an_independent_calculation() -> None:
    """The 9 swings, with the eigenvalues of numpy (run once, outside the tests)."""
    sway = use("swaying_together")
    line = [sway.argon(0, 0, k * sway.ARGON_DISTANCE) for k in range(3)]
    found = sway.sway_energy(line)
    assert abs(found.value / exact("-0.0010154028157325357") - 1) < exact("1e-9")
    assert found.error < exact("1e-11")


def test_the_energy_does_not_depend_on_the_order_or_the_place_of_the_atoms() -> None:
    sway = use("swaying_together")
    atoms = [sway.argon(0, 0, 0), sway.argon(8, 0, 0), sway.argon(0, 9, 3)]
    moved = [sway.argon(x + 5, y - 2, z + 1) for _, _, (x, y, z) in atoms[::-1]]
    one, other = sway.sway_energy(atoms), sway.sway_energy(moved)
    assert abs(one.value - other.value) < one.error + other.error + exact("1e-11")


@pytest.mark.parametrize("distance", ["1", "2", "2.5"])
def test_atoms_nearer_than_the_spring_allows_are_refused_with_what_to_change(
    distance: str,
) -> None:
    sway = use("swaying_together")
    pair = [sway.argon(0, 0, 0), sway.argon(0, 0, exact(distance))]
    with pytest.raises(ChemError, match="no spring left; move them apart"):
        sway.sway_energy(pair)


def test_the_series_refuses_atoms_that_differ_and_a_first_term() -> None:
    sway = use("swaying_together")
    with pytest.raises(ChemError, match="all alike"):
        sway.series_term([sway.argon(0, 0, 0), (1, sway.ARGON_FREQUENCY, (0, 0, 9))], 2)
    with pytest.raises(ChemError, match="whole number from 2 up"):
        sway.series_term([sway.argon(0, 0, 0), sway.argon(0, 0, 9)], 1)


def test_a_missing_frequency_is_refused_and_says_which_atom() -> None:
    sway = use("swaying_together")
    with pytest.raises(ChemError, match="of atom 0 must be above 0"):
        sway.sway_energy([(sway.ARGON_POLARIZABILITY, 0, (0, 0, 0)), sway.argon(0, 0, 9)])


def test_damped_sways_match_an_independent_calculation() -> None:
    sway = use("swaying_together")
    atoms = [sway.argon(0, 0, 0), sway.argon(0, 0, sway.ARGON_DISTANCE), sway.argon(0, 8, 3)]
    found = sway.damped_energy(atoms, [exact("3.55")] * 3, exact("0.81"))
    # PyMBD dipole tensor and NumPy eigvalsh, run offline on the nine-mode Hamiltonian.
    assert abs(found - exact("-0.0005832176731672689")) < exact("1e-11")
    assert found.error < exact("1e-11")


def test_damping_vanishes_at_long_range() -> None:
    sway = use("swaying_together")
    atoms = [sway.argon(0, 0, 0), sway.argon(0, 0, 25), sway.argon(0, 0, 50)]
    found = sway.damped_energy(atoms, [exact("3.55")] * 3, exact("0.81"))
    assert abs(found - sway.sway_energy(atoms)) < exact("1e-12")
