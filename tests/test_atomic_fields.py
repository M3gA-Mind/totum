"""Atomic field spectra and central-field coupling through the library."""

import pytest

from totum import ChemError, agrees, exact, quantity, use


def test_paschen_back_resolves_stretched_and_mixed_states() -> None:
    fine = use("fine_structure")
    coefficient = quantity("2 eV")
    zero = quantity("0 eV")
    half = exact("1/2")
    assert fine.paschen_back(1, 3 * half, coefficient, zero) == (quantity("1 eV"),)
    low, high = fine.paschen_back(1, half, coefficient, zero)
    assert agrees(low, quantity("-2 eV"))
    assert agrees(high, quantity("1 eV"))
    field_energy = quantity("100 eV")
    low, high = fine.paschen_back(1, half, coefficient, field_energy)
    assert abs(low - quantity("-1 eV")) < quantity("0.03 eV")
    assert abs(high - field_energy) < quantity("0.03 eV")
    with pytest.raises(ChemError, match="projection"):
        fine.paschen_back(1, 2, coefficient, zero)


def test_hydrogen_n_two_stark_has_two_unshifted_orbitals() -> None:
    fine = use("fine_structure")
    field = quantity("1e6 V/m")
    shifts = fine.linear_stark_shifts(2, field)
    reversed_field = fine.linear_stark_shifts(2, -field)
    assert all(agrees(a, b) for a, b in zip(shifts, reversed_field, strict=True))
    assert agrees(shifts[0], -shifts[3])
    assert all(agrees(shift, quantity("0 J")) for shift in shifts[1:3])
    assert abs(shifts[3] - quantity("0.000158753 eV")) < quantity("1e-9 eV")
    with pytest.raises(ChemError, match="n = 2"):
        fine.linear_stark_shifts(3, field)


def test_ls_levels_include_every_j_and_the_configuration_parity() -> None:
    atom = use("atomic_terms")
    subshells = (iter(shell) for shell in [(0, 2), (1, 2)])
    assert atom.ls_levels(subshells) == [
        (0, 0, 0, 1, 1),
        (1, 1, 0, 1, 1),
        (1, 1, 1, 1, 1),
        (1, 1, 2, 1, 1),
        (2, 0, 2, 1, 1),
    ]
    half = exact("1/2")
    assert atom.ls_levels([(0, 2), (1, 1)]) == [
        (1, half, half, -1, 1),
        (1, half, 3 * half, -1, 1),
    ]
    assert (2, half, 3 * half, 1, 2) in atom.ls_levels([(2, 3)])
    with pytest.raises(ChemError, match="available spin orbitals"):
        atom.ls_levels([(1, 7)])


def test_jj_counting_respects_pauli_within_each_subshell() -> None:
    atom = use("atomic_terms")
    half = exact("1/2")
    assert atom.jj_terms([(1, 3 * half, 2)]) == [(0, 1), (2, 1)]
    assert atom.jj_terms([(1, half, 1), (1, 3 * half, 1)]) == [(1, 1), (2, 1)]
    with pytest.raises(ChemError, match="allowed j"):
        atom.jj_terms([(1, half * 5, 1)])
    with pytest.raises(ChemError, match="available spin orbitals"):
        atom.jj_terms([(1, half, 3)])


def test_wigner_eckart_uses_one_reduced_element_for_all_projections() -> None:
    angular = use("angular_momentum")
    half = exact("1/2")
    assert agrees(angular.tensor_element(0, 0, 1, -1, 1, -1, 3), 3)
    assert agrees(angular.tensor_element(0, 0, 1, 1, 1, 1, 3), 3)
    assert angular.tensor_element(half, half, 1, 1, half, half, 3) == 0
    assert angular.tensor_element(0, 0, 1, 0, 0, 0, 3) == 0


def test_field_spectra_reject_inputs_with_wrong_dimensions() -> None:
    fine = use("fine_structure")
    with pytest.raises(ChemError, match="electric field"):
        fine.linear_stark_shifts(2, quantity("1 kg"))
    with pytest.raises(ChemError, match="in energy units"):
        fine.paschen_back(1, exact("3/2"), quantity("2 eV"), 0)


def test_a_central_field_includes_the_centrifugal_term() -> None:
    hydrogen = use("hydrogen")
    # The 2p radial function is proportional to r² exp(-r/2), evaluated at r=2
    # after cancelling its common exponential and normalization.
    assert hydrogen.central_field_radial(2, 1, exact("-1/2"), exact("-1/8"), 4, -1)
    assert not hydrogen.central_field_radial(2, 0, exact("-1/2"), exact("-1/8"), 4, -1)
