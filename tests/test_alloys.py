"""Alloys, on cases and refusals that the library program does not try itself."""

import pytest

from totum import ChemError, exact, quantity, use


def test_a_spinodal_above_the_critical_temperature_is_refused_and_says_why() -> None:
    alloys = use("alloys")
    with pytest.raises(ChemError, match="no spinodal at or above the critical temperature"):
        alloys.spinodal(quantity("12 kJ/mol"), quantity("800 K"))


def test_a_binodal_is_refused_at_the_critical_temperature_and_far_below_it() -> None:
    alloys = use("alloys")
    omega = quantity("12 kJ/mol")
    with pytest.raises(ChemError, match="no binodal at or above the critical temperature"):
        alloys.binodal(omega, alloys.critical_temperature(omega))
    with pytest.raises(ChemError, match="below 1/14 of the critical one"):
        alloys.binodal(omega, alloys.critical_temperature(omega) / 20)


def test_a_heat_of_mixing_that_is_not_above_zero_has_no_critical_temperature() -> None:
    alloys = use("alloys")
    with pytest.raises(ChemError, match="omega must be above zero"):
        alloys.critical_temperature(quantity("-3 kJ/mol"))


def test_the_binodal_is_symmetric_and_sits_outside_the_spinodal_at_every_temperature_tried() -> (
    None
):
    alloys = use("alloys")
    omega = quantity("10 kJ/mol")
    critical = alloys.critical_temperature(omega)
    for share in ("0.3", "0.6", "0.95"):
        temperature = critical * exact(share)
        low, high = alloys.binodal(omega, temperature)
        assert high - low <= exact(1) / 2**39
        assert low < alloys.spinodal(omega, temperature)[0]
        # The mixing energy is the same at both edges of the gap.
        edge = (low + high) / 2
        one = alloys.mixing_energy(edge, omega, temperature)
        other = alloys.mixing_energy(1 - edge, omega, temperature)
        assert abs(one - other) < quantity("1e-6 J/mol")


def test_the_lever_rule_refuses_an_alloy_outside_its_two_phases() -> None:
    alloys = use("alloys")
    with pytest.raises(ChemError, match="must lie between those of the phases"):
        alloys.lever_fraction(exact("1/2"), exact("3/5"), exact("4/5"))


def test_a_lens_outside_the_melting_points_is_refused_and_a_swapped_pair_too() -> None:
    alloys = use("alloys")
    with pytest.raises(ChemError, match="the lens is between the melting points"):
        alloys.ideal_lens("Cu", "Ni", quantity("1300 K"))
    with pytest.raises(ChemError, match="Ni must melt at a lower temperature than Cu"):
        alloys.ideal_lens("Ni", "Cu", quantity("1500 K"))
    with pytest.raises(ChemError, match="Fe is not listed"):
        alloys.ideal_lens("Fe", "Ni", quantity("1500 K"))


def test_the_liquidus_is_above_the_solidus_for_every_share_tried() -> None:
    alloys = use("alloys")
    for share in ("1/10", "1/3", "1/2", "4/5"):
        liquidus = alloys.liquidus_temperature("Cu", "Ni", exact(share))
        solidus = alloys.solidus_temperature("Cu", "Ni", exact(share))
        assert solidus[1] < liquidus[0]


def test_a_share_of_an_alloy_outside_zero_to_one_is_refused() -> None:
    alloys = use("alloys")
    with pytest.raises(ChemError, match="the share must be above 0 and below 1"):
        alloys.liquidus_temperature("Cu", "Ni", exact("1"))
    with pytest.raises(ChemError, match="the share by mass must be from 0 to 1"):
        alloys.atoms_per_mass(exact("2"), "Cu", "Ni")


def test_the_eutectic_lies_below_both_melting_points_and_between_the_pure_metals() -> None:
    alloys = use("alloys")
    for pair in (("Bi", "Cd"), ("Pb", "Sn")):
        share, temperature = alloys.eutectic(*pair)
        assert 0 < share < 1
        assert temperature < alloys.METALS[pair[0]].melts
        assert temperature < alloys.METALS[pair[1]].melts


def test_a_metal_without_a_radius_is_refused_by_the_size_rule() -> None:
    alloys = use("alloys")
    with pytest.raises(ChemError, match="radii are listed for"):
        alloys.size_difference("Cu", "Pb")
