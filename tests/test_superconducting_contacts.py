"""What superconducting_contacts refuses."""

import pytest

from totum import ChemError, quantity, use


def test_a_contact_needs_a_gap_a_barrier_and_an_energy_from_the_fermi_level() -> None:
    contacts = use("superconducting_contacts")
    gap = quantity("1 meV")
    with pytest.raises(ChemError, match="the gap must be above zero"):
        contacts.reflections(gap, 0 * gap, 0)
    with pytest.raises(ChemError, match="not below zero"):
        contacts.reflections(-gap, gap, 0)
    with pytest.raises(ChemError, match="the barrier strength Z is not below zero"):
        contacts.conductance_ratio(gap, gap, -1)
    with pytest.raises(ChemError, match="`barrier` must be a number, not True"):
        contacts.conductance_ratio(gap, gap, True)
