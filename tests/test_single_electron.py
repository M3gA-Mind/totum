"""What single_electron refuses."""

import pytest

from totum import ChemError, quantity, use


def test_an_island_needs_whole_electrons_a_capacitance_and_enough_levels() -> None:
    island = use("single_electron")
    capacitance = quantity("1e-17 F")
    with pytest.raises(ChemError, match="the capacitance must be above zero"):
        island.charging_energy(0 * capacitance)
    with pytest.raises(ChemError, match="the electrons must be a whole number"):
        island.island_energy(1.5, capacitance)
    with pytest.raises(ChemError, match="mu\\(N\\) needs N of at least one"):
        island.electrochemical_potential(0, capacitance)
    with pytest.raises(ChemError, match="there are 1 levels, not enough for 2 electrons"):
        island.island_energy(2, capacitance, levels=(quantity("0 meV"),))
    with pytest.raises(ChemError, match="fewer than no extra electrons: -1"):
        island.island_energy(-1, capacitance)
