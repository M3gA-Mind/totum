"""What unitary_gas refuses."""

import pytest

from totum import ChemError, quantity, use


def test_a_unitary_gas_needs_a_wave_number_and_a_mass_above_zero() -> None:
    gas = use("unitary_gas")
    with pytest.raises(ChemError, match="the wave_number must be above zero"):
        gas.fermi_energy(quantity("0 m^-1"), quantity("1e-26 kg"))
    with pytest.raises(ChemError, match="the mass must be above zero"):
        gas.fermi_energy(quantity("1e7 m^-1"), quantity("-1e-26 kg"))
    with pytest.raises(ChemError, match="the wave_number must be above zero"):
        gas.number_density(quantity("-1e7 m^-1"))
