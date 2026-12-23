"""What the Fermi-resonance helpers refuse."""

import pytest

from totum import ChemError, quantity, use


def test_fermi_helpers_need_levels_above_zero_and_something_to_mix() -> None:
    spectra = use("molecular_spectra")
    with pytest.raises(ChemError, match="the first must be above zero"):
        spectra.fermi_dyad(quantity("0 cm^-1"), quantity("1300 cm^-1"), quantity("50 cm^-1"))
    with pytest.raises(ChemError, match="nothing to mix"):
        spectra.fermi_share(quantity("0 cm^-1"), quantity("0 cm^-1"))
