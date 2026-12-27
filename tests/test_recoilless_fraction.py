"""The share of gamma rays a nucleus in a crystal gives out without recoil."""

import pytest

from totum import ChemError, exact, quantity, use


@pytest.mark.library_program("nuclei/gamma_decay")
def test_a_stiffer_colder_crystal_gives_more_recoilless_photons() -> None:
    gamma = use("gamma_decay")
    energy, mass_ = quantity("23.87 keV"), quantity("2e-25 kg")
    stiff, soft, cold = quantity("500 K"), quantity("200 K"), quantity("0 K")
    assert gamma.lamb_moessbauer(energy, mass_, stiff, cold)
    assert gamma.lamb_moessbauer(energy, mass_, soft, quantity("20 K"))
    assert gamma.recoilless_fraction(energy, mass_, soft, cold) < gamma.recoilless_fraction(
        energy, mass_, stiff, cold
    )
    assert not gamma.lamb_moessbauer.applies(energy, mass_, soft, quantity("21 K"))
    assert not gamma.lamb_moessbauer.applies(energy, mass_, soft, quantity("1 m"))
    with pytest.raises(ChemError, match="Debye temperature above zero"):
        gamma.mean_square_displacement(mass_, quantity("0 K"), cold)
    assert exact(0) < gamma.mean_square_displacement(mass_, stiff, cold) / quantity("1 m^2")
