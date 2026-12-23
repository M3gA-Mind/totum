"""What coupled_oscillators refuses, and the order parameter between its tested cases."""

import pytest

from totum import ChemError, agrees, exact, quantity, use


def test_kuramoto_onset_and_order_refuse_a_spread_or_coupling_that_is_not_positive() -> None:
    kuramoto = use("coupled_oscillators")
    width = quantity("2 s^-1")
    with pytest.raises(ChemError, match="the width must be above zero"):
        kuramoto.lorentzian_density(0 * width, 0 * width)
    with pytest.raises(ChemError, match="the peak_density must be above zero"):
        kuramoto.critical_coupling(quantity("0 s"))
    with pytest.raises(ChemError, match="the coupling must be above zero"):
        kuramoto.lorentzian_order(-width, width)
    assert agrees(kuramoto.lorentzian_order(4 * width, width) ** 2, exact("1/2"))
    assert not kuramoto.lorentzian_synchrony.applies(exact("1/2"), width, width)
