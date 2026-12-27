"""Monin-Obukhov similarity in the surface layer of the air."""

import pytest

from totum import ChemError, exact, quantity, use


@pytest.mark.library_program("bulk/boundary_layers")
def test_profiles_fall_in_warmed_air_and_rise_in_cooled_air() -> None:
    layers = use("boundary_layers")
    assert layers.monin_obukhov(exact("-1/5"))
    assert layers.momentum_profile(exact("-1/5")) < 1
    assert layers.heat_profile(exact("-1/5")) < exact("0.74")
    assert layers.monin_obukhov(exact("9/10"))
    assert not layers.monin_obukhov.applies(exact("-5/2"))
    assert not layers.monin_obukhov.applies(True)
    night = layers.obukhov_length(
        quantity("0.2 m/s"),
        quantity("280 K"),
        quantity("-30 W/m^2"),
        quantity("1.25 kg/m^3"),
        quantity("1005 J kg^-1 K^-1"),
        quantity("9.8 m s^-2"),
    )
    assert night > quantity("0 m")
    with pytest.raises(ChemError, match="neutral"):
        layers.obukhov_length(
            quantity("0.2 m/s"),
            quantity("280 K"),
            quantity("0 W/m^2"),
            quantity("1.25 kg/m^3"),
            quantity("1005 J kg^-1 K^-1"),
            quantity("9.8 m s^-2"),
        )
    with pytest.raises(ChemError, match="above -2 and below 1"):
        layers.momentum_profile(2)
