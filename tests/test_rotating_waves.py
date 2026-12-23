"""What the dam break and the rotating waves refuse."""

import pytest

from totum import ChemError, quantity, use


def test_a_dam_break_needs_water_and_a_time_after_the_break() -> None:
    waves = use("shoaling_waves")
    with pytest.raises(ChemError, match="after the dam breaks"):
        waves.dam_break(quantity("2 m"), quantity("0 m"), quantity("0 s"))
    with pytest.raises(ChemError, match="after the dam breaks"):
        waves.dam_break(quantity("0 m"), quantity("0 m"), quantity("1 s"))


def test_rotating_waves_need_a_layer_a_turning_and_a_beta() -> None:
    flow = use("rotating_flow")
    with pytest.raises(ChemError, match="the depth must be above zero"):
        flow.deformation_radius(quantity("0 m"), quantity("1e-4 s^-1"))
    with pytest.raises(ChemError, match="the turning must be above zero"):
        flow.deformation_radius(quantity("4 km"), quantity("0 s^-1"))
    with pytest.raises(ChemError, match="the beta must be above zero"):
        flow.rossby_frequency(
            quantity("0 m^-1 s^-1"), quantity("1e-5 m^-1"), quantity("0 m^-1"), quantity("50 km")
        )
