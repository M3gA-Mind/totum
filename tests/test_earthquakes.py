"""What the earthquake helpers refuse."""

import pytest

from totum import ChemError, exact, quantity, use


def test_an_earthquake_needs_a_slip_a_size_and_a_friction() -> None:
    quakes = use("earthquakes")
    with pytest.raises(ChemError, match="the slip must be above zero"):
        quakes.seismic_moment(quantity("30 GPa"), quantity("0 m"), quantity("1 km^2"))
    with pytest.raises(ChemError, match="the radius must be above zero"):
        quakes.stress_drop(quantity("1e18 N m"), quantity("0 m"))
    with pytest.raises(ChemError, match="friction cannot be below zero"):
        quakes.coulomb_stress_change(quantity("1 Pa"), quantity("1 Pa"), exact("-0.1"))
