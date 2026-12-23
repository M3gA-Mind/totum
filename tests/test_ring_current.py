"""What the storm and reconnection helpers refuse."""

import pytest

from totum import ChemError, quantity, use


def test_storms_need_an_energy_and_sheets_a_size() -> None:
    sphere = use("magnetospheres")
    with pytest.raises(ChemError, match="cannot be below zero"):
        sphere.ring_current_depression(quantity("-1 J"))
    with pytest.raises(ChemError, match="the diffusivity must be above zero"):
        sphere.lundquist_number(quantity("1 km"), quantity("1 km/s"), quantity("0 m^2/s"))
