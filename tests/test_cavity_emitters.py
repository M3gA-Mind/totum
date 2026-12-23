"""What the cavity helpers refuse."""

import pytest

from totum import ChemError, exact, quantity, use


def test_a_cavity_needs_a_mode_and_emitters() -> None:
    light = use("quantum_light")
    um = quantity("1 um")
    with pytest.raises(ChemError, match="the volume must be above zero"):
        light.purcell_factor(um, exact(1), exact(100), 0 * um**3)
    with pytest.raises(ChemError, match="whole number of emitters"):
        light.emitters_in_a_box(exact(1), 0)
    assert not light.strongly_coupled(exact(1), exact(2), exact(2))
