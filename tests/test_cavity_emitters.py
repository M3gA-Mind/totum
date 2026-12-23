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


def test_the_purcell_factor_is_a_ceiling_not_the_rate() -> None:
    """A mismatched emitter gives its light more slowly than F_P allows, which the law accepts;
    one faster than F_P allows is refused."""
    light = use("quantum_light")
    law = light.purcell_enhancement
    um = quantity("1 um")
    volume = um**3
    free = quantity("1e8 s^-1")
    top = light.purcell_factor(um, exact(1), exact(10000), volume) * free
    assert law(top, free, um, exact(1), exact(10000), volume)
    assert law(top / 2, free, um, exact(1), exact(10000), volume)
    assert not law(2 * top, free, um, exact(1), exact(10000), volume)
