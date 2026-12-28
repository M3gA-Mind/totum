"""What `charged_colloids` refuses, and the DLVO law on a case its theorems do not try."""

import pytest

from totum import ChemError, quantity, use

ROOM = quantity("300 K")


def test_the_layers_refuse_no_salt_a_negative_depth_and_a_gap_inside_the_layers() -> None:
    """The law holds its own energy and not twice it; it refuses a gap under two Debye lengths
    and a charge given as a potential, and the helpers refuse an empty salt and a depth below
    the wall, with a message."""
    colloids = use("charged_colloids")
    law = colloids.dlvo_between_walls
    salt, surface, hamaker = quantity("0.01 mol/L"), quantity("-40 mV"), quantity("4e-20 J")
    gap = quantity("10 nm")
    energy = colloids.dlvo_energy(gap, surface, salt, ROOM, 78, hamaker)
    assert law(energy, gap, surface, salt, ROOM, 78, hamaker)
    assert not law(2 * energy, gap, surface, salt, ROOM, 78, hamaker)
    assert not law.applies(energy, quantity("2 nm"), surface, salt, ROOM, 78, hamaker)
    grahame = colloids.grahame_equation
    charge = colloids.grahame_charge(surface, salt, ROOM, 78)
    assert grahame.applies(charge, surface, salt, ROOM, 78)
    assert not grahame.applies(charge, charge, salt, ROOM, 78)
    with pytest.raises(ChemError, match="the salt must be above zero"):
        colloids.debye_length(quantity("0 mol/L"), ROOM, 78)
    with pytest.raises(ChemError, match="the depth must not be below zero"):
        colloids.gouy_chapman_potential(surface, quantity("-1 nm"), salt, ROOM, 78)
