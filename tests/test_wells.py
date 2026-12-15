"""Flat wells in one dimension: cases beyond the program's own, and what they refuse."""

import pytest

from totum import ChemError, agrees, exact, quantity, use

WELLS = use("wells")
ELECTRON = use("particles").electron.mass
NM, EV = quantity("1 nm"), quantity("1 eV")


def test_a_round_well_holds_what_the_second_level_of_a_flat_one_does() -> None:
    """Its wave starts at zero in the middle, as the odd waves of a flat well do.

    `nuclear_force` finds the depth on its own. The well is 30 fm wide and not 2 as in a deuteron,
    so that the particle is slow enough for `wells`.
    """
    force, particles = use("nuclear_force"), use("particles")
    proton, neutron = particles.proton.mass, particles.neutron.mass
    together = proton * neutron / (proton + neutron)
    radius, binding = quantity("30 fm"), quantity("10 keV")
    depth = force.well_depth(radius, binding, together)
    assert WELLS.levels_in_well(depth, 2 * radius, together) == 2
    energy = WELLS.well_energy(1, depth, 2 * radius, together)
    assert agrees(depth - energy, binding)
    assert not agrees(depth - energy, binding * exact("1.0001"))


def test_a_well_four_times_as_deep_and_half_as_wide_holds_the_same_levels() -> None:
    """Only the depth times the width squared sets how many there are, and the share of each."""
    wide, narrow = (EV, NM), (4 * EV, NM / 2)
    assert WELLS.levels_in_well(*wide, ELECTRON) == WELLS.levels_in_well(*narrow, ELECTRON) == 2
    for level in (0, 1):
        energies = [WELLS.well_energy(level, *well, ELECTRON) for well in (wide, narrow)]
        assert agrees(4 * energies[0], energies[1])


def test_a_level_that_the_well_does_not_hold_is_outside_the_range() -> None:
    assert WELLS.well_energy.applies(1, EV, NM, ELECTRON)
    assert not WELLS.well_energy.applies(2, EV, NM, ELECTRON)
    with pytest.raises(ChemError, match="does not cover this case"):
        WELLS.well_energy(2, EV, NM, ELECTRON)


def test_a_well_as_deep_as_the_second_level_of_a_box_is_too_close_to_call() -> None:
    edge = WELLS.box_energy(1, ELECTRON, NM)
    with pytest.raises(ChemError, match="too close to call whether the well holds 1 or 2 levels"):
        WELLS.levels_in_well(edge, NM, ELECTRON)


@pytest.mark.parametrize("wrong", [(0 * EV, NM), (-EV, NM), (EV, 0 * NM), (EV, -NM)])
def test_a_well_needs_a_depth_and_a_width(wrong: tuple[object, object]) -> None:
    with pytest.raises(ChemError, match="must be above zero"):
        WELLS.levels_in_well(*wrong, ELECTRON)


@pytest.mark.parametrize("level", [True, -1, exact("1/2")])
def test_a_level_of_a_flat_well_is_a_whole_number(level: object) -> None:
    with pytest.raises(ChemError, match="an energy level is a whole number from 0 up"):
        WELLS.well_energy(level, 10 * EV, NM, ELECTRON)
