"""Flat wells in one dimension: cases beyond the program's own, and what they refuse."""

from types import SimpleNamespace
from typing import cast

import pytest

from totum import ChemError, Quantity, agrees, exact, quantity, use

NM, EV = quantity("1 nm"), quantity("1 eV")


@pytest.fixture(scope="module")
def wells() -> SimpleNamespace:
    return use("wells")


@pytest.fixture(scope="module")
def electron() -> Quantity:
    return cast(Quantity, use("particles").electron.mass)


def test_a_round_well_holds_what_the_second_level_of_a_flat_one_does(
    wells: SimpleNamespace,
) -> None:
    """Its wave starts at zero in the middle, as the odd waves of a flat well do.

    `nuclear_force` finds the depth on its own. The well is 30 fm wide and not 2 as in a deuteron,
    so that the particle is slow enough for `wells`.
    """
    force, particles = use("nuclear_force"), use("particles")
    proton, neutron = particles.proton.mass, particles.neutron.mass
    together = proton * neutron / (proton + neutron)
    radius, binding = quantity("30 fm"), quantity("10 keV")
    depth = force.well_depth(radius, binding, together)
    assert wells.levels_in_well(depth, 2 * radius, together) == 2
    energy = wells.well_energy(1, depth, 2 * radius, together)
    assert agrees(depth - energy, binding)
    assert not agrees(depth - energy, binding * exact("1.0001"))


def test_a_well_four_times_as_deep_and_half_as_wide_holds_the_same_levels(
    wells: SimpleNamespace, electron: Quantity
) -> None:
    """Only the depth times the width squared sets how many there are, and the share of each."""
    wide, narrow = (EV, NM), (4 * EV, NM / 2)
    assert wells.levels_in_well(*wide, electron) == wells.levels_in_well(*narrow, electron) == 2
    for level in (0, 1):
        energies = [wells.well_energy(level, *well, electron) for well in (wide, narrow)]
        assert agrees(4 * energies[0], energies[1])


def test_a_level_that_the_well_does_not_hold_is_outside_the_range(
    wells: SimpleNamespace, electron: Quantity
) -> None:
    assert wells.well_energy.applies(1, EV, NM, electron)
    assert not wells.well_energy.applies(2, EV, NM, electron)
    with pytest.raises(ChemError, match="does not cover this case"):
        wells.well_energy(2, EV, NM, electron)


def test_a_well_as_deep_as_the_second_level_of_a_box_is_too_close_to_call(
    wells: SimpleNamespace, electron: Quantity
) -> None:
    edge = wells.box_energy(1, electron, NM)
    with pytest.raises(ChemError, match="too close to call whether the well holds 1 or 2 levels"):
        wells.levels_in_well(edge, NM, electron)


@pytest.mark.parametrize("wrong", [(0 * EV, NM), (-EV, NM), (EV, 0 * NM), (EV, -NM)])
def test_a_well_needs_a_depth_and_a_width(
    wells: SimpleNamespace, electron: Quantity, wrong: tuple[object, object]
) -> None:
    with pytest.raises(ChemError, match="must be above zero"):
        wells.levels_in_well(*wrong, electron)


@pytest.mark.parametrize("level", [True, -1, exact("1/2")])
def test_a_level_of_a_flat_well_is_a_whole_number(
    wells: SimpleNamespace, electron: Quantity, level: object
) -> None:
    message = (
        "`level` must be a number, not True"
        if level is True
        else "an energy level is a whole number from 0 up"
    )
    with pytest.raises(ChemError, match=message):
        wells.well_energy(level, 10 * EV, NM, electron)
