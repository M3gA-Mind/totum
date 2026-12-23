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


def test_the_count_bound_is_reached_and_so_is_not_strict(
    wells: SimpleNamespace, electron: Quantity
) -> None:
    """A spike has no pull at all and still holds one level, sitting exactly on the bound.

    So the bound is `levels <= 1 + 2 m pull / hbar^2` and not `<`. A count is below two only when
    the weighted integral is itself below one; reaching one is not enough.
    """
    hbar = use("constants").reduced_planck

    # The pull whose weighted integral is one puts the bound exactly on two.
    on_two = hbar**2 / (2 * electron)
    assert agrees(wells.most_levels_on_a_line(on_two, electron), 2)

    # Just above it two levels are allowed, just below it they are not. So a weighted integral
    # that only reaches one does not force a count below two; it has to fall short of one.
    assert wells.a_well_on_a_line_holds_no_more_than_its_pull_allows(
        2, on_two * exact("1.01"), electron
    )
    assert not wells.a_well_on_a_line_holds_no_more_than_its_pull_allows(
        2, on_two * exact("0.99"), electron
    )
    assert not wells.a_well_on_a_line_holds_no_more_than_its_pull_allows(
        3, on_two * exact("1.01"), electron
    )


def test_a_well_of_no_shape_needs_a_pull_and_a_mass_above_zero(
    wells: SimpleNamespace, electron: Quantity
) -> None:
    with pytest.raises(ChemError, match="the pull of a well must be above zero"):
        wells.most_levels_on_a_line(0 * quantity("1 J m^2"), electron)
    with pytest.raises(ChemError, match="the mass must be above zero"):
        wells.most_levels_on_a_line(quantity("1 J m^2"), 0 * electron)


def test_an_empty_potential_is_not_claimed_to_hold_a_level(wells: SimpleNamespace) -> None:
    """Area zero is a borderline the sources do settle, but a potential that is zero everywhere
    has area zero too, so the law claims nothing there.
    """
    area = quantity("1 J m")
    assert wells.an_attractive_well_holds_a_level(0, 0 * area)
    assert not wells.an_attractive_well_holds_a_level(0, -area)
    assert wells.an_attractive_well_holds_a_level(1, -area)
