"""Optical clock shifts: cases beyond the program's own, and what they refuse."""

from types import SimpleNamespace
from typing import cast

import pytest

from totum import ChemError, Quantity, agrees, exact, quantity, use

ROOM = quantity("300 K")
FIELD = quantity("1e6 V^2/m^2")


@pytest.fixture(scope="module")
def clocks() -> SimpleNamespace:
    return use("optical_clocks")


@pytest.fixture(scope="module")
def room_field(clocks: SimpleNamespace) -> Quantity:
    return cast(Quantity, clocks.blackbody_field_squared(ROOM))


def test_the_blackbody_field_follows_the_fourth_power_of_the_temperature(
    clocks: SimpleNamespace, room_field: Quantity
) -> None:
    """Doubling the temperature multiplies the mean square field by sixteen, exactly.

    The ratio is exact because the constants cancel: only the two temperatures are left, and both
    are whole numbers of kelvin.
    """
    hotter = clocks.blackbody_field_squared(2 * ROOM)
    assert agrees(hotter / room_field, 16)

    colder = clocks.blackbody_field_squared(ROOM / 10)
    assert agrees(room_field / colder, 10_000)


def test_a_cold_clock_carries_a_far_smaller_blackbody_shift(clocks: SimpleNamespace) -> None:
    """At liquid nitrogen temperature the shift is a 230th of its room-temperature size.

    This is the reason a clock gains by running cold. The factor is (300/77)^4, which is 230.42,
    and the constants cancel out of the ratio entirely.
    """
    polarizability = clocks.polarizability_in_si(exact(200))
    warm = clocks.field_shift(polarizability, clocks.blackbody_field_squared(ROOM))
    cold = clocks.field_shift(polarizability, clocks.blackbody_field_squared(quantity("77 K")))
    ratio = warm / cold
    assert ratio > 230
    assert ratio < 231


def test_the_recoil_shift_grows_with_the_square_of_the_frequency(clocks: SimpleNamespace) -> None:
    """Twice the frequency is four times the recoil, and twice the mass is half of it."""
    mass_, frequency = quantity("87 Da"), quantity("4.29e14 Hz")
    one = clocks.recoil_shift(frequency, mass_)
    assert agrees(clocks.recoil_shift(2 * frequency, mass_) / one, 4)
    assert agrees(clocks.recoil_shift(frequency, 2 * mass_) / one, exact("1/2"))


def test_a_heavier_atom_recoils_less(clocks: SimpleNamespace) -> None:
    """Ytterbium is twice strontium's mass, so it loses half as much to the same photon."""
    frequency = quantity("5.18e14 Hz")
    strontium = clocks.recoil_shift(frequency, quantity("86.909 Da"))
    ytterbium = clocks.recoil_shift(frequency, quantity("173.045 Da"))
    assert ytterbium < strontium


@pytest.mark.parametrize("temperature", ["0 K", "-1 K"])
def test_a_blackbody_needs_a_temperature_above_zero(
    clocks: SimpleNamespace, temperature: str
) -> None:
    with pytest.raises(ChemError, match="a temperature must be above zero"):
        clocks.blackbody_field_squared(quantity(temperature))


def test_a_field_shift_refuses_a_mean_square_below_zero(clocks: SimpleNamespace) -> None:
    """A mean square is a square, so there is no such field to ask about."""
    with pytest.raises(ChemError, match="a mean square field cannot be below zero"):
        clocks.field_shift(clocks.polarizability_in_si(exact(200)), -FIELD)


def test_a_fraction_needs_a_clock_frequency_above_zero(clocks: SimpleNamespace) -> None:
    with pytest.raises(ChemError, match="a clock frequency must be above zero"):
        clocks.fractional_shift(quantity("1 Hz"), 0 * quantity("1 Hz"))


@pytest.mark.parametrize(
    ("frequency", "mass_", "message"),
    [
        ("0 Hz", "87 Da", "a clock frequency must be above zero"),
        ("4.29e14 Hz", "0 Da", "the mass of an atom must be above zero"),
    ],
)
def test_a_recoil_needs_a_frequency_and_a_mass(
    clocks: SimpleNamespace, frequency: str, mass_: str, message: str
) -> None:
    with pytest.raises(ChemError, match=message):
        clocks.recoil_shift(quantity(frequency), quantity(mass_))


@pytest.mark.parametrize(
    "call",
    [
        "blackbody_field_squared",
        "polarizability_in_si",
    ],
)
def test_a_truth_value_is_not_a_number(clocks: SimpleNamespace, call: str) -> None:
    """Numeric arguments refuse truth values at the library boundary."""
    with pytest.raises(ChemError, match="must be a number, not True"):
        getattr(clocks, call)(True)


def test_the_blackbody_law_is_refused_past_the_peak(
    clocks: SimpleNamespace, room_field: Quantity
) -> None:
    """A level whose longest line is past the blackbody peak is outside the static range.

    Ten micrometres is just past the 9.66 um peak at 300 K, so it is refused, while nine is
    inside. This is the boundary itself, not a far-off case.
    """
    difference = clocks.polarizability_in_si(exact(261))
    shift = clocks.field_shift(difference, room_field)
    law = clocks.blackbody_radiation_shifts_a_clock_by_the_fourth_power_of_the_temperature
    assert law.applies(shift, difference, ROOM, quantity("9 um"))
    assert not law.applies(shift, difference, ROOM, quantity("10 um"))
