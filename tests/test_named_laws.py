"""Programs for the laws that are named after people: cases that they do not try, and refusals."""

from collections.abc import Callable
from typing import Any

import pytest

from totum import ChemError, agrees, exact, quantity, use


def test_light_takes_longer_around_a_corner_and_in_glass() -> None:
    light, m = use("least_time"), quantity("1 m")
    start, corner, end = (0 * m, 0 * m), (3 * m, 0 * m), (3 * m, 4 * m)
    straight = light.light_time([start, end], [1])
    assert agrees(light.light_time([start, corner, end], [1, 1]) / straight, exact("7/5"))
    assert agrees(light.light_time([start, end], [exact("3/2")]) / straight, exact("3/2"))


def test_twice_the_wavelength_is_twice_the_photons_and_twice_the_current() -> None:
    metal, power = use("photocurrents"), quantity("1 mW")
    short, long = (metal.saturation_current(power, quantity(f"{n} nm"), 1) for n in (200, 400))
    assert agrees(long, 2 * short)


def test_levels_and_averages_of_an_ion_grow_with_its_charge() -> None:
    slopes = use("energy_slopes")
    assert slopes.hydrogen_level(1, 2, 3) == exact("-9/32")  # n = 4, so -z^2 / 32
    assert slopes.radial_average(1, 2, 3, -1) == exact("3/16")  # z / n^2


REFUSED: list[tuple[str, Callable[[Any], object], str]] = [
    ("crowd_correlations", lambda p: p.stiffening_spring(True), "a stiffness above zero"),
    ("crowd_correlations", lambda p: p.crowd({}, 4, "4"), "total of the places must be a whole"),
    ("least_time", lambda p: p.light_time([], [1]), "stops must be a non-empty list"),
    ("least_time", lambda p: p.into_glass(0), "index must be"),
    ("photocurrents", lambda p: p.saturation_current(1, 1, 1), "power must be a quantity in W"),
    ("energy_slopes", lambda p: p.hydrogen_level(-1, 0, 1), "need whole nodes"),
    ("energy_slopes", lambda p: p.radial_average(0, 0, 1, -3), "the integral blows up"),
]


@pytest.mark.parametrize(("program", "call", "message"), REFUSED)
def test_what_makes_no_sense_is_refused(
    program: str, call: Callable[[Any], object], message: str
) -> None:
    with pytest.raises(ChemError, match=message):
        call(use(program))
