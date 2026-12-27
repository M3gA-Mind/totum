import pytest

from totum import ChemError, agrees, quantity, use


def test_skyrmion_exchange_floor_is_eight_pi_a_d() -> None:
    magnets = use("remembering_magnets")
    exchange, thickness = quantity("10e-12 J/m"), quantity("1 nm")
    floor = magnets.skyrmion_exchange_floor(exchange, thickness)
    # 8 pi * 1e-20 J = 2.513e-19 J.
    assert quantity("2.51e-19 J") < floor < quantity("2.52e-19 J")
    assert magnets.belavin_polyakov_floor(floor * 2, exchange, thickness)
    assert not magnets.belavin_polyakov_floor(floor / 2, exchange, thickness)
    assert not magnets.belavin_polyakov_floor.applies(floor, exchange, quantity("0 nm"))
    with pytest.raises(ChemError, match="does not cover this case"):
        magnets.belavin_polyakov_floor(floor, -exchange, thickness)


def test_bubble_skyrmion_wall_grows_with_radius_and_falls_with_dmi() -> None:
    magnets = use("remembering_magnets")
    a, k, d = quantity("16e-12 J/m"), quantity("510e3 J/m^3"), quantity("1 nm")
    radius = quantity("1 um")
    low, high = quantity("1e-3 J/m^2"), quantity("3e-3 J/m^2")
    energy = magnets.bubble_skyrmion_energy(radius, d, a, k, low)
    assert agrees(magnets.bubble_skyrmion_energy(2 * radius, d, a, k, low), 2 * energy)
    assert magnets.bubble_skyrmion_energy(radius, d, a, k, high) < energy
    assert agrees(
        magnets.bubble_skyrmion_energy(radius, d, a, k, -low), energy
    )  # either handedness, the favoured one
    law = magnets.a_bubble_skyrmion_costs_its_wall
    assert law(energy, radius, d, a, k, low)
    assert not law(2 * energy, radius, d, a, k, low)


def test_bubble_skyrmion_law_refuses_small_skyrmions_and_strong_dmi() -> None:
    law = use("remembering_magnets").a_bubble_skyrmion_costs_its_wall
    a, k, d = quantity("16e-12 J/m"), quantity("510e3 J/m^3"), quantity("1 nm")
    energy = quantity("1e-17 J")
    assert law.applies(energy, quantity("1 um"), d, a, k, quantity("1e-3 J/m^2"))
    assert not law.applies(energy, quantity("50 nm"), d, a, k, quantity("1e-3 J/m^2"))
    assert not law.applies(energy, quantity("1 um"), d, a, k, quantity("4e-3 J/m^2"))
    assert not law.applies(energy, quantity("1 um"), d, a, 0 * k, quantity("1e-3 J/m^2"))
