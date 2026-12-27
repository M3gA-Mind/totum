"""What the dam breaks and the rotating waves refuse."""

from fractions import Fraction

import pytest

from totum import ChemError, Quantity, agrees, quantity, sqrt, use


def test_a_dam_break_needs_water_and_a_time_after_the_break() -> None:
    waves = use("shoaling_waves")
    with pytest.raises(ChemError, match="after the dam breaks"):
        waves.dam_break(quantity("2 m"), quantity("0 m"), quantity("0 s"))
    with pytest.raises(ChemError, match="after the dam breaks"):
        waves.dam_break(quantity("0 m"), quantity("0 m"), quantity("1 s"))


def test_rotating_waves_need_a_layer_a_turning_and_a_beta() -> None:
    flow = use("rotating_flow")
    with pytest.raises(ChemError, match="the depth must be above zero"):
        flow.deformation_radius(quantity("0 m"), quantity("1e-4 s^-1"))
    with pytest.raises(ChemError, match="the turning must be above zero"):
        flow.deformation_radius(quantity("4 km"), quantity("0 s^-1"))
    with pytest.raises(ChemError, match="the beta must be above zero"):
        flow.rossby_frequency(
            quantity("0 m^-1 s^-1"), quantity("1e-5 m^-1"), quantity("0 m^-1"), quantity("50 km")
        )


def test_stoker_dam_break_needs_still_water_shallower_than_the_reservoir() -> None:
    waves = use("shoaling_waves")
    five, one, ten = quantity("5 mm"), quantity("1 mm"), quantity("10 s")
    with pytest.raises(ChemError, match="reservoir deeper than the still water"):
        waves.wet_dam_break(one, five, quantity("0 m"), ten)
    with pytest.raises(ChemError, match="reservoir deeper than the still water"):
        waves.wet_dam_break(five, quantity("0 mm"), quantity("0 m"), ten)
    with pytest.raises(ChemError, match="reservoir deeper than the still water"):
        waves.wet_dam_break(five, one, quantity("0 m"), quantity("0 s"))
    with pytest.raises(ChemError, match="shallower than the reservoir"):
        waves.stoker_middle_speed(five, five)


def test_stoker_middle_state_lies_between_the_two_depths_and_rises_with_the_still_water() -> None:
    waves = use("shoaling_waves")
    g = use("constants").standard_gravity
    five = quantity("5 mm")
    shallow = waves.stoker_middle_speed(five, quantity("1 mm")) ** 2 / g
    deeper = waves.stoker_middle_speed(five, quantity("2.5 mm")) ** 2 / g
    assert quantity("1 mm") < shallow < deeper < five
    plus, minus = waves.riemann_invariants(quantity("0 m/s"), five)
    assert agrees(plus, -minus)
    assert agrees(plus, 2 * sqrt(g * five))


def test_stoker_brackets_very_shallow_still_water_and_refuses_shallower() -> None:
    waves = use("shoaling_waves")
    assert waves.stoker_middle_speed(quantity("1 m"), quantity("1e-31 m")) > quantity("0 m/s")
    with pytest.raises(ChemError, match="too shallow beside the reservoir"):
        waves.stoker_middle_speed(quantity("1 m"), quantity("1e-70 m"))


def test_stoker_middle_speed_keeps_a_measured_still_depth_marked() -> None:
    waves = use("shoaling_waves")
    metre = quantity("1 m").dimension
    still = Quantity(Fraction(1, 1000), metre, Fraction(1, 100000), measured=True)
    assert waves.stoker_middle_speed(quantity("5 mm"), still).measured
    assert not waves.stoker_middle_speed(quantity("5 mm"), quantity("1 mm")).measured


def test_gyres_need_a_beta_a_drag_and_a_basin() -> None:
    gyres = use("ocean_gyres")
    beta = quantity("2e-11 m^-1 s^-1")
    with pytest.raises(ChemError, match="the beta must be above zero"):
        gyres.sverdrup_transport(quantity("-1e-7 N m^-3"), 0 * beta)
    with pytest.raises(ChemError, match="the drag must be above zero"):
        gyres.stommel_width(quantity("0 s^-1"), beta)
    with pytest.raises(ChemError, match="the viscosity must be above zero"):
        gyres.munk_width(quantity("-10 m^2/s"), beta)
    with pytest.raises(ChemError, match="the width must be above zero"):
        gyres.western_intensification(quantity("4000 km"), quantity("0 km"))
    curl = quantity("-1e-7 N m^-3")
    assert gyres.sverdrup_balance(curl / beta, curl, beta)
    assert not gyres.sverdrup_balance(-curl / beta, curl, beta)
    assert not gyres.munk_layer.applies(
        quantity("8 km"), quantity("10 m^2/s"), -beta, quantity("4000 km")
    )
    # A curl in the wrong unit, or a width that is not a length, is outside every law.
    wrong = quantity("-1e-7 m/s^2")
    assert not gyres.sverdrup_balance.applies(wrong / beta, wrong, beta)
    with pytest.raises(ChemError, match="wind stress curl in N/m"):
        gyres.sverdrup_transport(wrong, beta)
    basin = quantity("4000 km")
    assert not gyres.stommel_layer.applies(quantity("5 s"), quantity("1e-7 s^-1"), beta, basin)
    assert not gyres.munk_layer.applies(quantity("8 s"), quantity("10 m^2/s"), beta, basin)
    assert not gyres.stommel_layer.applies(quantity("5 km"), quantity("10 m^2/s"), beta, basin)
    assert not gyres.munk_layer.applies(quantity("8 km"), quantity("1e-7 s^-1"), beta, basin)
