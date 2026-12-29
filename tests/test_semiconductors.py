"""What `semiconductors` refuses, and where its formulas stop being the raw physics."""

from typing import Any

import pytest

from totum import ChemError, exact, quantity, use

ROOM = quantity("300 K")
NA, ND = quantity("1e17 cm^-3"), quantity("1e16 cm^-3")


def _silicon() -> tuple[Any, Any, Any]:
    sc = use("semiconductors")
    return sc, sc.intrinsic_carriers("Si", ROOM), sc.relative_permittivity("Si")


def test_a_crystal_that_is_not_in_the_table_is_refused_with_the_ones_that_are() -> None:
    sc = use("semiconductors")
    with pytest.raises(ChemError, match=r"no crystal called 'InP': choose from Si, Ge, GaAs"):
        sc.energy_gap("InP", ROOM)
    with pytest.raises(ChemError, match="no crystal called 'diamond'"):
        sc.printed_carriers("diamond")


def test_a_temperature_or_size_that_is_not_above_zero_is_refused_by_name() -> None:
    sc = use("semiconductors")
    with pytest.raises(ChemError, match="the temperature must be above zero: it is -300 K"):
        sc.intrinsic_carriers("Ge", -ROOM)
    with pytest.raises(ChemError, match="the thickness must be above zero"):
        sc.oxide_capacitance(exact("3.9"), quantity("0 nm"))
    with pytest.raises(ChemError, match="the beta must be above zero"):
        sc.channel_current(
            quantity("2 V"), quantity("1 V"), quantity("0.5 V"), quantity("-1 A V^-2")
        )
    with pytest.raises(ChemError, match="the mobility must be a quantity in m"):
        sc.einstein_diffusion(quantity("1 m"), ROOM)


def test_a_voltage_so_far_forward_that_no_layer_is_left_is_refused_not_given_a_width() -> None:
    sc, ni, eps = _silicon()
    with pytest.raises(ChemError, match="too far forward for a depletion layer"):
        sc.peak_field_formula(ROOM, quantity("0.75 V"), NA, ND, ni, eps)


def test_the_depletion_formula_is_off_where_a_side_is_not_emptied_over_two_debye_lengths() -> None:
    """With one side 1000 times lighter the heavy side drops under 2 kT/e, its carriers spill past
    the edge, and the formula is over 20% off. That is why the range is there."""
    sc, ni, eps = _silicon()
    heavy, light = quantity("1e17 cm^-3"), quantity("1e14 cm^-3")
    assert not sc.junction_peak_field.applies(ROOM, 0 * quantity("1 V"), heavy, light, ni, eps)
    assert abs(
        sc.junction_peak_field.gap(ROOM, 0 * quantity("1 V"), heavy, light, ni, eps)
    ) > exact("0.2")
    # Just inside, the share that the lighter side takes is 2.4 kT/e, and the formula holds to 5%.
    assert sc.junction_peak_field.applies(ROOM, 0 * quantity("1 V"), NA, ND, ni, eps)
    assert abs(sc.junction_peak_field.gap(ROOM, 0 * quantity("1 V"), NA, ND, ni, eps)) < exact(
        "0.05"
    )


def test_the_diode_range_stops_a_region_under_a_fifth_of_a_diffusion_length_wide() -> None:
    sc, ni, _ = _silicon()
    d_h, d_e = quantity("12 cm^2/s"), quantity("36 cm^2/s")
    l_h, l_e = quantity("35 um"), quantity("60 um")
    args = (ROOM, NA, ND, ni, d_h, d_e, l_h, l_e)
    assert sc.saturation_current_density.applies(
        *args, 10 * quantity("1 um"), 20 * quantity("1 um")
    )
    assert not sc.saturation_current_density.applies(*args, quantity("1 um"), quantity("20 um"))
    assert not sc.saturation_current_density.applies(*args, quantity("500 um"), quantity("20 um"))


def test_a_short_region_carries_a_current_that_goes_as_one_over_its_width() -> None:
    """A region much narrower than a diffusion length pulls in D / W: coth(x) goes as 1 / x."""
    sc, ni, _ = _silicon()
    d_h, d_e = quantity("12 cm^2/s"), quantity("36 cm^2/s")
    l_h, l_e = quantity("35 um"), quantity("60 um")

    def current(n_width: Any) -> Any:
        return sc.saturation_current_density.raw(
            ROOM, NA, ND, ni, d_h, d_e, l_h, l_e, n_width, quantity("480 um")
        )

    # Half the width, nearly twice the current: the hole part, 1 / width, is most of it.
    assert exact("1.8") < current(quantity("7 um")) / current(quantity("14 um")) < exact("2")


def test_the_square_law_range_stops_at_the_drain_voltage_and_at_a_gate_near_threshold() -> None:
    sc = use("semiconductors")
    beta, field, length = quantity("2.76 mA V^-2"), quantity("2.6e6 V m^-1"), quantity("10 um")
    vt, one = quantity("0.5 V"), quantity("1 V")
    args = (vt + one, one, vt, beta, length, field, ROOM)
    current = sc.channel_current(vt + one, one, vt, beta)
    assert sc.square_law.applies(current, *args)
    assert sc.square_law(current, *args)
    assert not sc.square_law(2 * current, *args)
    # 0.1 V above threshold is under 10 kT/e (0.26 V); a drain below the source is no drain.
    assert not sc.square_law.applies(
        current, vt + quantity("0.1 V"), one, vt, beta, length, field, ROOM
    )
    assert not sc.square_law.applies(current, vt + one, -one, vt, beta, length, field, ROOM)
    # Under 10 micrometres the critical field of silicon makes the velocity limit over 5%.
    assert not sc.square_law.applies(
        current, vt + one, one, vt, beta, quantity("1 um"), field, ROOM
    )


def test_a_channel_that_levels_off_is_the_square_law_over_one_plus_drain_over_ecl() -> None:
    sc = use("semiconductors")
    beta, field, length = quantity("2 mA V^-2"), quantity("1e6 V m^-1"), quantity("1 um")
    vt, gate, drain = quantity("0.7 V"), quantity("3 V"), quantity("1.1 V")
    law = sc.channel_current(gate, drain, vt, beta)
    raw = sc.velocity_limited_current.raw(gate, drain, vt, beta, length, field)
    assert abs(law / raw - (1 + drain / (field * length))) < exact("1e-12")
    # Past pinch-off the range ends: the search is not bracketed.
    assert not sc.velocity_limited_current.applies(gate, quantity("2.5 V"), vt, beta, length, field)


def test_a_common_source_stage_obeys_kirchhoffs_law_at_its_operating_point() -> None:
    sc = use("semiconductors")
    beta, vt = quantity("2.76 mA V^-2"), quantity("0.42 V")
    supply, load = quantity("5 V"), quantity("2 kohm")
    current, drain = sc.common_source_point(supply, load, quantity("2 V"), vt, beta)
    assert abs(current * load + drain - supply) < quantity("1 nV")
    assert drain < quantity("2 V") - vt  # linear: the load is heavy
    with pytest.raises(ChemError, match="the load must be a quantity in ohm"):
        sc.common_source_point(supply, quantity("2 V"), quantity("2 V"), vt, beta)


def test_the_schottky_barrier_refuses_an_ohmic_contact_and_a_flattened_step() -> None:
    """A metal whose work function is not above the affinity makes no barrier, and the law
    refuses a barrier below 3 kT, a bias that leaves less than 3 kT of it, and a barrier given as
    a voltage; with 0.8 eV at 300 K, j0 is A* T^2 times exp(-0.8 eV / kT)."""
    semi = use("semiconductors")
    law = semi.thermionic_emission_over_a_barrier
    barrier = quantity("0.8 eV")
    j0 = semi.schottky_saturation(barrier, ROOM)
    assert exact("3.8e-7") < j0 / quantity("1 A/cm^2") < exact("4e-7")
    assert law.applies(j0, quantity("0.2 V"), barrier, ROOM, 1)
    assert not law.applies(j0, quantity("0.75 V"), barrier, ROOM, 1)
    assert not law.applies(j0, quantity("0.2 V"), quantity("0.8 V"), ROOM, 1)
    with pytest.raises(ChemError, match="it is ohmic"):
        semi.schottky_barrier(quantity("4 eV"), quantity("4.05 eV"))
    with pytest.raises(ChemError, match="the temperature must be above zero"):
        semi.schottky_saturation(barrier, quantity("0 K"))
