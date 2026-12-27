"""What the earthquake helpers refuse."""

import pytest

from totum import ChemError, exact, quantity, use


def test_an_earthquake_needs_a_slip_a_size_and_a_friction() -> None:
    quakes = use("earthquakes")
    with pytest.raises(ChemError, match="the slip must be above zero"):
        quakes.seismic_moment(quantity("30 GPa"), quantity("0 m"), quantity("1 km^2"))
    with pytest.raises(ChemError, match="the radius must be above zero"):
        quakes.stress_drop(quantity("1e18 N m"), quantity("0 m"))
    with pytest.raises(ChemError, match="friction cannot be below zero"):
        quakes.coulomb_stress_change(quantity("1 Pa"), quantity("1 Pa"), exact("-0.1"))


def test_counts_need_a_b_value_and_aftershocks_need_a_time_after_the_shock() -> None:
    quakes = use("earthquakes")
    day = quantity("1 day")
    k, c = quantity("10 day^-1"), quantity("0.1 day")
    with pytest.raises(ChemError, match="the b-value must be above zero"):
        quakes.gutenberg_richter_count(4, 0, 2)
    with pytest.raises(ChemError, match="the time must not be before the mainshock"):
        quakes.omori_utsu_rate(k, c, 1, -day)
    with pytest.raises(ChemError, match="the c-value must be a time"):
        quakes.omori_utsu_rate(k, exact("0.1"), 1, day)
    with pytest.raises(ChemError, match="the p-value must be above zero"):
        quakes.omori_utsu_count(k, c, 0, day)
    # With p = 1 the rate halves when c + t doubles.
    first = quakes.omori_utsu_rate(k, c, 1, quantity("0.4 day"))
    later = quakes.omori_utsu_rate(k, c, 1, quantity("0.9 day"))
    assert abs(first / later - 2) < exact("1e-9")
    assert not quakes.gutenberg_richter.applies(-1, 4, 1, 2)
