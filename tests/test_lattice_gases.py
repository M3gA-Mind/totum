"""A tagged particle in the symmetric exclusion process on a line."""

import pytest

from totum import ChemError, agrees, exact, quantity, use


def test_the_tracer_spread_grows_as_the_square_root_of_time() -> None:
    gas = use("lattice_gases")
    rate, time = quantity("2 s^-1"), quantity("1e3 s")
    for density in (exact("1/4"), exact("1/2"), exact("3/4")):
        spread = gas.tracer_spread(density, rate, time)
        assert agrees(gas.tracer_spread(density, rate, 16 * time), 4 * spread)
        assert spread < gas.free_spread(rate, time)


def test_the_rate_and_the_time_enter_only_as_their_product() -> None:
    gas = use("lattice_gases")
    half = exact("1/2")
    one = gas.tracer_spread(half, quantity("1 s^-1"), quantity("400 s"))
    other = gas.tracer_spread(half, quantity("4 s^-1"), quantity("100 s"))
    assert agrees(one, other)


def test_the_tracer_spread_refuses_what_has_no_meaning() -> None:
    gas = use("lattice_gases")
    rate, time = quantity("1 s^-1"), quantity("1e4 s")
    for density in (0, 1, exact("3/2")):
        with pytest.raises(ChemError, match="share of full sites must be above 0 and below 1"):
            gas.tracer_spread(density, rate, time)
    with pytest.raises(ChemError, match="rate and the time must be above zero"):
        gas.tracer_spread(exact("1/2"), rate, 0 * time)
