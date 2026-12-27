"""Domains after a quench: a round one shrinking by its curvature, and how fast they grow."""

from itertools import pairwise

import pytest

from totum import ChemError, agrees, exact, quantity, use


def test_a_round_domain_loses_area_at_a_steady_rate() -> None:
    order = use("landau_order")
    radius, mobility = quantity("2 um"), quantity("1e-12 m^2/s")
    gone = order.collapse_time(radius, mobility, 2)
    # In a plane, pi R^2 falls by the same amount in each quarter of the time.
    areas = [order.shrunk_radius(radius, mobility, 2, gone * exact(n) / 4) ** 2 for n in range(4)]
    steps = [a - b for a, b in pairwise(areas)]
    assert all(agrees(step, radius**2 / 4) for step in steps)


def test_more_dimensions_collapse_faster() -> None:
    order = use("landau_order")
    radius, mobility = quantity("1 um"), quantity("1e-12 m^2/s")
    times = [order.collapse_time(radius, mobility, d) for d in (2, 3, 4)]
    assert agrees(times[0], 2 * times[1]) and agrees(times[0], 3 * times[2])


def test_the_coarsening_programs_refuse_what_has_no_meaning() -> None:
    order = use("landau_order")
    radius, mobility = quantity("1 um"), quantity("1e-12 m^2/s")
    with pytest.raises(ChemError):
        order.collapse_time(radius, mobility, 1)
    with pytest.raises(ChemError):
        order.collapse_time(radius, mobility, True)
    with pytest.raises(ChemError):
        order.shrunk_radius(radius, mobility, 2, quantity("1 s"))
