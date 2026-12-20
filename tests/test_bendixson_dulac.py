"""`bendixson_dulac`: the library program that applies `no_closed_orbit` to known systems."""

import pytest

from totum import ChemError, unknown
from totum.checking.library import use

pytestmark = pytest.mark.xdist_group("bendixson dulac")


def test_the_divergence_of_a_spring_with_drag_is_minus_the_drag() -> None:
    x, y = unknown("x"), unknown("y")
    drag = unknown("drag", above=0)
    spread = use("bendixson_dulac").divergence([(x, y), (y, -x - drag * y)])
    assert bool(spread == -drag)


def test_unweighted_prey_and_predators_have_a_divergence_that_is_not_zero_everywhere() -> None:
    lib = use("bendixson_dulac")
    x, y, eat = unknown("x"), unknown("y"), unknown("eat", above=0)
    rates = lib.prey_and_predators(eat, 0, 0, x, y)
    with pytest.raises(ChemError, match="does not hold in every case"):
        bool(lib.divergence(rates) == 0)
