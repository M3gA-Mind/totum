"""What `invented_forces` refuses, and what its fences must not show."""

import math
from fractions import Fraction
from itertools import pairwise
from typing import Any

import pytest

from totum import ChemError, quantity, unknown
from totum.checking.library import use

pytestmark = pytest.mark.xdist_group("invented forces")


def test_a_force_names_its_parts_and_takes_exact_numbers() -> None:
    forces = use("invented_forces")
    with pytest.raises(ChemError, match="'wu' is not one of the parts 1, u, w, uu, uw, ww"):
        forces.force({"wu": 1})
    with pytest.raises(ChemError, match="with quotes"):
        forces.force({}, {"u": 0.5})
    with pytest.raises(ChemError, match="not an exact number"):
        forces.force({"u": True})


def test_a_shared_force_cannot_be_changed() -> None:
    """Every program that uses the library gets the same forces."""
    one = use("invented_forces").three_beats
    for parts in (one.along, one.sideways, one.properties):
        with pytest.raises(TypeError, match="does not support item assignment"):
            parts["1"] = 100
    assert use("invented_forces").three_beats.along["1"] == 1


def test_changing_the_numbers_given_to_a_force_does_not_change_it() -> None:
    parts = {"1": -4}
    one = use("invented_forces").force(parts)
    parts["1"] = 100
    assert one.along["1"] == -4


def test_drift_is_only_for_a_force_that_is_the_same_in_a_mirror() -> None:
    forces = use("invented_forces")
    for one in (forces.one_twist, forces.force({"u": 1}, {"w": 1, "uw": 2})):
        with pytest.raises(ChemError, match="there is no drift unless the force is the same in a"):
            forces.drift(one)
    assert forces.drift(forces.force({"1": -4, "u": -1})) == -1


@pytest.mark.parametrize("parts", [5, "u", ["u"], [("u", 1)]])
def test_parts_of_a_force_are_named(parts: object) -> None:
    with pytest.raises(ChemError, match="give the parts of a force by name"):
        use("invented_forces").force(parts)


@pytest.mark.parametrize("centre", [(0,), (0, 2, 0), 2, None, "02"])
def test_a_centre_is_two_numbers(centre: object) -> None:
    forces = use("invented_forces")
    with pytest.raises(ChemError, match="a steady pair is two exact numbers"):
        forces.fence(forces.force({"1": -4}), centre, 1)


@pytest.mark.parametrize("count", ["a", 0, -1, 2, 10.0, True, None])
def test_a_fence_has_a_whole_number_of_edges(count: object) -> None:
    forces = use("invented_forces")
    message = (
        "`count` must be a number, not True"
        if count is True
        else r"edges of a fence .* whole number of at least 3"
    )
    with pytest.raises(ChemError, match=message):
        forces.fence(forces.force({"1": -4}), (0, 2), 1, count)


@pytest.mark.parametrize("steps", [0, -1, 1.5, "3", True])
def test_a_path_is_followed_in_a_whole_number_of_steps(steps: object) -> None:
    forces = use("invented_forces")
    message = (
        "`steps` must be a number, not True"
        if steps is True
        else r"steps of a path .* whole number of at least 1"
    )
    with pytest.raises(ChemError, match=message):
        forces.follow(forces.three_beats, 3, 1, 1, steps)


@pytest.mark.parametrize("start", [0, -1])
def test_a_fence_starts_beyond_the_centre(start: int) -> None:
    forces = use("invented_forces")
    with pytest.raises(ChemError, match="has to start above 0 from the centre"):
        forces.fence(forces.force({"1": -4}), (0, 2), start)


@pytest.mark.parametrize("edges", [None, 5, [], [None], [(None,) * 4]])
def test_a_fence_is_a_list_of_edges(edges: object) -> None:
    forces = use("invented_forces")
    one, real = forces.one_twist, forces.fence(forces.one_twist, (-2, 1), 1, 40)
    with pytest.raises(ChemError, match="four marks of two exact numbers"):
        forces.crossing(one, (-2, 1), edges)
    for inner, outer in ((edges, real), (real, edges)):
        with pytest.raises(ChemError, match="four marks of two exact numbers"):
            forces.rhythm_between(one, (-2, 1), inner, outer)


@pytest.mark.parametrize("time", ["1", None])
def test_a_path_is_followed_for_a_number_of_seconds(time: object) -> None:
    forces = use("invented_forces")
    with pytest.raises(ChemError, match="time of a path has to be a number"):
        forces.follow(forces.three_beats, 3, 1, time, 10)


@pytest.mark.parametrize("u", ["a", None, 0.5])
def test_growth_and_turning_are_numbers(u: object) -> None:
    forces = use("invented_forces")
    with pytest.raises(ChemError, match="u and w have to be numbers"):
        forces.changes(forces.three_beats, u, 1)


def test_rhythms_are_looked_for_between_several_starts() -> None:
    forces = use("invented_forces")
    for starts in (1, None, "12", [1]):
        with pytest.raises(ChemError, match="give two or more starts"):
            forces.rhythms_shown(forces.turning_drag, (0, 2), starts)


def test_only_a_force_has_a_fence() -> None:
    forces = use("invented_forces")
    for one in (None, {"u": 1}):
        with pytest.raises(ChemError, match="is not a force, so make one with `force`"):
            forces.fence(one, (0, 2), 1)
        with pytest.raises(ChemError, match="is not a force, so make one with `force`"):
            forces.changes(one, 0, 2)


def test_a_fence_starts_and_ends_exactly_level_with_its_centre() -> None:
    """Rounding the start moved it off the level of 4/7, and such a fence never counted."""
    forces = use("invented_forces")
    one = forces.force(sideways={"w": -2, "uu": Fraction(3, 2)})
    centre, start = (Fraction(-4, 7), Fraction(4, 7)), Fraction("0.25")
    edges = forces.fence(one, centre, start, 100)
    assert edges[0][0] == edges[-1][3] == (centre[0] + start, centre[1])
    assert forces.rhythms_shown(one, centre, (start, Fraction("0.35")), 100) == 1


def test_fences_are_only_for_numbers_that_are_known() -> None:
    forces = use("invented_forces")
    one = forces.force({"1": -4, "u": unknown("a")})
    edges = forces.fence(forces.force({"1": -4}), (0, 2), 1, 20)
    refused = "needs a number for each part, and `u` is unknown"
    with pytest.raises(ChemError, match=refused):
        forces.crossing(one, (0, 2), edges)
    with pytest.raises(ChemError, match=refused):
        forces.fence(one, (0, 2), 1, 20)
    with pytest.raises(ChemError, match=refused):
        forces.neutral_order(one, 0, 2)
    with pytest.raises(ChemError, match=refused):
        forces.follow(one, 0, 2, 1, 10)


def test_starts_of_fences_go_outwards() -> None:
    """The same two fences, listed twice, showed one rhythm twice."""
    forces = use("invented_forces")
    out, further = Fraction("1.5"), Fraction("2.3")
    for starts in ((out, further, out, further), (further, out), (out, out)):
        with pytest.raises(ChemError, match="each start has to be further out than the one before"):
            forces.rhythms_shown(forces.one_twist, (-2, 1), starts)


def test_a_fence_can_come_edge_by_edge_and_numbers_as_text() -> None:
    forces = use("invented_forces")
    one = forces.turning_drag
    inner, outer = (forces.fence(one, (0, 2), start, 200) for start in (1, Fraction("2.5")))
    assert forces.crossing(one, (0, 2), iter(inner)) == 1
    assert forces.rhythm_between(one, ("0", "2"), iter(inner), iter(outer))


def test_parts_that_there_are_none_of_are_left_out() -> None:
    forces = use("invented_forces")
    assert forces.twists(forces.force({"u": 1}, {"uu": 0})) == []


def test_places_have_to_be_in_a_plane() -> None:
    forces, moving = use("invented_forces"), use("moving_bodies")
    metre, speed, mass = quantity("1 m"), quantity("1 m/s"), quantity("1 kg")
    one = moving.body(mass, (0 * metre,) * 3, (speed,) * 3)
    other = moving.body(mass, (metre,) * 3, (speed,) * 3)
    with pytest.raises(ChemError, match="places in a plane"):
        forces.pushes(forces.three_beats)(one, other)


def test_only_a_steady_pair_can_be_a_centre() -> None:
    forces = use("invented_forces")
    spring = forces.force({"1": -4})
    edges, refused = forces.fence(spring, (0, 2), 1, 20), "u = 0 and w = 1 do not stay as they are"
    with pytest.raises(ChemError, match=refused):
        forces.fence(spring, (0, 1), 1)
    with pytest.raises(ChemError, match=refused):
        forces.neutral_order(spring, 0, 1)
    with pytest.raises(ChemError, match=refused):
        forces.crossing(spring, (0, 1), edges)


def test_paths_have_to_go_around_the_centre() -> None:
    """A push that drives the pair apart has a steady pair that does not turn at all."""
    forces = use("invented_forces")
    driven = forces.force({"1": 4})
    with pytest.raises(ChemError, match="do not go round it"):
        forces.neutral_order(driven, 2, 0)


def test_a_path_that_flies_off_makes_no_fence() -> None:
    forces = use("invented_forces")
    with pytest.raises(ChemError, match="does not come back around the centre"):
        forces.fence(forces.one_twist, (-2, 1), 4)


def test_a_fence_that_no_push_closes_is_refused() -> None:
    """It used to follow such a path on and on, with numbers twice as long after each step."""
    forces = use("invented_forces")
    one, centre = (
        forces.force({}, {"w": -2, "uu": Fraction(3, 2)}),
        (Fraction(-4, 7), Fraction(4, 7)),
    )
    with pytest.raises(ChemError, match="no even push was found that closes the path"):
        forces.fence(one, centre, Fraction("0.4"), 40)


def test_a_fence_has_to_be_closed() -> None:
    forces = use("invented_forces")
    edges = forces.fence(forces.one_twist, (-2, 1), 1, 40)
    with pytest.raises(ChemError, match="start where the last one ends"):
        forces.crossing(forces.one_twist, (-2, 1), edges[:-1])


def test_a_fence_that_goes_around_twice_shows_nothing() -> None:
    forces = use("invented_forces")
    edges = forces.fence(forces.one_twist, (-2, 1), 1, 100)
    assert forces.crossing(forces.one_twist, (-2, 1), edges) == 1
    assert forces.crossing(forces.one_twist, (-2, 1), edges * 2) == 0


def test_an_edge_has_four_marks_of_two_numbers() -> None:
    """A fifth mark moved the end of an edge away from the next one, and the fence had gaps.

    Such a fence could show a rhythm under a spring with drag, which has none.
    """
    forces = use("invented_forces")
    one, centre = forces.one_twist, (-2, 1)
    edges = forces.fence(one, centre, 1, 100)
    further = [(*edge, edge[3]) for edge in edges]
    flat = [tuple(mark[:1] for mark in edge) for edge in edges]
    for wrong in (further, flat):
        with pytest.raises(ChemError, match="four marks of two exact numbers"):
            forces.crossing(one, centre, wrong)


def test_a_fence_of_wide_arcs_that_goes_around_twice_shows_nothing() -> None:
    """An edge of over a quarter turn could pass the place where rounds are counted unseen."""
    forces = use("invented_forces")
    one = forces.force({"1": -4, "u": -2}, {"1": 4, "w": -2})
    turns = [0, 45, 90, 135, 180, 225, 270, 315, 460, 495, 540, 585, 630, 675, 720]
    sizes = [0.1 + 0.005 * math.sin(math.radians(turn / 2)) for turn in turns]
    sizes[-1] = sizes[0]

    def mark(size: float, turn: float, lean: float) -> tuple[Fraction, Fraction]:
        x = size * (math.cos(turn) - lean * math.sin(turn))
        y = size * (math.sin(turn) + lean * math.cos(turn))
        return Fraction(round(x * 10**9), 10**9), 2 + Fraction(round(y * 10**9), 10**9)

    edges = []
    for (start, end), (near, far) in zip(pairwise(turns), pairwise(sizes), strict=True):
        a, b = math.radians(start), math.radians(end)
        lean = 4 / 3 * math.tan((b - a) / 4)
        edges.append((mark(near, a, 0), mark(near, a, lean), mark(far, b, -lean), mark(far, b, 0)))
    edges[-1] = (*edges[-1][:3], edges[0][0])
    assert forces.crossing(one, (0, 2), edges) == 0


def test_a_fence_works_whichever_way_it_is_listed() -> None:
    forces = use("invented_forces")
    edges = forces.fence(forces.one_twist, (-2, 1), 1, 100)
    backwards = [edge[::-1] for edge in edges[::-1]]
    assert forces.crossing(forces.one_twist, (-2, 1), backwards) == 1


def test_a_dented_fence_shows_nothing() -> None:
    """Moving one corner lets paths cross both ways beside it."""
    forces = use("invented_forces")
    edges = forces.fence(forces.one_twist, (-2, 1), 1, 100)
    (a, b, c, d), (_, f, g, h) = edges[10:12]
    d = (d[0] + (d[0] + 2) / 50, d[1] + (d[1] - 1) / 50)
    edges[10:12] = [(a, b, c, d), (d, f, g, h)]
    assert forces.crossing(forces.one_twist, (-2, 1), edges) == 0


def test_two_fences_show_a_rhythm_only_in_order_and_if_crossed_opposite_ways() -> None:
    forces = use("invented_forces")
    one, centre = forces.one_twist, (-2, 1)
    small, inner, outer = (
        forces.fence(one, centre, Fraction(start), 200) for start in ("0.5", "1.5", "2.3")
    )
    assert forces.rhythm_between(one, centre, inner, outer)
    assert not forces.rhythm_between(one, centre, outer, inner)
    assert not forces.rhythm_between(one, centre, small, inner)


def _turned(forces: Any, one: Any, along: dict[str, int], sideways: dict[str, int]) -> Any:
    """The force with some of its parts turned around."""
    return forces.force(
        {part: much * along.get(part, 1) for part, much in one.along.items()},
        {part: much * sideways.get(part, 1) for part, much in one.sideways.items()},
    )


def test_a_force_seen_in_a_mirror_has_as_many_rhythms() -> None:
    """A mirror turns w around, and the sideways push."""
    forces = use("invented_forces")
    flip = {"w": -1, "uw": -1}
    other = {part: -flip.get(part, 1) for part in ("1", "u", "w", "uu", "uw", "ww")}
    mirrored = _turned(forces, forces.one_twist, flip, other)
    assert mirrored != forces.one_twist
    assert forces.rhythms_shown(mirrored, (-2, -1), (1, Fraction("2.3")), 200) == 1
    assert forces.neutral_order(mirrored, -2, -1) == 2


def test_paths_followed_backwards_cross_the_same_fences_the_other_way() -> None:
    """Time backwards turns u and w around, and with them the drags and each place on a fence."""
    forces = use("invented_forces")
    one, flip = forces.one_twist, {"u": -1, "w": -1}
    backwards = _turned(forces, one, flip, flip)
    ways = []
    for start in (1, Fraction("2.3")):
        edges = forces.fence(one, (-2, 1), start, 200)
        turned = [tuple((-u, -w) for u, w in edge) for edge in edges]
        ways += [
            (forces.crossing(one, (-2, 1), edges), forces.crossing(backwards, (2, -1), turned))
        ]
    assert ways == [(1, -1), (-1, 1)]
    assert forces.neutral_order(backwards, 2, -1) == 2


@pytest.mark.parametrize(
    ("along", "sideways", "centre", "order"),
    [
        ({"1": -3, "u": -5, "uu": -2}, {"1": 1, "w": -3}, (-1, 1), 2),
        ({"1": 3, "u": 4, "uu": 4, "ww": -3}, {"uu": -2}, (-1, 1), 2),
        ({"1": -4, "u": -1}, {}, (0, 2), 0),
        ({"1": -4}, {}, (0, 2), None),
    ],
)
def test_neutral_orders_are_those_found_by_another_program(
    along: dict[str, int], sideways: dict[str, int], centre: tuple[int, int], order: int | None
) -> None:
    forces = use("invented_forces")
    assert forces.neutral_order(forces.force(along, sideways), *centre) == order
