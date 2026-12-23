"""Motion in phase space: false versions of its claims are refused, and its proofs say something."""

from pathlib import Path

import pytest

from totum import ChemError, agrees, exact, pi, show, unknown, use
from totum.certificates import read
from totum.checking.checker import check
from totum.checking.library import LIBRARY
from totum.cli import main as totum

PROGRAM = LIBRARY / "motion/hamiltonian_motion.totum.py"

# Two small shifts, (a, b) and (c, d), and the area between them.
HEAD = """
a, b, c, d = (unknown(name) for name in "abcd")
k, start = unknown("k"), unknown("start")
area = use("hamiltonian_motion").area((a, b), (c, d))


@theorem
def claim():
    \"\"\"A claim to try.\"\"\"
"""


def tried(body: str) -> str:
    """What the checker says about a claim on two small shifts: "shown", or why not."""
    result = check(HEAD + body, "claim.totum.py")
    return "shown" if result.ok else result.problems[0].message


def kept(rates: str, formula: str, more: str = "") -> str:
    """What the checker says about a formula that is to stay at its start."""
    return tried(
        f"    return lasts([{rates}], always=[],"
        f" never_falls=[{formula} >= start, start >= {formula}]{more})\n"
    )


def test_a_spring_keeps_areas_and_drag_does_not() -> None:
    assert kept("(a, b), (b, -k * a), (c, d), (d, -k * c)", "area") == "shown"
    refused = kept("(a, b), (b, -k * a - b), (c, d), (d, -k * c - d)", "area")
    assert "cannot show" in refused
    assert "does not fall" in refused


def test_the_distance_between_two_starts_is_not_kept() -> None:
    """Only the area stays. A patch is stretched as much as the motion likes."""
    assert "cannot show" in kept("(a, b), (b, -k * a)", "(a**2 + b**2)")


def test_a_motion_that_no_energy_gives_does_not_keep_areas() -> None:
    """The slope of a place in itself has to be minus that of its momentum, as one energy gives
    both. Here the place grows by itself, and nothing makes up for it."""
    assert "cannot show" in kept("(a, a + b), (b, -k * a), (c, c + d), (d, -k * c)", "area")


def test_a_step_that_moves_both_at_once_does_not_keep_areas() -> None:
    """The leapfrog moves one after the other. Each alone keeps areas, and both at once do not."""
    still = "(a, 0), (b, 0), (c, 0), (d, 0)"
    kick = "event([(b, b - k * a), (d, d - k * c)])"
    both = "event([(a, a + b), (b, b - k * a), (c, c + d), (d, d - k * c)])"
    assert kept(still, "area", f", events=[{kick}]") == "shown"
    assert "not kept by the event" in kept(still, "area", f", events=[{both}]")


def test_hamiltons_equations_of_a_spring() -> None:
    motion = use("hamiltonian_motion")
    q, p, mass, stiff = unknown("q"), unknown("p"), unknown("m", above=0), unknown("k")
    (place, speed), (momentum, force) = motion.hamilton(
        p**2 / (2 * mass) + stiff * q**2 / 2, (q,), (p,)
    )
    assert place is q
    assert momentum is p
    assert show(speed == p / mass)
    assert show(force == -stiff * q)


def test_each_place_needs_its_momentum() -> None:
    motion = use("hamiltonian_motion")
    q, p = unknown("q"), unknown("p")
    with pytest.raises(ValueError, match="shorter"):
        motion.hamilton(p**2 + q**2, (q,), ())


def test_an_area_turns_around_when_its_edges_swap() -> None:
    motion = use("hamiltonian_motion")
    one, other = (exact(3), exact(1)), (exact(1), exact(2))
    assert motion.area(one, other) == 5
    assert motion.area(other, one) == -5
    assert motion.volume([one, other]) == 5
    # Two edges that lie along each other have no area between them.
    assert motion.area(one, (exact(6), exact(2))) == 0


def test_the_loop_agrees_at_the_far_corner_of_the_range() -> None:
    """The most drag for the longest time, which the program does not try."""
    left = use("hamiltonian_motion").area_left
    half, four = exact("1/2"), exact(4)
    assert abs(left.raw(half, four) / left(half, four) - 1) < exact("1e-3")


def test_what_lies_outside_the_ranges_is_refused_in_words() -> None:
    motion = use("hamiltonian_motion")
    with pytest.raises(ChemError, match="up to 4"):
        motion.area_left(exact(0), exact(5))
    with pytest.raises(ChemError, match="Nothing rubs"):
        motion.patches_keep_their_area(exact(1), exact(1), exact("1/10"))


def test_the_proofs_about_areas_hold_the_motion_and_not_only_zero(tmp_path: Path) -> None:
    """A rate that is worked out before the proof is written leaves `0 == 0` in the file, and then
    nothing is checked again. So each claim that something stays is made with `lasts`."""
    file = tmp_path / "proofs.json"
    assert totum(["--no-sorry", "--proofs", str(file), str(PROGRAM)]) == 0
    book = read(file)
    shows = {one["name"]: one["shows"] for one in book["theorems"]}
    for name in (
        "a_patch_keeps_its_area_for_ever_under_any_energy",
        "no_patch_is_ever_squashed_flat",
        "areas_add_up_to_the_same_in_two_and_three_directions",
        "the_volume_stays_in_two_directions",
        "rubbing_shrinks_every_patch",
        "energy_stays_for_a_pendulum_a_planet_and_a_double_pendulum",
        "a_planet_and_a_chaotic_pendulum_keep_the_sum_of_areas",
        "leapfrog_steps_keep_every_area_however_many_there_are",
    ):
        assert shows[name], name
        for number in shows[name]:
            statement = book["statements"][number]
            # The leapfrog moves by events, and the others by rates.
            assert statement.get("rates"), name
            assert statement["always"] or statement["start"], name


def test_an_orbit_needs_a_turn_rate_above_zero() -> None:
    """Motion that never comes back encloses no area, so there is no action to speak of."""
    motion = use("hamiltonian_motion")
    for rate in ("0", "-1"):
        with pytest.raises(ChemError, match="a turn rate must be above zero"):
            motion.action(exact(1), exact(rate))


def test_a_turn_rate_must_be_a_number_and_not_a_truth_value() -> None:
    motion = use("hamiltonian_motion")
    with pytest.raises(ChemError, match="must be a number, not True"):
        motion.action(exact(1), True)


def test_the_action_scales_the_way_the_area_does() -> None:
    """Twice the energy is twice the action; twice the turn rate is half of it."""
    motion = use("hamiltonian_motion")
    one = motion.action(exact(1), exact(1))
    assert motion.action(exact(2), exact(1)) == 2 * one
    assert motion.action(exact(1), exact(2)) == one / 2

    # The area carries pi, so it is not exact and `==` would refuse to tell the two apart.
    assert agrees(motion.orbit_area(exact(1), exact(1)) / one, 2 * pi)


def test_the_slowness_boundary_is_one_orbit_in_a_hundred() -> None:
    """The adiabatic law takes a change of a hundredth of the turn rate squared, and no more.

    The program's own theorem shows a fast change refused; this pins the boundary itself, which is
    where a range is easiest to get wrong.
    """
    motion = use("hamiltonian_motion")
    law = motion.an_action_stays_when_its_parameter_changes_slowly
    half, turn = exact(1) / 2, exact(1)
    assert law.applies(half, half, turn / 100, turn)
    assert not law.applies(half, half, turn / 99, turn)

    # A change of nothing at all is as slow as it gets, and is inside.
    assert law.applies(half, half, exact(0), turn)

    # Slowness is set against the square of the turn rate: an orbit turning ten times more slowly
    # is refused the same hundredth, which would change it by a tenth of itself in each radian.
    slow = turn / 10
    assert law.applies(half, half, slow**2 / 100, slow)
    assert not law.applies(half, half, slow / 100, slow)

    # The action is kept to a hundredth, not exactly.
    assert law(half, half * exact("1.009"), turn / 100, turn)
    assert not law(half, half * exact("1.02"), turn / 100, turn)
