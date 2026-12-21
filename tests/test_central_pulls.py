"""`central_pulls`: false versions of its claims are refused, and what it proves says something."""

from fractions import Fraction
from pathlib import Path

import pytest

from totum import certificates, use
from totum.checking.checker import check
from totum.checking.library import LIBRARY
from totum.cli import main as totum

PROGRAM = LIBRARY / "motion/central_pulls.totum.py"

HEAD = """
c = use("central_pulls")
x, y, u, v = (unknown(name) for name in "xyuv")
mu, h, f, e = unknown("mu", above=0), unknown("h", above=0), unknown("f", above=0), unknown("E")
P, L, k = unknown("P"), unknown("L"), unknown("k")
w, z = unknown("w"), unknown("z")


@theorem
def claim():
    \"\"\"A claim to try.\"\"\"
"""


def tried(body: str) -> str:
    """What the checker says about a claim built on `central_pulls`: "shown", or why not."""
    result = check(HEAD + body, "claim.totum.py")
    return "shown" if result.ok else result.problems[0].message


def spin_under(pull: str) -> str:
    """What the checker says about the spin of three bodies that push each other as `pull` says."""
    return tried(
        f"    rates = c.moving(lambda i, j: {pull})\n"
        "    start = c.spin_at_start\n"
        "    return lasts(rates, always=[], never_falls=c.stays(c.total_spin, start), so=[],\n"
        "                 example=[*c.example_start, *c.example_no_pulls,\n"
        "                          *(s == 0 for s in start)]\n"
        "                )\n"
    )


# The example state of `central_pulls`: three bodies of mass 1 at (0, 0, 0), (3, 0, 0), (0, 4, 0),
# so that their distances are 3, 4, and 5.
PLACES = [(0, 0, 0), (3, 0, 0), (0, 4, 0)]


def sub(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(x - y for x, y in zip(a, b, strict=True))


def test_the_pulls_along_the_lines_keep_spin_and_momentum() -> None:
    along = "(c.places[j] - c.places[i]) * c.strengths[(min(i, j), max(i, j))]"
    assert spin_under(along) == "shown"


def test_a_pull_that_is_not_along_the_line_breaks_spin() -> None:
    """The same pull, turned a quarter round, makes each pair spin: spin is no longer kept.

    A case: all three masses 1, all three strengths 1, and the bodies at rest at (0, 0, 0),
    (3, 0, 0) and (0, 4, 0). Body i is pushed by (y, -x) of the vector to j. The turning of the
    three about the z axis is the sum of x a_y - y a_x over the bodies: below it is 50.
    """
    turning = 0
    for i, r in enumerate(PLACES):
        push = [0, 0]
        for j, other in enumerate(PLACES):
            if j != i:
                x, y, _ = sub(other, r)
                push[0] += y
                push[1] -= x
        turning += r[0] * push[1] - r[1] * push[0]
    assert turning == 50
    sideways = (
        "cross(c.places[j] - c.places[i], vector(0, 0, 1)) * c.strengths[(min(i, j), max(i, j))]"
    )
    refused = spin_under(sideways)
    assert "cannot show" in refused and "does not fall" in refused


def test_a_pull_that_is_not_equal_and_opposite_breaks_momentum() -> None:
    """Body i is pulled towards j, and j towards i, by unequal amounts: the pair gains momentum.

    A case: all masses and strengths 1, and body i pulled with the factor i + 1, from the same
    three places at rest. The total push on the three is the sum over i of (i + 1) times the sum of
    the vectors to the others: (3, 4, 0) + 2 (-6, 4, 0) + 3 (3, -8, 0) = (0, -12, 0), not 0.
    """
    total = [0, 0, 0]
    for i, r in enumerate(PLACES):
        for j, other in enumerate(PLACES):
            if j != i:
                for axis, step in enumerate(sub(other, r)):
                    total[axis] += (i + 1) * step
    assert total == [0, -12, 0]
    uneven = "(c.places[j] - c.places[i]) * c.strengths[(min(i, j), max(i, j))] * (i + 1)"
    result = tried(
        f"    rates = c.moving(lambda i, j: {uneven})\n"
        "    start = c.momentum_at_start\n"
        "    return lasts(rates, always=[], never_falls=c.stays(c.total_momentum, start), so=[],\n"
        "                 example=[*c.example_start, *c.example_no_pulls,\n"
        "                          *(s == 0 for s in start)]\n"
        "                )\n"
    )
    assert "cannot show" in result and "does not fall" in result


# Gravity with G = 60 on the same three places, and body a going at (1, 0, 0). Then the distance
# from a to b shrinks at 1 (a is 3 away and moves 1 towards b), and a to c does not change. So the
# pull's energy G / d rises at 60 / 9 = 20 / 3, and the energy of motion rises at v . a = 20 / 3.
RISE_OF_PULL_ENERGY = Fraction(60, 9)
RISE_OF_MOTION_ENERGY = Fraction(60 * 3, 27)


def test_the_wrong_sign_of_the_energy_is_refused() -> None:
    """Energy of motion plus the pull's energy, with + where - belongs, is not kept by gravity.

    The case above: energy of motion minus the pull's energy changes at 20/3 - 20/3 = 0, and with
    the wrong sign at 20/3 + 20/3 = 40/3, which is not 0.
    """
    assert RISE_OF_MOTION_ENERGY == RISE_OF_PULL_ENERGY == Fraction(20, 3)
    assert RISE_OF_MOTION_ENERGY - RISE_OF_PULL_ENERGY == 0
    assert Fraction(40, 3) == RISE_OF_MOTION_ENERGY + RISE_OF_PULL_ENERGY
    wrong = tried(
        "    with given(*(c.far2[p] > 0 for p in c.strengths)):\n"
        "        rates = c.central_motion(c.gravity)\n"
        "        m = c.masses\n"
        "        moving = c.added([m[i] * norm_squared(c.speeds[i]) / 2 for i in range(3)])\n"
        "        held = c.added([c.gravity_constant * m[p[0]] * m[p[1]] / sqrt(c.far2[p])\n"
        "                        for p in c.strengths])\n"
        "        energy = moving + held\n"
        "        start = c.energy_at_start\n"
        "    return lasts(rates, always=[], never_falls=[energy >= start, energy <= start],\n"
        "                 throughout=[sqrt(c.far2[p]) > 0 for p in c.strengths], so=[],\n"
        "                 example=[*c.example_start, c.gravity_constant == 60, start == 47])\n"
    )
    assert "cannot show" in wrong and "does not fall" in wrong


def test_energy_is_refused_for_a_pull_that_is_not_gravity() -> None:
    """A pull that grows with the distance is central, and it keeps spin, but not this energy.

    The case above, with every strength 1 in place of gravity: body a is pushed by (3, 4, 0), so
    the energy of motion rises at (1, 0, 0) . (3, 4, 0) = 3. The pull's energy still rises at 20/3,
    so the energy changes at 3 - 20/3 = -11/3, which is not 0.
    """
    rise_of_motion = 1 * 3 + 0 * 4
    assert rise_of_motion - RISE_OF_PULL_ENERGY == Fraction(-11, 3)
    result = tried(
        "    with given(*(c.far2[p] > 0 for p in c.strengths)):\n"
        "        rates = c.central_motion(lambda p: c.strengths[p])\n"
        "        energy = c.gravity_energy()\n"
        "        start = c.energy_at_start\n"
        "    return lasts(rates, always=[], never_falls=[energy >= start, energy <= start],\n"
        "                 throughout=[sqrt(c.far2[p]) > 0 for p in c.strengths], so=[],\n"
        "                 example=[*c.example_start, c.gravity_constant == 60, start == -47])\n"
    )
    assert "cannot show" in result and "does not fall" in result


def planet_floor(condition: str) -> str:
    """What the checker says about `d > f` at one moment, with `condition` as what f is given."""
    return tried(
        "    with given(x**2 + y**2 > 0):\n"
        "        d, _, energy = c.planet(x, y, u, v, mu)\n"
        f"        with given(x * v - y * u == h, energy <= e, e >= 0, {condition}):\n"
        "            assert show(h**2 <= d**2 * (u**2 + v**2), using=[(x * u + y * v) ** 2 >= 0])\n"
        "            here = c.spin_and_energy_keep_a_distance.where(\n"
        "                [(c.l2_spin, h**2), (c.r_far, d), (c.s_fast, u**2 + v**2),\n"
        "                 (c.mu_pull, mu), (c.e_top, e)]\n"
        "            )\n"
        "            assert show(h**2 <= 2 * e * d**2 + 2 * mu * d, using=[here])\n"
        "            if d > f:\n"
        "                return show(d > f)\n"
        "            return show(d > f, using=[e * (f - d) * (f + d) >= 0, mu * (f - d) >= 0])\n"
    )


def test_a_floor_that_is_small_enough_holds_and_one_that_is_too_large_does_not() -> None:
    """With 2 E f^2 + 2 mu f < 4 h^2 in place of h^2, the planet is not always beyond f.

    A case: x = 1, y = 0, u = 0, v = 1, mu = 1 gives spin h = 1 and distance 1, and the energy
    1/2 - 1 = -1/2 is at most E = 0. The floor f = 3/2 meets 2 * 0 + 2 * 1 * 3/2 = 3 < 4 = 4 h^2,
    and the distance 1 is not above f. (It does not meet the true condition: 3 < 1 is false.)
    """
    x, y, u, v, mu, f, e = 1, 0, 0, 1, 1, Fraction(3, 2), 0
    spin, distance = x * v - y * u, 1
    assert Fraction(u**2 + v**2, 2) - mu / distance <= e
    assert 2 * e * f**2 + 2 * mu * f < 4 * spin**2 and not distance > f
    assert not 2 * e * f**2 + 2 * mu * f < spin**2
    assert planet_floor("2 * e * f**2 + 2 * mu * f < h**2") == "shown"
    assert "cannot show" in planet_floor("2 * e * f**2 + 2 * mu * f < 4 * h**2")


def test_the_distance_lemma_is_refused_the_wrong_way_round() -> None:
    """The wrong way round, l2 >= 2 e r^2 + 2 mu r is false.

    A case: r = 100, l2 = 1/5, mu = 5, e = 10, s = 5. Then l2 <= r^2 s (1/5 <= 50000) and
    s / 2 - mu / r = 2.45 <= 10, but 2 e r^2 + 2 mu r = 201000 is above l2.
    """
    r, l2, mu, e, s = 100, Fraction(1, 5), 5, 10, 5
    assert l2 <= r**2 * s and Fraction(s, 2) - Fraction(mu, r) <= e
    assert not l2 >= 2 * e * r**2 + 2 * mu * r
    result = tried(
        "    with given(c.l2_spin <= c.r_far**2 * c.s_fast,\n"
        "               c.s_fast / 2 - c.mu_pull / c.r_far <= c.e_top):\n"
        "        return show(c.l2_spin >= 2 * c.e_top * c.r_far**2 + 2 * c.mu_pull * c.r_far)\n"
    )
    assert "does not hold in every case" in result


def test_the_lemmas_can_be_taken_with_where() -> None:
    lemmas = use("central_pulls")
    assert lemmas.spin_and_energy_keep_a_distance.statement


def certificate_words(program: Path, tmp: Path, capsys: pytest.CaptureFixture[str]) -> str:
    """What the second checker prints for the theorems of a program."""
    file = tmp / "proofs.json"
    assert totum(["--no-sorry", "--proofs", str(file), str(program)]) == 0
    capsys.readouterr()
    assert certificates.main([str(file)]) == 0
    return capsys.readouterr().out


def test_what_stays_is_shown_with_the_motion_and_not_as_zero(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """The second checker prints a claim with no left over as `0 == 0`, and then it checks nothing.

    So each claim that something stays is made with `lasts`, and its words say how each place and
    speed changes. The words are read here, as printed by `certificates`.
    """
    words = certificate_words(PROGRAM, tmp_path, capsys)
    assert "0 == 0" not in words
    for name in (
        "momentum_keeps_its_value_for_ever_for_any_central_pulls",
        "spin_keeps_its_value_for_ever_for_any_central_pulls",
        "gravity_keeps_the_energy_for_ever_while_no_two_meet",
        "a_planets_spin_stays_and_its_energy_never_rises_above_E",
        "a_planet_with_spin_never_comes_near_the_centre",
    ):
        part = words.split(f"\n{name}\n")[1].split("\n\n")[0]
        assert " changes at the rate " in part, name


def test_a_change_shown_to_be_zero_prints_as_zero_equals_zero(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """The test above can fail: `show(change(spin, rates) == 0)` is printed as `0 == 0`."""
    program = tmp_path / "zero.totum.py"
    program.write_text(
        'c = use("central_pulls")\n\n\n@theorem\ndef spin_shown_as_zero():\n'
        '    """Spin does not change, shown as a number and not by `lasts`."""\n'
        "    rates = c.central_motion(lambda pair: c.strengths[pair])\n"
        "    return show(change(c.total_spin[0], rates) == 0)\n",
        encoding="utf-8",
    )
    assert "0 == 0" in certificate_words(program, tmp_path, capsys)
