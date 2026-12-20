"""What a search finds about a motion, and that nothing false comes out of it."""

import random
from fractions import Fraction
from textwrap import dedent

import pytest

from totum import (
    ChemError,
    certificates,
    change,
    det,
    kept,
    matrix,
    quantity,
    reasons,
    rising,
    sqrt,
    unknown,
    use,
)
from totum import given as assuming
from totum.checking.checker import Result, check
from totum.checking.evidence import gather
from totum.checking.library import LIBRARY, check_once
from totum.prover import Unknown, _is_plain_zero, _value, _written_out
from totum.prover.witness.book import Book

x, v, k = unknown("x"), unknown("v"), unknown("k", above=0)
a, b, c = unknown("a"), unknown("b"), unknown("c")
SPRING = [(x, v), (v, -k * x)]
RUBBING = [(x, v), (v, -x - v)]

far, speed = unknown("R", "m", above=0), unknown("u", "m/s")
pull = unknown("G M", "m^3 s^-2", above=0)
FALL = [(far, speed), (speed, -pull / far**2)]


def test_the_search_words_are_words_of_the_language() -> None:
    """They are in `totum.language` with the rest of the vocabulary, and are the same there."""
    from totum import language

    assert (language.kept, language.rising, language.reasons) == (kept, rising, reasons)


def texts(found: list[Unknown]) -> list[str]:
    return [str(one) for one in found]


def same(one: Unknown, other: object) -> bool:
    """Whether two formulas are the same. To ask for a proof with == fails if they are not."""
    return not _written_out((one - other).top)


def test_finds_the_energy_of_a_spring() -> None:
    assert texts(kept(SPRING)) == ["x^2 k + v^2"]


def test_finds_the_energy_of_a_fall_from_parts_in_the_rates() -> None:
    """One over R is a part, as the rate divides by it. What has another unit is not added."""
    [energy] = kept(FALL)
    assert same(energy, 2 * pull / far - speed**2) or same(energy, speed**2 - 2 * pull / far)


def test_finds_both_that_a_turning_body_keeps() -> None:
    """The equations of Euler for a body without forces on it, for three moments of inertia."""
    motion = [(a, b * c), (b, -2 * a * c), (c, a * b)]
    found = kept(motion)
    assert texts(found) == ["2 a^2 + b^2", "a^2 - c^2"]


def test_finds_an_energy_with_a_cube_in_it() -> None:
    """The stars in a galaxy, as Henon and Heiles simplified them."""
    y, u, w = unknown("y"), unknown("y'"), unknown("x'")
    motion = [(x, w), (y, u), (w, -x - 2 * x * y), (u, -y - x**2 + y**2)]
    assert texts(kept(motion)) == ["3 x^2 + 6 x^2 y + 3 y^2 - 2 y^3 + 3 y'^2 + 3 x'^2"]


def test_finds_what_points_along_an_orbit() -> None:
    """Spin, energy, and the vector of Laplace, with a root in the rates."""
    right, up = unknown("x", above=0), unknown("y")
    across, rise = unknown("x'"), unknown("y'")
    r = sqrt(right**2 + up**2)
    motion = [(right, across), (up, rise), (across, -right / r**3), (rise, -up / r**3)]
    found = kept(motion, made_of=[right, up, across, rise, 1 / r])
    spin = right * rise - up * across
    assert len(found) == 4
    assert same(found[0], spin)
    assert any(same(one, 2 / r - across**2 - rise**2) for one in found)
    assert any(same(one, right / r - rise * spin) for one in found)


def test_kept_finds_carters_constant_from_kerr_geodesics() -> None:
    geodesics, einstein = use("geodesics"), use("einstein_equations")
    coordinates = tuple(unknown(name) for name in ("t", "r", "u", "phi"))
    _, r, u, _ = coordinates
    momenta = tuple(unknown("p_" + name) for name in ("t", "r", "u", "phi"))
    p_t, _, p_u, p_phi = momenta
    mass, spin = unknown("M", above=0), unknown("a")
    delta = r**2 - 2 * mass * r + spin**2
    metric = einstein.kerr(mass, spin)

    with (
        gather("discovery", test_kept_finds_carters_constant_from_kerr_geodesics.__code__),
        assuming(spin**2 < mass**2, r > mass, delta > 0, u > -1, u < 1),
    ):
        [found] = geodesics.discover_carters_constant(mass, spin, coordinates, momenta)
        shell = geodesics.mass_shell(metric, coordinates, momenta)
        motion = geodesics.rates(metric, coordinates, momenta)
        assert same(change(found, motion), 0)
        # Hide the metric's factor information to check the result against the generic inverse.
        with assuming(det(matrix(*metric(*coordinates))) < 0):
            generic_shell = geodesics.mass_shell(lambda *q: metric(*q), coordinates, momenta)
            assert same(shell, generic_shell)
        # Carter's Q, with p_theta^2 = (1 - u^2) p_u^2 and mu^2 = -shell.
        q = (1 - u**2) * p_u**2 + u**2 * (p_phi**2 / (1 - u**2) - spin**2 * (shell + p_t**2))
        # The search includes the already kept p_phi^2, and may choose either sign.
        assert same(found, q + p_phi**2) or same(-found, q + p_phi**2)


def test_carters_constant_is_kept_for_every_start() -> None:
    result = check_once(LIBRARY / "cosmos/geodesics.totum.py")
    assert result.ok, result.problems
    assert result.unproved == []
    [proved] = [
        item for item in result.theorems if item.name == "carters_constant_is_kept_for_every_start"
    ]
    book = Book()
    assert book.add(proved)
    assert not certificates.check(book.data()).problems


def test_leaves_out_what_follows_from_the_rest() -> None:
    """(k x^2 + v^2)^2 and k (k x^2 + v^2) never change either, and say nothing new."""
    assert len(kept(SPRING, factors=6)) == 1


def test_leaves_out_what_has_no_rate() -> None:
    assert kept([(x, v), (v, k)], made_of=[k, k**2]) == []


def test_finds_all_sums_of_the_products() -> None:
    """A motion is made to keep a sum at random. The search finds it, or what it follows from."""
    chance = random.Random(1)
    for _ in range(40):
        terms = [a**2, a * b, b**2, a, b, a**2 * b, b**3]
        energy = sum((chance.randint(-3, 3) * one for one in terms), 0 * a)
        in_a, in_b = change(energy, [(a, 1)]), change(energy, [(b, 1)])
        if _is_plain_zero(in_a) or _is_plain_zero(in_b):
            continue
        found = kept([(a, in_b), (b, -in_a)], made_of=[a, b], factors=3)
        assert found, energy
        motion = [(a, in_b), (b, -in_a)]
        assert all(_is_plain_zero(change(one, motion)) for one in found)


def test_finds_what_rubbing_takes() -> None:
    assert "- x^2 - v^2" in texts(rising(RUBBING))


def test_what_rises_only_for_now_needs_a_reason() -> None:
    assert rising(FALL) == []
    assert texts(rising(FALL, during=[speed > 0 * speed])) == ["R"]


def test_nothing_that_is_said_to_rise_falls() -> None:
    """Motions at random, held against cases at random."""
    chance = random.Random(2)
    many = 0
    for _ in range(25):
        parts = [a, b, a**2, b**2, a * b]
        rates = [sum((chance.randint(-2, 2) * one for one in parts), 0 * a) for _ in "ab"]
        motion = [(a, rates[0]), (b, rates[1])]
        for one in rising(motion, during=[a > 0]):
            rate = change(one, motion)
            many += 1
            for _ in range(40):
                case = ((a, chance.randint(1, 40)), (b, chance.randint(-40, 40)))
                numbers = {next(iter(z.top))[0][0]: Fraction(n, 7) for z, n in case}
                assert _value(rate, numbers) >= 0, (one, motion)
    assert many > 10


PROGRAM = """
from totum import *

R, v = unknown("R", "m", above=0), unknown("v", "m/s")
GM, w = unknown("G M", "m^3 s^-2", above=0), unknown("w", "m/s", above=0)
R0, v0 = unknown("R0", "m", above=0), unknown("v0", "m/s")
FALL, START = [(R, v), (v, -GM / R**2)], [(R, R0), (v, v0)]


@theorem
def it_never_comes_back():
    with given(v0 > w, {start}):
        why = reasons(FALL, always=[v > w], start=START, factors={factors})
        assert len(why) == 2
        return lasts(FALL, always=[v > w], never_falls=why)
"""


def escapes(start: str, factors: int = 4) -> Result:
    body = dedent(PROGRAM).replace("{start}", start).replace("{factors}", str(factors))
    return check(body, "why.totum.py")


def test_finds_why_something_thrown_fast_enough_never_comes_back() -> None:
    """Its distance and its energy never fall. Of what was found, no more is needed."""
    result = escapes("v0**2 - 2 * GM / R0 > w**2")
    assert result.ok, result.problems
    starts = [line for line in result.evidence[-1].assumed if line.startswith("at the start")]
    assert starts[:2] == ["at the start: 'v - w > 0'", "at the start: 'R - R0 >= 0'"]


def test_says_what_it_found_when_that_is_not_enough() -> None:
    """With w^2 / 2 for w^2, some come back."""
    [problem] = escapes("v0**2 - 2 * GM / R0 > w**2 / 2", factors=3).problems
    assert "cannot tell why 'v - w > 0' lasts. This was found to last: R - R0 >= 0;" in (
        problem.message
    )


def test_a_reason_can_be_the_bound_on_an_energy() -> None:
    result = check(
        dedent("""
        from totum import *
        x, v, k = unknown("x"), unknown("v"), unknown("k", above=0)
        x0, v0, a = unknown("x0"), unknown("v0"), unknown("a")
        SPRING = [(x, v), (v, -k * x)]

        @theorem
        def it_stays_near():
            with given(k * x0**2 + v0**2 < k * a**2):
                why = reasons(SPRING, always=[x**2 < a**2], start=[(x, x0), (v, v0)])
                return lasts(SPRING, always=[x**2 < a**2], never_falls=why)
        """),
        "spring.totum.py",
    )
    assert result.ok, result.problems


def test_refuses_what_it_cannot_search() -> None:
    with pytest.raises(ChemError, match="more than 3000 products of 41 parts"):
        kept([(unknown(f"x{n}"), x) for n in range(40)])
    with pytest.raises(ChemError, match="takes formulas that are not 0, and not 'x'"):
        kept(SPRING, made_of=["x"])
    with pytest.raises(ChemError, match="how many parts a product has at most"):
        kept(SPRING, factors=0)


def test_reasons_need_to_know_the_start() -> None:
    x0, v0 = unknown("x0"), unknown("v0")
    with pytest.raises(ChemError, match="a pair for each unknown that has a rate"):
        reasons(SPRING, always=[x < 1], start=[(x, x0)])
    with pytest.raises(ChemError, match="needs its own name"):
        reasons(SPRING, always=[x < 1], start=[(x, x0), (v, v)])
    with pytest.raises(ChemError, match="takes the claims with > or <"):
        reasons(SPRING, always=[x <= 1], start=[(x, x0), (v, v0)])


def test_keeps_a_reason_that_another_one_needs() -> None:
    """That x >= x0 says nothing of y > 0 by itself. But without it, nobody knows that y rises."""
    result = check(
        dedent("""
        from totum import *
        x, y, x0, y0 = (unknown(name) for name in ("x", "y", "x0", "y0"))
        MOTION, START = [(x, 1), (y, x)], [(x, x0), (y, y0)]

        @theorem
        def it_stays_above():
            with given(x0 > 0, y0 > 0):
                why = reasons(MOTION, always=[y > 0], start=START)
                return lasts(MOTION, always=[y > 0], never_falls=why)
        """),
        "both.totum.py",
    )
    assert result.ok, result.problems


def test_a_part_that_is_a_number_rises_nowhere() -> None:
    assert rising([(x, 1)], made_of=[1]) == []


def test_the_start_has_the_unit_of_what_it_is_the_start_of() -> None:
    place = unknown("x", "m")
    motion = [(place, quantity("1 m/s"))]
    with pytest.raises(ChemError, match="the start of x has another unit"):
        reasons(motion, always=[place > 0 * place], start=[(place, quantity("1 s"))])


def test_stops_counting_once_there_are_too_many() -> None:
    with pytest.raises(ChemError, match="more than 3000 products"):
        kept(SPRING, factors=10**9)


def test_finds_nothing_without_rates_however_many_factors() -> None:
    """With no unknown that changes there is no product to count, so a large count must not loop."""
    assert kept([], factors=10**9) == []
    assert rising([], factors=10**9) == []


def test_goes_on_without_what_may_have_no_rate() -> None:
    """Later on, x may be 0. Then the root has no rate, and nor has what divides by x."""
    above, y, z = unknown("x", above=0), unknown("y"), unknown("z")
    assert texts(rising([(above, 1), (y, 1)], made_of=[sqrt(above), y], factors=1)) == ["y"]
    found = rising([(z, 1 / above), (y, 1), (above, 1)], made_of=[z, y], factors=1)
    assert texts(found) == ["y"]
    roots = rising([(above, 1)], during=[above > 0], made_of=[sqrt(above)], factors=1)
    assert texts(roots) == ["sqrt(x)"]


def test_what_is_kept_is_found_beside_what_has_no_rate() -> None:
    """The root of x^2 has no rate where x is 0. The others do not mind."""
    y = unknown("y")
    assert texts(kept([(x, 1), (y, -1)], made_of=[sqrt(x**2), x, y], factors=1)) == ["x + y"]
    assert texts(rising([(x, 1), (y, 1)], made_of=[sqrt(x**2), y], factors=1)) == ["y"]
