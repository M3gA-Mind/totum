"""Gronwall's inequality: what `gronwall` shows, what it refuses, and what the checker says."""

import copy
import json
import math
import random
from textwrap import dedent
from typing import Any

import pytest

from totum import certificates
from totum.checking.checker import check
from totum.prover.witness.book import Book

HEAD = """
from totum import *
h, hp, a = unknown("h"), unknown("h'"), unknown("a")
K, c, E, W = unknown("K"), unknown("c"), unknown("E"), unknown("W")
x, y, d, t = unknown("x"), unknown("y"), unknown("d"), unknown("t")
"""

BOUND = "gronwall(h, [(h, hp)], K, c, a, E, W, throughout=[hp <= K * h + c]{more})"


def run(body: str) -> Any:
    """Check a program that has a theorem `it`."""
    return check(dedent(HEAD) + dedent(body), "gronwall.totum.py")


def theorem(call: str, given: str = "") -> str:
    inside = f"with given({given}):\n        return {call}" if given else f"return {call}"
    return f"@theorem\ndef it():\n    {inside}\n"


def refused(body: str) -> str:
    result = run(body)
    assert not result.ok, "it was accepted"
    return " ".join(problem.message for problem in result.problems)


def test_shows_the_bound_for_a_rate_that_is_at_most_k_times_it_plus_c() -> None:
    assert run(theorem(BOUND.format(more=""))).ok


@pytest.mark.parametrize("k", ["0", "1", "-1", "K", "-K"])
def test_shows_it_for_any_fixed_k_and_c_and_for_a_g_of_any_sign(k: str) -> None:
    """Nothing in the proof needs K, c, or g to be above 0. The bound is the same."""
    call = f"gronwall(h, [(h, hp)], {k}, c, a, E, W, throughout=[hp <= ({k}) * h + c])"
    assert run(theorem(call)).ok


def test_shows_it_for_a_formula_of_unknowns_that_move() -> None:
    """The change of `(x - y)^2` is worked out from the rates, and bounded from `throughout`."""
    call = (
        "gronwall((x - y) ** 2, [(x, x), (y, y + d)], 3, s, a, E, W, throughout=[d**2 <= s], "
        "using=[(x - y + d) ** 2 >= 0])"
    )
    assert run("s = unknown('s')\n" + theorem(call)).ok


def test_refuses_a_rate_that_is_not_at_most_k_times_it_plus_c() -> None:
    wrong = "gronwall(h, [(h, hp)], K, c, a, E, W, throughout=[hp <= 2 * K * h + c])"
    assert "cannot show that" in refused(theorem(wrong))


@pytest.mark.parametrize(
    "throughout",
    [
        "hp <= K * h + 2 * c",  # more is added than c
        "hp <= K * h",  # c is missing
        "hp >= K * h + c",  # the wrong way round
        "hp <= K * h + c + 1",
        "hp <= (K + 1) * h + c",
        "hp <= K * h * h + c",  # the rest is not linear
        "",  # nothing is said of the rate
    ],
)
def test_refuses_what_throughout_does_not_make_at_most_k_times_it_plus_c(throughout: str) -> None:
    more = f", throughout=[{throughout}]" if throughout else ""
    call = f"gronwall(h, [(h, hp)], K, c, a, E, W{more})"
    assert "cannot show that" in refused(theorem(call))


def test_refuses_a_law_that_is_not_one_sided_lipschitz_with_that_number() -> None:
    """`u' = u^3` gets steeper and steeper: no K bounds the change of the gap, whatever it is."""
    call = "gronwall((x - y) ** 2, [(x, x**3), (y, y**3)], 100, 0, a, E, W)"
    assert "cannot show that" in refused(theorem(call))


def test_refuses_k_that_is_too_small_for_the_push() -> None:
    """`2 L + 1` is needed, as the push `d` adds to the gap. With 2 L alone the bound is false."""
    call = (
        "gronwall((x - y) ** 2, [(x, x), (y, y + d)], 2, s, a, E, W, "
        "throughout=[d**2 <= s], using=[(x - y + d) ** 2 >= 0])"
    )
    assert "cannot show that" in refused("s = unknown('s')\n" + theorem(call))


@pytest.mark.parametrize("which", ["K", "c", "a"])
def test_refuses_a_k_c_or_start_that_changes(which: str) -> None:
    """`E` would not be e^(K t), and the sum would not be that of c E."""
    names = {"K": "K", "c": "c", "a": "a"} | {which: "m"}
    call = (
        f"gronwall(h, [(h, hp), (m, 1)], {names['K']}, {names['c']}, {names['a']}, E, W, "
        f"throughout=[hp <= {names['K']} * h + {names['c']}])"
    )
    message = refused("m = unknown('m')\n" + theorem(call))
    assert "has to be fixed" in message
    assert "has an unknown in it that has a rate" in message


def test_refuses_a_formula_of_k_with_a_changing_unknown() -> None:
    call = "gronwall(h, [(h, hp), (x, 1)], 1 + x, c, a, E, W, throughout=[hp <= h + c])"
    assert "has to be fixed" in refused(theorem(call))


@pytest.mark.parametrize(
    ("call", "message"),
    [
        ("gronwall(h, [(h, hp), (E, 1)], K, c, a, E, W)", "gets its rate here"),
        ("gronwall(h, [(h, hp), (W, 1)], K, c, a, E, W)", "gets its rate here"),
        ("gronwall(h, [(h, hp)], K, c, a, E, E)", "are two unknowns"),
        ("gronwall(h, [(h, hp)], K, c, a, E + 1, W)", "one unknown of its own"),
        ("gronwall(h, [(h, hp)], K, c, a, 2, W)", "one unknown of its own"),
        ("gronwall(h + E, [(h, hp)], K, c, a, E, W)", "are made here"),
        ("gronwall(h, [(h, hp)], K * W, c, a, E, W)", "are made here"),
        ("gronwall(h, [(h, hp)], K, c, a, E, W, throughout=[E >= 0])", "are made here"),
        ("gronwall(h, [(h, hp)], 'K', c, a, E, W)", "takes a formula"),
    ],
)
def test_refuses_growth_and_total_that_are_not_two_unknowns_of_their_own(
    call: str, message: str
) -> None:
    assert message in refused(theorem(call))


def test_refuses_a_bound_for_something_that_does_not_move() -> None:
    call = "gronwall(h, [(x, 1)], K, c, a, E, W)"
    assert "cannot show that" in refused(theorem(call))


def test_is_refused_outside_a_theorem() -> None:
    result = run("gronwall(h, [(h, hp)], K, c, a, E, W)\n")
    assert not result.ok


def test_names_what_it_assumes_in_the_evidence() -> None:
    result = run(theorem(BOUND.format(more="")))
    [one] = result.theorems
    assumed = one.evidence.assumed
    assert any(line.startswith("at the start") and "- h + a E + W > 0" in line for line in assumed)
    assert any(line.startswith("at every moment") for line in assumed)
    assert any("taken as fixed" in line and "K" in line for line in assumed)


# --- the second checker --------------------------------------------------------------------------


def written(body: str) -> dict[str, Any]:
    result = run(body)
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    found: dict[str, Any] = json.loads(json.dumps(book.data()))
    return found


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def proof() -> dict[str, Any]:
    return written(theorem(BOUND.format(more="")))


def the_statement(data: dict[str, Any]) -> dict[str, Any]:
    [found] = data["statements"]
    assert found["rule"] == "lasts"
    return found  # type: ignore[no-any-return]


def test_the_second_checker_takes_the_proof_as_one_of_lasts() -> None:
    assert not certificates.check(proof()).problems


def test_the_second_checker_reads_what_the_bound_says() -> None:
    lines = certificates.check(proof()).theorems[0][1][0]
    assert "E changes at the rate E * K" in lines
    assert "W changes at the rate E * c" in lines


# Atoms of `proof()`: 0 h, 1 h', 2 E, 3 K, 4 W, 5 c, 6 a. Rates: h, E, W in that order.
H, HP, E_, K_, W_, C_, A_ = range(7)


def broken(change: Any) -> dict[str, Any]:
    data = copy.deepcopy(proof())
    change(the_statement(data))
    return data


@pytest.mark.parametrize(
    "change",
    [
        # The rate of E is 2 K E, and not K E.
        lambda s: s["rates"][1][1].__setitem__(0, ["2", [[E_, 1], [K_, 1]]]),
        # The rate of W is E, and not c E.
        lambda s: s["rates"][2].__setitem__(1, [["1", [[E_, 1]]]]),
        # The rate of E is 0.
        lambda s: s["rates"][1].__setitem__(1, []),
        # K moves, and so is not taken as fixed.
        lambda s: s["fixed"].remove(K_),
        lambda s: s["fixed"].remove(C_),
        # The share is 2 K, and the change is not at least that times the claim.
        lambda s: s["proofs"][2].__setitem__("share", [["2", [[K_, 1]]]]),
        # The share is K + 1.
        lambda s: s["proofs"][2].__setitem__("share", [["1", [[K_, 1]]], ["1", []]]),
        # What is taken to hold at every moment is nothing.
        lambda s: s.__setitem__("throughout", []),
        # What is taken to hold is the weaker `h' <= K h + 2 c`.
        lambda s: s["throughout"][0][1].__setitem__(2, ["2", [[C_, 1]]]),
        # The kept claims are no longer there to rest on.
        lambda s: s.__setitem__("always", [s["always"][0]]),
        lambda s: s.__setitem__("start", [s["start"][0]]),
        # The claim that lasts is for another start: `a` is not in it.
        lambda s: s["start"][0][1].pop(),
        lambda s: s["always"][0][1].pop(),
        lambda s: s["proofs"][2]["lasts"][1].pop(),
        # The proof of the rest is cut short.
        lambda s: s["proofs"][2]["rest"][-1].__setitem__(3, []),
        lambda s: s["proofs"][2]["rest"][-2].__setitem__(3, []),
        lambda s: s["proofs"][2].__setitem__("rest", []),
        # One of the two directions of what is kept is not shown.
        lambda s: s["proofs"].pop(1),
        # The claim of the bound is turned round, so that `h` is above `a E + W`.
        lambda s: s["start"][0].__setitem__(0, ">="),
    ],
)
def test_the_second_checker_refuses_each_way_to_break_the_proof(change: Any) -> None:
    assert why(broken(change))


# --- followed in small steps ---------------------------------------------------------------------


def _step(x: float, y: float, push: float, h: float) -> tuple[float, float]:
    """One step of Runge-Kutta 4, for `x' = x - x^3` and `y' = y - y^3 + push`."""

    def law(u: float, extra: float) -> float:
        return u - u**3 + extra

    kx = [law(x, 0)]
    ky = [law(y, push)]
    for share in (h / 2, h / 2, h):
        kx.append(law(x + share * kx[-1], 0))
        ky.append(law(y + share * ky[-1], push))
    return (
        x + h / 6 * (kx[0] + 2 * kx[1] + 2 * kx[2] + kx[3]),
        y + h / 6 * (ky[0] + 2 * ky[1] + 2 * ky[2] + ky[3]),
    )


def _worst(k: float, runs: int, seed: int) -> float:
    """The most that a followed gap goes above `a e^(K t) + (s / 3)(e^(K t) - 1)`."""
    generator = random.Random(seed)
    most = -math.inf
    for _ in range(runs):
        x = generator.uniform(-1.5, 1.5)
        y = x + generator.choice([-1, 1]) * generator.uniform(0, 0.2)
        s = generator.choice([1e-4, 1e-2, 0.04])
        a = (x - y) ** 2 * (1 + 1e-9) + 1e-12
        pushes = [generator.choice([-1, 1, 0]) * math.sqrt(s) for _ in range(5)]
        steps = 100
        for n in range(steps):
            # A push that works against the gap, as that is what makes it grow.
            push = pushes[n * 5 // steps]
            if push == 0 or generator.random() < 0.5:
                push = -math.copysign(math.sqrt(s), x - y)
            x, y = _step(x, y, push, 1 / 600)
            moment = (n + 1) / 600
            bound = a * math.exp(k * moment) + s / 3 * (math.exp(k * moment) - 1)
            most = max(most, (x - y) ** 2 - bound)
    return most


def test_followed_in_small_steps_no_run_gets_above_the_bound() -> None:
    assert _worst(3, runs=300, seed=1) <= 1e-12


def test_the_same_run_with_k_2_does_get_above_it() -> None:
    """So that the check above can fail: the proof is refused for K = 2, and a run shows why."""
    x, y, s = 0.0, 0.1, 0.01
    a, most = (x - y) ** 2 * (1 + 1e-9), -math.inf
    for n in range(100):
        x, y = _step(x, y, math.sqrt(s), 1 / 600)
        moment = (n + 1) / 600
        bound = a * math.exp(2 * moment) + s / 2 * (math.exp(2 * moment) - 1)
        most = max(most, (x - y) ** 2 - bound)
    assert most > 1e-6
