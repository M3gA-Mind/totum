"""Exact waves of a symbolic angle: the trig circle, with no error and no float."""

import json
from fractions import Fraction
from typing import Any, cast

import pytest

from chemlean import (
    ChemError,
    agrees,
    angle,
    certificates,
    change,
    cos,
    given,
    integer,
    integral,
    pi,
    pi_angle,
    show,
    sin,
    sqrt,
    unknown,
    whole_turn,
)
from chemlean.checker import check
from chemlean.evidence import gather, rest_on
from chemlean.prover import (
    Claim,
    Link,
    Proof,
    Shown,
    Unknown,
    _now,
    _one_over,
    _refuse_wave_placement,
    _wave_angles_in,
    nothing_given,
)
from chemlean.witness import Book


def written(body: str) -> dict[str, Any]:
    """The proofs of a program, as another program would read them from a file."""
    result = check("from chemlean import *\n" + body, "waves.chem.py")
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        assert book.add(one)
    return cast(dict[str, Any], json.loads(json.dumps(book.data())))


def test_the_waves_at_a_symbolic_angle_are_exact() -> None:
    u = angle("u")
    assert show(sin(u) ** 2 + cos(u) ** 2 == 1)
    assert show(sin(u) ** 2 == 1 - cos(u) ** 2)
    # A claim about one wave still sees the circle, whichever wave it is about.
    assert show(sin(u) ** 2 <= 1)
    assert show(cos(u) ** 2 <= 1)
    assert show(sin(u) ** 2 >= 0)


def test_the_circle_holds_after_any_sum_of_angles() -> None:
    u, v = angle("u"), angle("v")
    assert show(sin(u + v) == sin(u) * cos(v) + cos(u) * sin(v))
    assert show(cos(u + v) == cos(u) * cos(v) - sin(u) * sin(v))
    assert show(sin(u + v) ** 2 + cos(u + v) ** 2 == 1)


def test_the_derivatives_are_the_circle_again() -> None:
    u = angle("u")
    sine, cosine = sin(u), cos(u)
    assert show(change(sine, [(u, 1)]) == cosine)
    assert show(change(cosine, [(u, 1)]) == -sine)
    assert show(change(sine**2 + cosine**2, [(u, 1)]) == 0)


def test_a_whole_turn_has_a_known_sine_and_cosine() -> None:
    k = integer("k")
    assert show(sin(whole_turn(k)) == 0)
    assert show(cos(whole_turn(k)) == 1)
    assert show(sin(whole_turn(0)) == 0)
    assert show(cos(whole_turn(-3)) == 1)
    u = angle("u")
    assert show(sin(u + whole_turn(k)) == sin(u))
    assert show(cos(u + whole_turn(k)) == cos(u))


def test_pi_times_a_whole_number_reaches_a_whole_turn() -> None:
    k = integer("k")
    assert show(sin(2 * pi_angle * k) == 0)
    assert show(cos(2 * pi_angle * k) == 1)
    assert show(sin(pi_angle * (2 * k + 1)) == 0)
    assert show(cos(pi_angle * (2 * k + 1)) == -1)
    u = angle("u")
    assert show(sin(u + 2 * pi_angle * k) == sin(u))
    assert show(cos(u + 2 * pi_angle * k) == cos(u))


def test_a_half_turn_of_pi_is_left_open_and_not_refuted() -> None:
    k = integer("k")
    # sin(pi k) is 0 for every whole k, but the model has no cosine for it, so it can only say
    # that it does not know. A nearby angle must not be used to say that the claim is false.
    with pytest.raises(ChemError, match="may still be true"):
        show(sin(pi_angle * k) == 0)


def test_the_exact_pi_is_not_the_inexact_one() -> None:
    assert sin(pi_angle) == 0
    assert cos(pi_angle) == -1
    assert sin(pi_angle / 2) == 1
    assert cos(pi_angle / 2) == 0
    assert sin(3 * pi_angle / 2) == -1
    assert agrees(sin(pi), 0)


def test_a_wave_of_a_number_still_carries_a_bound() -> None:
    found = sin(1)
    assert not isinstance(found, type(sin(pi_angle)))
    assert sin(0) == 0 and cos(0) == 1


def test_a_wave_is_recorded_as_resting_on_the_trig_circle() -> None:
    u = angle("u")
    with gather("symbolic") as evidence:
        assert show(sin(u) ** 2 + cos(u) ** 2 == 1)
    assert evidence.trig
    # The wave may have been made before the claim that uses it.
    s, c = sin(u), cos(u)
    with gather("built earlier") as evidence:
        assert show(s**2 + c**2 == 1)
    assert evidence.trig
    with gather("numeric") as evidence:
        assert agrees(sin(0), 0)
    assert not evidence.trig


def test_a_reused_proof_keeps_resting_on_the_trig_circle() -> None:
    u = angle("u")
    with gather("proof") as first:
        assert show(sin(u) ** 2 + cos(u) ** 2 == 1)
    assert first.trig
    with gather("reuse") as second:
        rest_on(first)
    assert second.trig
    with gather("plain") as third:
        rest_on(first.__class__("plain"))
    assert not third.trig


def test_an_integer_and_a_whole_turn_refuse_what_is_not_one() -> None:
    with pytest.raises(ChemError, match="whole number"):
        whole_turn(unknown("x"))
    with pytest.raises(ChemError, match="whole number"):
        whole_turn("3")
    with pytest.raises(ChemError, match="whole number"):
        whole_turn(True)
    length = unknown("x", "m")
    with pytest.raises(ChemError, match="no unit"):
        sin(length)


def test_a_wave_has_no_rate_of_its_own() -> None:
    u = angle("u")
    with pytest.raises(ChemError, match="rate of the angle"):
        change(sin(u), [(sin(u), 1)])


def test_the_written_proof_of_a_wave_is_checked_without_the_prover() -> None:
    data = written(
        """
u = angle("u")
s, c = sin(u), cos(u)

@theorem
def a_positive_sine_is_not_zero():
    with given(s > 0):
        return show(s != 0)
"""
    )
    assert not certificates.check(data).problems
    [statement] = data["statements"]
    assert statement["atoms"][1]["sin"] == [["1", [[0, 1]]]]
    # Take away what makes the sine positive, and the same proof no longer says it is not zero.
    statement["given"] = []
    problems = certificates.check(data).problems
    assert problems
    assert "a proof assumes what it may not" in problems[0]


def test_a_circle_claim_about_one_wave_is_written_and_checked() -> None:
    data = written(
        """
u = angle("u")
c = cos(u)

@theorem
def a_cosine_is_bounded():
    return show(c**2 <= 1)
"""
    )
    assert not certificates.check(data).problems


def test_the_written_rate_of_a_wave_is_checked() -> None:
    data = written(
        """
u = angle("u")
s, c = sin(u), cos(u)

@theorem
def a_sine_that_rises():
    return lasts([(u, 1)], always=[], never_falls=[s >= 0], throughout=[c >= 0], example=[u == 0])
"""
    )
    assert not certificates.check(data).problems
    [statement] = data["statements"]
    # The rate of the sine needs the cosine, even though only the sine is claimed.
    assert [kind for atom in statement["atoms"] for kind in atom] == ["name", "sin", "cos"]
    # A rate of -1 would make the sine fall while the cosine is not below zero.
    statement["rates"] = [[0, [["-1", []]]]]
    problems = certificates.check(data).problems
    assert problems
    assert "a proof shows something else" in problems[0]


def test_a_reach_refuses_a_wave() -> None:
    statement = certificates.Statement(
        rule="reaches",
        atoms=[
            certificates.Atom("unknown", "u"),
            certificates.Atom("sin", of={((0, 1),): Fraction(1)}),
        ],
        given=[],
        always=[],
        start=[],
        throughout=[],
        goal=[(">", {((1, 1),): Fraction(1)})],
        rates={0: {}},
        fixed=set(),
    )
    with pytest.raises(certificates.Refused, match="reach has no"):
        certificates._check_reaches(
            statement, {"many": 1, "most": [0, 0, 0], "bits": 0, "steps": []}, []
        )


def test_the_a15_ingredients_are_written_and_checked() -> None:
    data = written(
        """
u = angle("u")
s, c = sin(u), cos(u)
k = integer("k")

@theorem
def a15_ingredients():
    assert s**2 + c**2 == 1
    assert sin(whole_turn(k)) == 0
    assert cos(whole_turn(k)) == 1
    assert change(s, [(u, 1)]) == c
    assert change(c, [(u, 1)]) == -s
    return show(sin(u + whole_turn(k)) == s)
"""
    )
    assert not certificates.check(data).problems


def test_a_given_that_no_angle_meets_is_refused() -> None:
    base = 'from chemlean import *\nu = angle("u")\ns, c = sin(u), cos(u)\n'
    impossible_sine = """
@theorem
def impossible_sine():
    with given(s > 2):
        return show(s > 1)
"""
    impossible_circle = """
@theorem
def impossible_circle():
    with given(s == 0, c == 0):
        return show(s > 1)
"""
    for body in (impossible_sine, impossible_circle):
        result = check(base + body, "waves.chem.py")
        assert not result.ok
        assert "no case was found" in result.problems[0].message
    # An angle that does meet them is still a case.
    possible = """
@theorem
def possible():
    with given(s > 0):
        return show(s != 0)
"""
    assert check(base + possible, "waves.chem.py").ok


def test_a_false_wave_claim_is_refuted_by_an_angle() -> None:
    u = angle("u")
    with pytest.raises(ChemError, match=r"fails for u = 0"):
        show(sin(u) != 0)


def test_the_checker_refuses_a_wave_that_is_not_zero() -> None:
    def by_hand(atoms: list[Any], goal: list[Any]) -> dict[str, Any]:
        return {
            "format": 1,
            "theorems": [{"name": "it", "file": "", "shows": [0]}],
            "statements": [
                {
                    "rule": "numbers",
                    "atoms": atoms,
                    "given": [],
                    "always": [["==", goal]],
                    "proofs": [[["sum", "==", goal, []]]],
                    "start": [],
                    "throughout": [],
                    "goal": [],
                }
            ],
        }

    u = [{"name": "u"}]
    sine = [{"sin": [["1", [[0, 1]]]]}]
    cosine = [{"cos": [["1", [[0, 1]]]]}]
    problems = certificates.check(by_hand(u + sine, [["1", [[1, 1]]]])).problems
    assert problems
    assert "the parts do not add up to the goal" in problems[0]
    circle = [["1", [[1, 2]]], ["1", [[2, 2]]], ["-1", []]]
    assert not certificates.check(by_hand(u + sine + cosine, circle)).problems
    problems = certificates.check(
        by_hand(u + sine + cosine, [["1", [[1, 2]]], ["1", [[2, 2]]]])
    ).problems
    assert problems
    assert "the parts do not add up to the goal" in problems[0]


def test_the_checker_knows_a_whole_turn() -> None:
    atoms = [
        {"whole": "k"},
        {"whole_turn": [["1", [[0, 1]]]]},
        {"sin": [["1", [[1, 1]]]]},
        {"cos": [["1", [[1, 1]]]]},
    ]
    data = {
        "format": 1,
        "theorems": [{"name": "it", "file": "", "shows": [0]}],
        "statements": [
            {
                "rule": "numbers",
                "atoms": atoms,
                "given": [],
                "always": [["==", [["1", [[2, 1]]]]], ["==", [["1", [[3, 1]]], ["-1", []]]]],
                "proofs": [
                    [["sum", "==", [["1", [[2, 1]]]], []]],
                    [["sum", "==", [["1", [[3, 1]]], ["-1", []]], []]],
                ],
                "start": [],
                "throughout": [],
                "goal": [],
            }
        ],
    }
    assert not certificates.check(data).problems


def test_a_wave_atom_cannot_stand_for_another_formula() -> None:
    """A theorem about sin(u) <= 1 must not become a theorem about any y <= 1."""
    result = check(
        "from chemlean import *\n"
        'u = angle("u")\n'
        "s = sin(u)\n"
        'y = unknown("y")\n'
        "\n"
        "@theorem\n"
        "def a_sine_is_at_most_one():\n"
        "    return show(s <= 1)\n"
        "\n"
        "@theorem\n"
        "def a_false_bound():\n"
        "    return show(y <= 1, using=[a_sine_is_at_most_one.where([(s, y)])])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "cannot put a formula in for sin(u)" in result.problems[0].message


def test_an_angle_of_a_used_wave_cannot_be_replaced() -> None:
    """Substituting an angle would change the wave, which the theorem was not shown of."""
    result = check(
        "from chemlean import *\n"
        'u, v = angle("u"), angle("v")\n'
        "\n"
        "@theorem\n"
        "def a_sine_is_at_most_one():\n"
        "    return show(sin(u) <= 1)\n"
        "\n"
        "@theorem\n"
        "def another_angle():\n"
        "    return show(sin(v) <= 1, using=[a_sine_is_at_most_one.where([(u, v)])])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "angle of a wave" in result.problems[0].message


def test_the_checker_refuses_a_wave_put_in_for_another_formula() -> None:
    """A written proof cannot turn sin(u) <= 1 into u <= 1."""
    data = written(
        """
u = angle("u")
s = sin(u)

@theorem
def a_sine_is_at_most_one():
    return show(s <= 1)
"""
    )
    data["statements"].append(
        {
            "rule": "numbers",
            "atoms": [{"name": "u"}],
            "given": [],
            "always": [[">=", [["1", []], ["-1", [[0, 1]]]]]],
            "proofs": [[["use", 0, 0, [None, [["1", [[0, 1]]]], None], [], []]]],
            "start": [],
            "throughout": [],
            "goal": [],
        }
    )
    problems = certificates.check(data).problems
    assert problems
    assert "may stand only for itself" in problems[0]


def test_waves_of_different_fractions_stay_apart() -> None:
    x, y, z = unknown("x"), unknown("y"), unknown("z")
    one = cast(Unknown, sin(x / (y**2 + 1)))
    other = cast(Unknown, sin(x / (z**2 + 1)))
    assert one.top != other.top
    with pytest.raises(ChemError):
        show(one == other)


def test_the_checker_keeps_different_angle_bottoms_apart() -> None:
    atoms = certificates._read_atoms(
        [
            {"name": "x"},
            {"name": "y"},
            {"name": "z"},
            {"inverse": [["1", [[1, 1]]]]},
            {"inverse": [["1", [[2, 1]]]]},
            {"sin": [["1", [[0, 1], [3, 1]]]]},
            {"sin": [["1", [[0, 1], [4, 1]]]]},
        ]
    )
    difference: certificates.Polynomial = {
        ((5, 1),): Fraction(1),
        ((6, 1),): Fraction(-1),
    }
    assert certificates._settle_waves(atoms, difference) == difference
    assert not certificates._vanishes(atoms, difference)


def test_an_integer_example_has_to_be_a_whole_number() -> None:
    result = check(
        "from chemlean import *\n"
        "from fractions import Fraction\n"
        'k = integer("k")\n'
        "\n"
        "@theorem\n"
        "def a_case():\n"
        "    return lasts([], always=[k > -100], example=[k == Fraction(1, 2)])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "not a whole number" in result.problems[0].message


def test_the_checker_refuses_a_wave_of_another_angle() -> None:
    """Having the same kind is not enough: a sine may stand only for the same sine."""
    data = written(
        """
u = angle("u")
s = sin(u)

@theorem
def a_sine_is_at_most_one():
    return show(s <= 1)
"""
    )
    data["statements"].append(
        {
            "rule": "numbers",
            "atoms": [{"name": "v"}, {"sin": [["1", [[0, 1]]]]}],
            "given": [],
            "always": [[">=", [["1", []], ["-1", [[1, 1]]]]]],
            "proofs": [[["use", 0, 0, [None, [["1", [[1, 1]]]], None], [], []]]],
            "start": [],
            "throughout": [],
            "goal": [],
        }
    )
    problems = certificates.check(data).problems
    assert problems
    assert "may stand only for itself" in problems[0]


@pytest.mark.parametrize("fixed", ["sin(u)", "pi_angle", "k", "whole_turn(k)"])
def test_no_fixed_atom_can_be_placed_by_a_formula(fixed: str) -> None:
    result = check(
        "from chemlean import *\n"
        'u = angle("u")\n'
        "s = sin(u)\n"
        'k = integer("k")\n'
        'y = unknown("y")\n'
        "\n"
        "@theorem\n"
        "def a_sine_is_at_most_one():\n"
        "    return show(s <= 1)\n"
        "\n"
        "@theorem\n"
        "def a_false_bound():\n"
        f"    return show(y <= 1, using=[a_sine_is_at_most_one.where([({fixed}, y)])])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "cannot put a formula in for" in result.problems[0].message


def _source_for_a_joined_exploit(rate: str) -> dict[str, Any]:
    """A valid statement that a sine stays above zero at a fixed or a rising angle."""
    return written(
        f"""
u = angle("u")
s, c = sin(u), cos(u)

@theorem
def source():
    return lasts([(u, {rate})], always=[], never_falls=[s >= 0], throughout=[c >= 0],
                 example=[u == 0])
"""
    )


def test_the_checker_refuses_a_joined_that_keeps_the_wave_of_a_ghost_angle() -> None:
    """The supplied forge_joined exploit: source angle u -> v, but sin(u) -> sin(u)."""
    data = _source_for_a_joined_exploit("1")
    sine = [["1", [[1, 1]]]]
    cosine = [["1", [[2, 1]]]]
    ghost = [["1", [[3, 1]]]]
    data["theorems"].append({"name": "forged", "file": "", "shows": [1]})
    data["statements"].append(
        {
            "rule": "joined",
            "atoms": [
                {"name": "u"},
                {"sin": [["1", [[0, 1]]]]},
                {"cos": [["1", [[0, 1]]]]},
                {"name": "v"},
            ],
            "rates": [[0, [["-1", [[2, 1]]]]], [3, [["1", []]]]],
            "fixed": [],
            "links": [
                {
                    "statement": 0,
                    "into": [ghost, sine, cosine],
                    "given": [],
                    "throughout": [],
                    "changes": [],
                    "bounds": [],
                    "fits": [["given", ">=", cosine, False]],
                    "start": [0],
                    "begins": [["given", ">=", sine, False]],
                    "goal": [],
                    "always": [[">=", sine]],
                }
            ],
            "proofs": [[["given", ">=", sine, False]]],
            "given": [],
            "always": [],
            "start": [[">=", sine]],
            "throughout": [[">=", cosine]],
            "goal": [],
            "at_once": False,
        }
    )
    problems = certificates.check(data).problems
    assert problems
    assert "angle of a wave" in problems[0]


def test_the_checker_refuses_a_crafted_joined_with_a_fixed_source_angle() -> None:
    """The supplied crafted2 exploit, in the same shape: u -> w, but sin(u) -> sin(u)."""
    data = _source_for_a_joined_exploit("0")
    sine = [["1", [[1, 1]]]]
    cosine = [["1", [[2, 1]]]]
    ghost = [["1", [[3, 1]]]]
    data["theorems"].append({"name": "crafted", "file": "", "shows": [1]})
    data["statements"].append(
        {
            "rule": "joined",
            "atoms": [
                {"name": "u"},
                {"sin": [["1", [[0, 1]]]]},
                {"cos": [["1", [[0, 1]]]]},
                {"name": "w"},
            ],
            "rates": [[0, []], [3, []]],
            "fixed": [],
            "links": [
                {
                    "statement": 0,
                    "into": [ghost, sine, cosine],
                    "given": [],
                    "throughout": [],
                    "changes": [],
                    "bounds": [],
                    "fits": [],
                    "start": [0],
                    "begins": [["given", ">=", sine, False]],
                    "goal": [],
                    "always": [[">=", sine]],
                }
            ],
            "proofs": [[["given", ">=", sine, False]]],
            "given": [],
            "always": [],
            "start": [[">=", sine]],
            "throughout": [],
            "goal": [[">=", sine]],
            "at_once": False,
        }
    )
    problems = certificates.check(data).problems
    assert problems
    assert "angle of a wave" in problems[0]


def test_the_prover_refuses_a_joined_wave_angle_placement() -> None:
    result = check(
        "from chemlean import *\n"
        'u, v = angle("u"), angle("v")\n'
        "s, c = sin(u), cos(u)\n"
        "\n"
        "@theorem\n"
        "def source():\n"
        "    return lasts([(u, 1)], always=[], never_falls=[s >= 0], throughout=[c >= 0],\n"
        "                 example=[u == 0])\n"
        "\n"
        "@theorem\n"
        "def forged():\n"
        "    return joined([source.where([(u, v)])], [(u, -c), (v, 1)],\n"
        "                  start=[s >= 0], throughout=[c >= 0], always=[s >= 0],\n"
        "                  example=[u == 0, v == 0])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "angle of a wave" in result.problems[0].message


def test_repeated_integers_are_written_with_distinct_names() -> None:
    data = written(
        """
k1 = integer("k")
k2 = integer("k")

@theorem
def two_wholes():
    with given(k1 > 0, k2 > 0):
        return show(k1 + k2 > 0)
"""
    )
    names = [atom["whole"] for atom in data["statements"][0]["atoms"] if "whole" in atom]
    assert names == ["k", "k #2"]
    assert not certificates.check(data).problems


def test_a_claim_about_a_whole_turn_alone_has_a_case() -> None:
    result = check(
        "from chemlean import *\n"
        'k = integer("k")\n'
        "\n"
        "@theorem\n"
        "def a_whole_turn():\n"
        "    with given(whole_turn(k) > 0):\n"
        "        return show(whole_turn(k) > 0)\n",
        "waves.chem.py",
    )
    assert result.ok, result.problems
    data = written(
        """
k = integer("k")

@theorem
def a_whole_turn():
    with given(whole_turn(k) > 0):
        return show(whole_turn(k) > 0)
"""
    )
    assert not certificates.check(data).problems


def test_a_joined_theorem_refuses_to_replace_a_wave_angle() -> None:
    """The checker can only certify the wave that the angle it was written with gives."""
    result = check(
        "from chemlean import *\n"
        'u, v = angle("u"), angle("v")\n'
        "s, c = sin(u), cos(u)\n"
        "sv, cv = sin(v), cos(v)\n"
        "\n"
        "@theorem\n"
        "def source():\n"
        "    return lasts([(u, 1)], always=[], never_falls=[s >= 0], throughout=[c >= 0],\n"
        "                 example=[u == 0])\n"
        "\n"
        "@theorem\n"
        "def use_consistently():\n"
        "    return joined([source.where([(u, v)])], [(v, 1)],\n"
        "                  start=[sv >= 0], throughout=[cv >= 0], always=[sv >= 0],\n"
        "                  example=[v == 0])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "angle of a wave" in result.problems[0].message


def test_a_repeat_refuses_to_replace_a_wave_angle() -> None:
    result = check(
        "from chemlean import *\n"
        'u = angle("u")\n'
        "s, c = sin(u), cos(u)\n"
        "p = pi_angle\n"
        "\n"
        "@theorem\n"
        "def circle_kept():\n"
        "    return repeats([(u, u + 2 * p)], start=[(u, 0)], keeps=[s >= 0, c >= 0])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "angle of a wave" in result.problems[0].message


def test_an_event_refuses_to_replace_a_wave_angle() -> None:
    result = check(
        "from chemlean import *\n"
        'u = angle("u")\n'
        "s, c = sin(u), cos(u)\n"
        "p = pi_angle\n"
        "turn = event([(u, u + 2 * p)])\n"
        "\n"
        "@theorem\n"
        "def kept():\n"
        "    with given(s >= 0, c >= 0):\n"
        "        return lasts([(u, 0)], [], never_falls=[s >= 0, c >= 0], events=[turn],\n"
        "                     example=[u == 0])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "angle of a wave" in result.problems[0].message


def test_a_repeat_refuses_to_place_a_wave_angle_at_the_start() -> None:
    """The checker reads the wave from the same angle, so even a start value is refused."""
    result = check(
        "from chemlean import *\n"
        'u = angle("u")\n'
        "s, c = sin(u), cos(u)\n"
        "\n"
        "@theorem\n"
        "def fixed_wave():\n"
        "    return repeats([(u, u)], start=[(u, 0)], keeps=[s >= 0, c >= 0])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "`start` cannot put a formula in for u" in result.problems[0].message


def _rate_only_source_and_identity() -> str:
    return (
        'u, v = angle("u"), angle("v")\n'
        "s, c = sin(u), cos(u)\n"
        "sv, cv = sin(v), cos(v)\n"
        'x = unknown("x")\n'
        "\n"
        "@theorem\n"
        "def source():\n"
        "    return lasts([(x, s), (u, 1)], always=[], never_falls=[x - x >= 0],\n"
        "                 example=[u == 0, x == 0])\n"
    )


def test_a_joined_theorem_refuses_a_wave_that_is_only_in_its_rates() -> None:
    result = check(
        "from chemlean import *\n" + _rate_only_source_and_identity() + "\n"
        "@theorem\n"
        "def uses():\n"
        "    return joined([source.where([(u, v)])], [(x, sv), (v, 1)],\n"
        "                  always=[x - x >= 0], example=[v == 0, x == 0])\n",
        "waves.chem.py",
    )
    assert not result.ok
    assert "angle of a wave" in result.problems[0].message


def test_a_joined_through_another_joined_refuses_a_rate_only_wave_angle() -> None:
    source = _rate_only_source_and_identity()
    inner = (
        "\n"
        "@theorem\n"
        "def inner():\n"
        "    return joined([source.where([(u, u)])], [(x, s), (u, 1)],\n"
        "                  always=[x - x >= 0], example=[u == 0, x == 0])\n"
    )
    identity = check("from chemlean import *\n" + source + inner, "waves.chem.py")
    assert identity.ok, identity.problems
    data = written(source + inner)
    assert not certificates.check(data).problems
    outer = (
        "\n"
        "@theorem\n"
        "def outer():\n"
        "    return joined([inner.where([(u, v)])], [(x, sv), (v, 1)],\n"
        "                  always=[x - x >= 0], example=[v == 0, x == 0])\n"
    )
    result = check("from chemlean import *\n" + source + inner + outer, "waves.chem.py")
    assert not result.ok
    assert "angle of a wave" in result.problems[0].message


_LINK_HEADER = (
    "from chemlean import *\n"
    'u, v = angle("u"), angle("v")\n'
    "s, c = sin(u), cos(u)\n"
    "sv, cv = sin(v), cos(v)\n"
    'x, y = unknown("x"), unknown("y")\n'
    'z = unknown("z", above=0)\n'
)

# Each source is about a number, without a wave in what it says. The wave comes only into the
# proof that the theorem fits, when its number is put in as sin(u) * sin(u).
_LINK_FIELDS = [
    (
        "start",
        "def source():\n"
        "    return joined([], [(x, 0)], start=[x >= 0], always=[x - x >= 0], example=[x == 1])\n",
        "(x, s * s)",
    ),
    (
        "given",
        "def source():\n"
        "    with given(y >= 0):\n"
        "        return joined([], [(x, 0)], start=[x - x >= 0], always=[x - x >= 0],\n"
        "                      example=[x == 0, y == 0])\n",
        "(y, s * s)",
    ),
    (
        "throughout",
        "def source():\n"
        "    return joined([], [(x, 0)], throughout=[x >= 0], always=[x - x >= 0],\n"
        "                  example=[x == 1])\n",
        "(x, s * s)",
    ),
    (
        "bounds",
        "def source():\n"
        "    return joined([], [(x, 0)], start=[x - x >= 0], always=[z - z >= 0],\n"
        "                  example=[x == 0, z == 1])\n",
        "(z, s * s)",
    ),
]


def _link_field_program(source: str, placed: str) -> tuple[str, str, str]:
    """The source, a theorem that fits it with a wave, and two that place the wave's angle."""
    base = _LINK_HEADER + "\n@theorem\n" + source
    middle = (
        "\n@theorem\n"
        "def middle():\n"
        f"    return joined([source.where([{placed}])], [(x, 0)], start=[x - x >= 0],\n"
        "                  always=[x - x >= 0], example=[x == 0])\n"
    )
    outer = (
        "\n@theorem\n"
        "def outer():\n"
        "    return joined([middle.where([(u, {other})])], [(x, 0)], start=[x - x >= 0],\n"
        "                  always=[x - x >= 0], example=[x == 0])\n"
    )
    return base, middle, outer


@pytest.mark.parametrize("field, source, placed", _LINK_FIELDS)
def test_a_joined_theorem_refuses_a_wave_only_in_a_link_proof(
    field: str, source: str, placed: str
) -> None:
    """The wave is in the proof that an earlier theorem fits, not in what it says."""
    base, middle, outer = _link_field_program(source, placed)
    fitted = check(base + middle, "waves.chem.py")
    assert fitted.ok, (field, fitted.problems)
    assert not certificates.check(written(base + middle)).problems

    identity = check(base + middle + outer.format(other="u"), "waves.chem.py")
    assert identity.ok, (field, identity.problems)
    assert not certificates.check(written(base + middle + outer.format(other="u"))).problems

    result = check(base + middle + outer.format(other="v"), "waves.chem.py")
    assert not result.ok
    assert "angle of a wave" in result.problems[0].message


@pytest.mark.parametrize("field", ["rates", "bounds", "given", "throughout", "start"])
def test_every_proof_field_of_a_link_is_read_for_wave_angles(field: str) -> None:
    """A future field of `Link` is read through its dataclass fields, not a list of names."""
    u, v = angle("u"), angle("v")
    wave = cast(Unknown, sin(u))
    number = next(iter(u.top))[0][0]
    proof = Proof(Claim(wave, ">="), ())
    fields: dict[str, object] = {
        "shown": Shown("joined", given=()),
        "by": {},
        "rates": {},
        "bounds": {},
        "given": (),
        "throughout": (),
        "start": (),
        "always": (),
        "goal": (),
    }
    fields[field] = {number: proof} if field in ("rates", "bounds") else (proof,)
    link = Link(**fields)  # type: ignore[arg-type]
    angles = _wave_angles_in(link)
    assert number in angles
    with pytest.raises(ChemError, match="angle of a wave"):
        _refuse_wave_placement({number: v}, angles, "where")


def test_a_raw_monomial_reads_a_wave_hidden_by_two_roots_and_an_inverse() -> None:
    """A root can hide a wave two deep, and a raw polynomial key still has to find it."""
    u = angle("u")
    wave = cast(Unknown, sin(u))
    number = next(iter(u.top))[0][0]
    first = cast(Unknown, sqrt(wave**2 + 1))
    second = cast(Unknown, sqrt(first))
    deeper = next(iter(second.top))[0][0]
    assert number in _wave_angles_in({((deeper, 1),): Fraction(1)})
    inverse = _one_over({((deeper, 1),): Fraction(1)}, None)
    assert number in _wave_angles_in({((inverse, 1),): Fraction(1)})


def _integral_atom(end: list[Any], antiderivative: list[Any] | None = None) -> dict[str, Any]:
    """An integral of u, over u from 0 to `end`, in the atoms of the tests below."""
    return {
        "integral": {
            "of": [["1", [[0, 1]]]],
            "by": 0,
            "antiderivative": antiderivative or [["1/2", [[0, 2]]]],
            "rates": [[0, [["1", []]]]],
            "at_from": [[0, []]],
            "at_to": [[0, end]],
        }
    }


def test_the_checker_keeps_waves_of_integrals_with_other_ends_apart() -> None:
    """sin(integral_0^1 u du) is not sin(integral_0^2 u du), though the integrand is the same."""
    atoms = certificates._read_atoms(
        [
            {"name": "u"},
            _integral_atom([["1", []]]),
            _integral_atom([["2", []]]),
            {"sin": [["1", [[1, 1]]]]},
            {"sin": [["1", [[2, 1]]]]},
        ]
    )
    assert certificates._atom_key(atoms, 1) != certificates._atom_key(atoms, 2)
    assert certificates._atom_key(atoms, 3) != certificates._atom_key(atoms, 4)


def test_an_angle_made_of_an_integral_holds_the_names_at_its_ends() -> None:
    """The angle integral_0^t u du is t^2 / 2, so t may not be replaced under its wave."""
    atoms = certificates._read_atoms(
        [
            {"name": "u"},
            {"name": "t"},
            _integral_atom([["1", [[1, 1]]]]),
            {"sin": [["1", [[2, 1]]]]},
        ]
    )
    assert 1 in certificates._wave_angle_atoms(atoms)


@pytest.mark.parametrize("parameter", ["pi_angle", "k", "whole_turn(k)", "sin(v)"])
def test_an_integral_is_not_over_a_fixed_number_or_a_wave(parameter: str) -> None:
    u, v, k = unknown("u"), angle("v"), integer("k")
    choices: dict[str, Any] = {
        "pi_angle": pi_angle,
        "k": k,
        "whole_turn(k)": whole_turn(k),
        "sin(v)": sin(v),
    }
    fixed = choices[parameter]
    with pytest.raises(ChemError, match=r"has no rate|not of the wave|polynomial in unknowns"):
        integral(fixed * u, [(u, 1), (fixed, 1)], by=fixed, start=0, end=1)
    with pytest.raises(ChemError, match=r"has no rate|not of the wave"):
        integral(u * u, [(u, 1), (fixed, 1)], by=fixed, start=0, end=1)


def test_an_integral_is_not_of_a_wave() -> None:
    u, v = unknown("u"), angle("v")
    with pytest.raises(ChemError, match=r"no root, fraction|polynomial in unknowns and sin"):
        integral(sin(v) * u, [(u, 1)], by=u, start=0, end=1)
    with pytest.raises(ChemError, match=r"no root, fraction|polynomial in unknowns and sin"):
        integral(u * pi_angle, [(u, 1)], by=u, start=0, end=1)


@pytest.mark.parametrize("wave", ["sin", "cos"])
def test_the_checker_refuses_an_exists_step_for_a_wave(wave: str) -> None:
    """An exists step for a wave would turn u > 0 into the false sin(u) != 0."""
    data = {
        "format": 1,
        "theorems": [{"name": "false", "file": "", "shows": [0]}],
        "statements": [
            {
                "rule": "numbers",
                "atoms": [{"name": "u"}, {wave: [["1", [[0, 1]]]]}],
                "given": [[">", [["1", [[0, 1]]]]]],
                "always": [["!=", [["1", [[1, 1]]]]]],
                "proofs": [[["given", ">", [["1", [[0, 1]]]], False], ["exists", 1, 0]]],
                "start": [],
                "throughout": [],
                "goal": [],
            }
        ],
    }
    problems = certificates.check(data).problems
    assert problems
    assert "does not give it a value" in problems[0]


# --- What the reviews of the exact waves found. ---


@pytest.mark.parametrize("angle_text", ["1 / u", "sqrt(u)"])
def test_a_wave_of_a_root_or_an_inverse_has_a_value_once_its_angle_has_one(angle_text: str) -> None:
    """The step that gives the root or inverse its value gives the wave one, so the proof reads."""
    data = written(
        f"""
u = unknown("u", above=0)

@theorem
def a_wave_of_what_has_a_value():
    return show(cos({angle_text})**2 <= 1)
"""
    )
    assert not certificates.check(data).problems


def test_the_checker_gives_no_wave_a_value_by_a_step_that_is_not_for_it() -> None:
    """`exists` is for a root or an inverse, so a sine is not nonzero as its angle is above 0."""
    atoms = [{"name": "u"}, {"sin": [["1", [[0, 1]]]]}]
    forged = {
        "format": 1,
        "theorems": [{"name": "it", "file": "", "shows": [0]}],
        "statements": [
            {
                "rule": "numbers",
                "atoms": atoms,
                "given": [[">", [["1", [[0, 1]]]], True]],
                "always": [["!=", [["1", [[1, 1]]]]]],
                "proofs": [[["exists", 1, 0]]],
                "start": [],
                "throughout": [],
                "goal": [],
            }
        ],
    }
    problems = certificates.check(forged).problems
    assert problems
    assert "does not give it a value" in problems[0] or "unknown" in problems[0]


def test_a_wave_whose_angle_divides_by_what_is_not_known_to_be_nonzero_is_refused() -> None:
    """What the angle divides by was given in a block that has closed, so the wave has no value."""
    result = check(
        """from chemlean import *

@theorem
def outside():
    u = unknown("u")
    with given(u > 0):
        s = sin(1 / u)
    return show(s**2 <= 1)
""",
        "waves.chem.py",
    )
    assert not result.ok
    assert "divides by what could be zero" in result.problems[0].message
    inside = written(
        """
@theorem
def inside():
    u = unknown("u")
    with given(u > 0):
        s = sin(1 / u)
        return show(s**2 <= 1)
"""
    )
    assert not certificates.check(inside).problems


def test_a_long_sum_of_angles_is_one_angle_and_a_short_one_is_taken_apart() -> None:
    """The addition laws double the terms of a wave for each angle, so a long sum stays whole."""
    many = [angle(f"w{n}") for n in range(25)]
    total = many[0]
    for one in many[1:]:
        total = total + one
    assert len(sin(total).top) < 100  # With the laws it would have 2 ** 24 terms.
    assert show(sin(total) ** 2 + cos(total) ** 2 == 1)
    u, v, w = angle("a"), angle("b"), angle("c")
    assert len(sin(u + v + w).top) == 4
    assert show(sin(u + v + w) ** 2 + cos(u + v + w) ** 2 == 1)


def test_what_the_checker_compares_of_nested_waves_grows_by_one_step_for_each_wave() -> None:
    """A key was a string with another inside, and it grew by 4 for each wave in the angle."""
    atoms = [certificates.Atom("unknown", name="x")]
    for _ in range(40):
        atoms.append(certificates.Atom("sin", of={((len(atoms) - 1, 1),): Fraction(1)}))
    assert len(repr(certificates._atom_key(atoms, len(atoms) - 1))) < 10_000


def test_a_given_that_cannot_open_leaves_nothing_given() -> None:
    this = test_a_given_that_cannot_open_leaves_nothing_given
    k = integer("k")
    with gather("a test", this.__code__), nothing_given():
        with pytest.raises(ChemError, match="not a whole number"):
            with given(k > 0, example=[k == Fraction(1, 2)]):
                pass  # pragma: no cover
        assert not _now.given


def test_an_example_cannot_name_what_is_worked_out_from_other_numbers() -> None:
    this = test_an_example_cannot_name_what_is_worked_out_from_other_numbers
    u = angle("u")
    s = sin(u)
    with gather("a test", this.__code__), nothing_given():
        with pytest.raises(ChemError, match="worked out from other numbers"):
            with given(s > 0, example=[u == 1, s == -1]):
                pass  # pragma: no cover
        with given(s > 0, example=[u == 1]):
            assert show(s > 0)


_MOTION_WITH_A_WAVE = """
u, x = unknown("u"), unknown("x")
"""


@pytest.mark.parametrize(
    ("body", "message"),
    [
        (
            # A wave in a rate is in the proof, so an event cannot put another number for its angle.
            """
    jump = event([(u, 0)])
    return lasts(
        [(u, 0), (x, sin(u))], [], never_falls=[u >= 0], throughout=[x >= 0], events=[jump]
    )
""",
            "`events` cannot put a formula in for u",
        ),
        (
            """
    return repeats([(u, 0), (x, sin(u))], start=[(u, 0), (x, 0)], keeps=[u >= 0])
""",
            "`steps` cannot put a formula in for u",
        ),
        (
            """
    return repeats([(x, x)], start=[(x, 0)], keeps=[x >= 0], new=[pi_angle])
""",
            "`new` takes ordinary unknowns, and pi is not one",
        ),
        (
            """
    m = unknown("m", above=0)
    return settles(x, [(x, 0)], at=sin(u), within=m, never_below=0, throughout=[x >= 0])
""",
            "`at` takes an ordinary unknown, and sin(u) is not one",
        ),
    ],
)
def test_the_prover_refuses_what_the_checker_would_refuse_to_place(body: str, message: str) -> None:
    result = check(
        f"from chemlean import *\n{_MOTION_WITH_A_WAVE}\n@theorem\ndef it():{body}", "waves.chem.py"
    )
    assert not result.ok
    assert message in result.problems[0].message
