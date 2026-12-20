"""A motion that is back where it began goes round for ever: `comes_back`."""

import copy
import json
import re
from dataclasses import replace
from fractions import Fraction
from pathlib import Path
from textwrap import dedent
from typing import Any

import pytest
from conftest import add_normalized_construction

from totum import ChemError, certificates
from totum.certificates import Atom, Polynomial, Refused, Statement
from totum.checking.checker import Result, check
from totum.motions.comebacks import _ask_that_it_is_back
from totum.prover import Shown, _alone, _rates
from totum.prover.witness.book import Book

HEAD = """
x, v, t = unknown("x"), unknown("v"), unknown("t")
first = unknown("x0")
# A spring that pulls back with the cube of how far it is drawn out, and a clock.
STIFF = [(x, v), (v, -2 * x**3), (t, 1)]
NEAR = [first >= 1, first <= exact("1.01")]
BEGUN = [x == first, v == 0, t == 0]


@theorem
def its_energy_is_kept():
    return lasts(
        STIFF,
        always=[],
        never_falls=[v**2 + x**4 >= first**4, first**4 >= v**2 + x**4],
        example=[x == 1, v == 0, first == 1, t == 0],
    )


@theorem
def it_is_at_rest_again():
    with given(*NEAR):
        return reaches(STIFF, start=BEGUN, goal=[v == 0, x > 0, t > 5, t < 6], within=6)
"""
BACK = """
@theorem
def it_is_back():
    with given(*NEAR):
        return joined(
            [its_energy_is_kept, it_is_at_rest_again],
            STIFF,
            once=[x == first, v == 0, t > 0, t > 5, t < 6],
            start=BEGUN,
        )
"""
ROUND = "comes_back(it_is_back, STIFF, clock=t)"


def ran(claim: str = ROUND, more: str = BACK, head: str = HEAD) -> Result:
    program = dedent(head) + dedent(more) + f"\n\n@theorem\ndef it():\n    return {claim}\n"
    return check(program, "round.totum.py")


def problem(claim: str = ROUND, more: str = BACK, head: str = HEAD) -> str:
    [found] = ran(claim, more, head).problems
    return found.message


def written(result: Result) -> dict[str, Any]:
    assert result.ok, result.problems
    book = Book()
    assert all([book.add(one) for one in result.theorems])
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    return data


def why(data: dict[str, Any]) -> str:
    problems = certificates.check(data).problems
    assert problems, "it was accepted"
    return problems[0]


def forced(result: Result, name: str = "it_is_back") -> dict[str, Any]:
    """What `comes_back` would write for a theorem, without asking whether it may."""
    assert result.ok, result.problems
    book = Book()
    for one in result.theorems:
        book.add(one)
    [theorem] = [one for one in result.theorems if one.name == name]
    [back] = [one for one in theorem.shown if isinstance(one, Shown)]
    number = book.number(replace(back, rule="comes_back", back=back, links=(), proofs=()))
    book.theorems.append({"name": "forced", "file": "", "shows": [number]})
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    return data


def forced_from(result: Result, round_: Shown) -> dict[str, Any]:
    """The file with one more statement: that a motion goes round, as given."""
    book = Book()
    for one in result.theorems:
        book.add(one)
    number = book.number(replace(round_, rule="comes_back", links=(), proofs=()))
    book.theorems.append({"name": "forced", "file": "", "shows": [number]})
    data: dict[str, Any] = json.loads(json.dumps(book.data()))
    return data


@pytest.fixture(scope="module")
def spring() -> Result:
    return ran()


@pytest.fixture(scope="module")
def spring_data(spring: Result) -> dict[str, Any]:
    return written(spring)


def changed(spring_data: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    """A copy of the file, and in it the statement that the motion goes round."""
    data = copy.deepcopy(spring_data)
    [one] = [one for one in data["statements"] if one["rule"] == "comes_back"]
    return data, one


# --- What is shown is so. ---


def test_a_spring_that_is_back_where_it_began_goes_round_for_ever(spring: Result) -> None:
    assert spring.ok, spring.problems
    assert [one.name for one in spring.theorems][-1] == "it"


def test_the_second_checker_reads_it_back_and_says_it_in_words(
    spring_data: dict[str, Any],
) -> None:
    checked = certificates.check(spring_data)
    assert not checked.problems
    name, [words] = checked.theorems[-1]
    assert name == "it"
    assert words == [
        "x changes at the rate v",
        "v changes at the rate -2 * x**3",
        "t changes at the rate 1",
        "x0 never changes",
        "given: x0 - 1 >= 0 and -x0 + 101/100 >= 0",
        "at first: x - x0 == 0 and v == 0 and t == 0",
        "so, at some later moment: v == 0 and x > 0 and t - 5 > 0 and -t + 6 > 0 and x - x0 == 0 "
        "and t > 0",
        "so, from that moment on: x and v are what they were one turn before, where a turn is "
        "as long as it took to that moment by the clock t",
        "and then nothing ends it: one motion from that start goes on for ever",
    ]


def test_it_rests_on_all_that_the_theorem_rests_on(spring: Result) -> None:
    assumed = spring.theorems[-1].evidence.assumed
    assert "at the start: 'x - x0 == 0'" in assumed
    assert "given: '- 1 + x0 >= 0'" in assumed
    assert "taken as fixed, having no rate: x0" in assumed
    assert "the motion goes on until: 'v == 0'" in assumed


def test_a_float_run_is_back_at_its_start_within_the_time_that_was_shown() -> None:
    # Not a proof: a check that the theorem is not about some other motion.
    x, v, t, h = 1.0, 0.0, 0.0, 1e-4

    def rate(x: float, v: float) -> tuple[float, float]:
        return v, -2 * x**3

    rising = False
    while not (rising and v <= 0):  # It comes to rest again, after it moved outwards.
        rising = v > 0
        a = rate(x, v)
        b = rate(x + h / 2 * a[0], v + h / 2 * a[1])
        c = rate(x + h / 2 * b[0], v + h / 2 * b[1])
        d = rate(x + h * c[0], v + h * c[1])
        x += h / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0])
        v += h / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
        t += h
    assert 5 < t < 6
    assert abs(x - 1) < 1e-6


# --- What the word refuses. ---


def test_a_theorem_that_is_only_near_its_start_is_refused() -> None:
    near = BACK.replace("once=[x == first, ", "once=[x > first - 1, x < first + 1, ")
    assert problem(more=near) == (
        "theorem 'it_is_back' does not say that x is back where it began. It starts with "
        "'x - x0 == 0', so that has to be true again at the later moment: put it into `once`, "
        "or into the goal"
    )


def test_a_theorem_that_does_not_say_exactly_where_it_starts_is_refused() -> None:
    pinned = """
    @theorem
    def it_is_back():
        with given(*NEAR):
            return joined(
                [it_is_at_rest_again],
                STIFF,
                once=[v == 0, t > 0],
                start=[x >= first, x <= first, v == 0, t == 0],
                example=[x == 1, first == 1, v == 0, t == 0],
            )
    """
    assert problem(more=pinned) == (
        "theorem 'it_is_back' does not say exactly where x starts. Put a claim such as "
        "`x == a` into its `start`, with a number or an unknown that never changes"
    )


def test_a_theorem_that_waits_for_nothing_is_refused() -> None:
    assert problem("comes_back(its_energy_is_kept, STIFF, clock=t)") == (
        "theorem 'its_energy_is_kept' does not say that anything is so at a later moment. "
        "`comes_back` takes a theorem that used `joined` with `once`, or `reaches`"
    )


def test_a_theorem_about_another_motion_is_refused() -> None:
    assert problem("comes_back(it_is_back, [(x, v), (v, -x**3), (t, 1)], clock=t)") == (
        "theorem 'it_is_back' is about another motion: v changes at '- 2 x^3' there, and at "
        "'- x^3' here"
    )


def test_a_theorem_with_formulas_put_in_is_refused() -> None:
    assert problem("comes_back(it_is_back.where([(first, 2 * first)]), STIFF, clock=t)") == (
        "`comes_back` takes a theorem as it is, without `where`"
    )


def test_what_is_not_a_theorem_is_refused() -> None:
    assert problem("comes_back(3, STIFF, clock=t)") == (
        "`comes_back` takes a theorem by name, without calling it, and not 3"
    )


def test_a_clock_that_does_not_change_at_the_rate_one_is_refused() -> None:
    assert problem("comes_back(it_is_back, STIFF, clock=v)") == (
        "v is no clock: it changes at '- 2 x^3', and a clock changes at 1"
    )
    assert problem("comes_back(it_is_back, STIFF, clock=first)") == (
        "x0 is no clock: it has no rate, and a clock changes at 1"
    )
    assert problem("comes_back(it_is_back, STIFF, clock=2 * t)") == (
        "`clock` takes one unknown that changes at the rate 1, as in clock=t"
    )


def test_a_clock_that_something_else_changes_by_is_refused() -> None:
    head = HEAD.replace("(v, -2 * x**3), (t, 1)]", "(v, -2 * x**3 + 0 * t), (t, 1)]")
    driven = "comes_back(it_is_back, [(x, v), (v, -2 * x**3 + t), (t, 1)], clock=t)"
    assert problem(driven, head=head) == (
        "v changes at '- 2 x^3 + t', which has the clock t in it. Then the same place at "
        "another time is another start, and nothing says that the motion goes round"
    )


def test_a_theorem_that_does_not_say_that_time_has_passed_is_refused() -> None:
    at_once = BACK.replace("t > 0, t > 5, t < 6", "t < 6")
    assert problem(more=at_once) == (
        "theorem 'it_is_back' does not say that the moment is a later one. The clock starts at "
        "0, so put `t > 0` into `once`, or into the goal"
    )


def test_a_clock_that_does_not_start_at_zero_is_refused() -> None:
    head = HEAD.replace("v == 0, t == 0]", "v == 0, t == 1]").replace(
        "t > 5, t < 6", "t > 6, t < 7"
    )
    back = BACK.replace("t > 5, t < 6", "t > 6, t < 7")
    assert problem(more=back, head=head) == (
        "theorem 'it_is_back' does not start the clock at 0: put `t == 0` into its `start`"
    )


def test_a_rate_with_a_root_or_a_division_is_refused() -> None:
    for rate in ("-1 / x", "-sqrt(x)"):
        claim = f"comes_back(it_is_back, [(x, v), (v, {rate}), (t, 1)], clock=t)"
        with_value = f"\n@theorem\ndef it():\n    with given(x > 0):\n        return {claim}\n"
        program = dedent(HEAD) + dedent(BACK) + with_value
        [found] = check(program, "round.totum.py").problems
        assert found.message.startswith("v changes at '")
        assert found.message.endswith(
            ", which is no polynomial. That one start has one motion is only known here for "
            "rates that are sums and products of unknowns and exact numbers"
        )


def test_a_motion_in_which_nothing_moves_is_refused() -> None:
    assert problem("comes_back(it_is_back, [], clock=t)") == (
        "nothing moves; say how each unknown changes, such as [(place, speed)]"
    )


def test_a_theorem_about_numbers_is_refused() -> None:
    more = """
    @theorem
    def a_square_is_not_below_zero():
        return show(first**2 >= 0)
    """
    assert problem("comes_back(a_square_is_not_below_zero, STIFF, clock=t)", more) == (
        "theorem 'a_square_is_not_below_zero' is not about a motion"
    )


def test_a_motion_with_one_more_rate_is_another_motion() -> None:
    more_rates = "[(x, v), (v, -2 * x**3), (t, 1), (first, 0 * first)]"
    assert problem(f"comes_back(it_is_back, {more_rates}, clock=t)") == (
        "theorem 'it_is_back' is about another motion: x0 has a rate here only"
    )
    assert problem("comes_back(it_is_back, [(v, -2 * x**3), (t, 1)], clock=t)") == (
        "theorem 'it_is_back' is about another motion: x has a rate there only"
    )


def test_a_theorem_that_was_given_something_of_a_root_is_refused() -> None:
    rooted = BACK.replace("with given(*NEAR):", "with given(*NEAR), given(sqrt(first) > 0):")
    assert problem(more=rooted) == (
        "theorem 'it_is_back' says 'sqrt(x0) > 0', which is not of plain unknowns. "
        "`comes_back` takes a theorem that says nothing with a division or a root"
    )


def test_a_theorem_about_what_settles_or_jumps_is_refused(spring: Result) -> None:
    [theorem] = [one for one in spring.theorems if one.name == "it_is_back"]
    [back] = [one for one in theorem.shown if isinstance(one, Shown)]
    rates, clock = _rates(spring.names["STIFF"]), _alone(spring.names["t"])
    assert clock is not None
    _ask_that_it_is_back("it_is_back", back, rates, clock)
    settles = replace(back, limits={clock.number: spring.names["t"]})
    with pytest.raises(ChemError, match="is about what settles or jumps, which is not taken"):
        _ask_that_it_is_back("it_is_back", settles, rates, clock)


def test_a_theorem_that_holds_the_clock_below_a_number_is_refused(spring: Result) -> None:
    [theorem] = [one for one in spring.theorems if one.name == "it_is_back"]
    [back] = [one for one in theorem.shown if isinstance(one, Shown)]
    rates, clock = _rates(spring.names["STIFF"]), _alone(spring.names["t"])
    assert clock is not None
    short = replace(back, throughout=(*back.throughout, spring.names["t"] < 10))
    with pytest.raises(ChemError) as caught:
        _ask_that_it_is_back("it_is_back", short, rates, clock)
    assert str(caught.value) == (
        "theorem 'it_is_back' takes '10 - t > 0' as true at every moment, and that is about the "
        "clock. A motion that goes round goes on for ever, and its clock with it: take that out "
        "of `throughout`"
    )
    assert why(forced_from(spring, replace(short, back=short))) == (
        "forced: what is so at every moment is about a clock"
    )


def test_an_unknown_that_may_change_from_outside_is_refused(spring: Result) -> None:
    # In a rate, an unknown that has no rate and is not fixed may be another number at each moment.
    [theorem] = [one for one in spring.theorems if one.name == "it_is_back"]
    [back] = [one for one in theorem.shown if isinstance(one, Shown)]
    rates, clock = _rates(spring.names["STIFF"]), _alone(spring.names["t"])
    assert clock is not None
    with pytest.raises(ChemError) as caught:
        _ask_that_it_is_back("it_is_back", replace(back, fixed=frozenset()), rates, clock)
    assert str(caught.value) == (
        "x0 has no rate, and theorem 'it_is_back' does not take it as fixed. If it may be "
        "another number at each moment, it pushes the motion from outside, and nothing says "
        "that the motion goes round. Say something of x0 in `given`"
    )
    assert why(forced_from(spring, replace(back, fixed=frozenset(), back=back))) == (
        "forced: it is about another motion than what it builds on"
    )


def test_the_page_shows_a_program_that_passes_and_what_the_checker_prints() -> None:
    page = (Path(__file__).parent.parent / "docs/specs/rounds.md").read_text(encoding="utf-8")
    # The page has a second program, for a return map on a section, which `test_docs.py` runs.
    [source] = [
        one
        for one in re.findall(r"^```python totum\n(.*?)^```", page, re.M | re.S)
        if "def it_goes_round" in one
    ]
    # The second shows the words for a motion that may end first: see `test_certificate_words.py`.
    [shown, _] = re.findall(r"^```text\n(.*?)^```", page, re.M | re.S)
    result = check(source, "rounds.totum.py")
    assert [one.name for one in result.theorems] == [
        "its_energy_is_kept",
        "it_is_at_rest_again",
        "it_is_back",
        "it_goes_round",
    ]
    checked = certificates.check(written(result))
    assert not checked.problems
    name, [words] = checked.theorems[-1]
    assert name == "it_goes_round"
    assert words == shown.splitlines()


def test_it_is_written_inside_a_theorem() -> None:
    program = dedent(HEAD) + dedent(BACK) + f"\nround = {ROUND}\n"
    [found] = check(program, "round.totum.py").problems
    assert "inside another theorem or an assert" in found.message


GOES_ROUND = (
    BACK
    + """
@theorem
def it_goes_round():
    return comes_back(it_is_back, STIFF, clock=t)
"""
)


def test_return_goal_does_not_become_an_invariant() -> None:
    claim = "joined([it_goes_round], STIFF, always=[x == first], start=BEGUN)"
    assert "cannot show" in problem(claim, GOES_ROUND)


def test_show_requires_a_motion_for_the_return_goal() -> None:
    assert "give `rates` to `show`" in problem(
        "show(first**2 >= 0, using=[it_goes_round])", GOES_ROUND
    )


def test_it_is_true_together_with_other_theorems() -> None:
    result = ran("it_goes_round() and its_energy_is_kept()", GOES_ROUND)
    assert result.ok, result.problems


# --- What the second checker refuses, whatever wrote the file. ---


def test_the_checker_refuses_a_theorem_that_is_only_near_its_start() -> None:
    near = BACK.replace("once=[x == first, ", "once=[x > first - 1, x < first + 1, ")
    assert why(forced(ran("its_energy_is_kept()", near))) == (
        "forced: x is not said to be back where it began"
    )


def test_the_checker_refuses_a_motion_without_a_clock() -> None:
    at_once = BACK.replace("t > 0, t > 5, t < 6", "t < 6")
    assert why(forced(ran("its_energy_is_kept()", at_once))) == (
        "forced: t is not said to be back where it began"
    )


def test_the_checker_refuses_a_clock_at_another_rate() -> None:
    head = HEAD.replace("(t, 1)]", "(t, 2)]").replace("t > 5, t < 6", "t > 10, t < 12")
    back = BACK.replace("t > 5, t < 6", "t > 10, t < 12")
    assert why(forced(ran("its_energy_is_kept()", back, head))) == (
        "forced: t is not said to be back where it began"
    )


def test_the_checker_refuses_a_statement_that_waits_for_nothing() -> None:
    assert why(forced(ran("its_energy_is_kept()"), "its_energy_is_kept")) == (
        "forced: it builds on nothing that is so at a later moment"
    )


def test_the_checker_refuses_a_rate_that_is_no_polynomial() -> None:
    head = """
    x, t = unknown("x"), unknown("t")
    ROOT = [(x, 0 * sqrt(x)), (t, 1)]


    @theorem
    def it_is_back():
        with given(x > 0):
            return lasts(ROOT, always=[], never_falls=[x >= 2])


    @theorem
    def its_energy_is_kept():
        return True
    """
    result = ran("its_energy_is_kept()", "", head)
    if result.ok:  # The prover may drop a root that is times zero. Then there is nothing to test.
        data = forced(result)
        assert certificates.check(data).problems


def test_a_statement_that_is_not_before_it_is_refused(spring_data: dict[str, Any]) -> None:
    for number in (len(spring_data["statements"]), -1, "0", None, True):
        data, one = changed(spring_data)
        one["back"] = number
        assert why(data) == "it: no such statement yet"


def test_a_statement_about_numbers_is_refused(spring_data: dict[str, Any]) -> None:
    data, one = changed(spring_data)
    data["statements"].insert(
        0,
        {
            "rule": "numbers",
            "atoms": [],
            "given": [],
            "always": [[">=", [["1", []]]]],
            "proofs": [[["sum", ">=", [["1", []]], [["1", [], []]]]]],
        },
    )
    for theorem in data["theorems"]:
        theorem["shows"] = [n + 1 for n in theorem["shows"]]
    for other in data["statements"]:
        for link in other.get("links", []):
            link["statement"] += 1
    one["back"] = 0
    add_normalized_construction(data)
    assert why(data) == "it: it builds on nothing that is so at a later moment"


def test_a_rate_that_is_changed_is_refused(spring_data: dict[str, Any]) -> None:
    data, one = changed(spring_data)
    one["rates"][1][1][0][0] = "-3"
    assert why(data) == "it: it is about another motion than what it builds on"


def test_a_start_that_is_left_out_is_refused(spring_data: dict[str, Any]) -> None:
    data, one = changed(spring_data)
    one["start"] = one["start"][1:]
    assert why(data) == "it: it takes less for true than what it builds on"


def test_what_is_given_cannot_be_left_out(spring_data: dict[str, Any]) -> None:
    data, one = changed(spring_data)
    one["given"] = one["given"][:1]
    assert why(data) == "it: it takes less for true than what it builds on"


def test_a_goal_that_was_not_shown_is_refused(spring_data: dict[str, Any]) -> None:
    data, one = changed(spring_data)
    kind, of = one["goal"][-1]
    one["goal"].append([kind, [[number, powers] for number, powers in of][:1]])
    assert why(data) == "it: it says more of the later moment than what it builds on"


def test_it_says_nothing_of_every_moment(spring_data: dict[str, Any]) -> None:
    data, one = changed(spring_data)
    one["always"] = [one["goal"][0]]
    assert why(data) == "it: it says only what is so at the later moment, and that it goes round"


def test_what_is_fixed_cannot_be_left_out(spring_data: dict[str, Any]) -> None:
    data, one = changed(spring_data)
    one["fixed"] = []
    assert why(data) == "it: it is about another motion than what it builds on"


def test_an_unknown_with_another_bound_is_refused(spring_data: dict[str, Any]) -> None:
    data, one = changed(spring_data)
    [atom] = [atom for atom in one["atoms"] if atom.get("name") == "x0"]
    atom["above"] = "0"
    assert why(data) == "it: an unknown is not the one that it builds on"


def test_an_unknown_by_another_name_is_refused(spring_data: dict[str, Any]) -> None:
    data, one = changed(spring_data)
    [atom] = [atom for atom in one["atoms"] if atom.get("name") == "x0"]
    atom["name"] = "x1"
    assert why(data) == "it: an unknown is not the one that it builds on"


def test_another_rule_has_nothing_to_come_back_to(spring_data: dict[str, Any]) -> None:
    data = copy.deepcopy(spring_data)
    [one] = [one for one in data["statements"] if one["rule"] == "joined"]
    one["back"] = 0
    assert "only a motion that goes round builds on one that is back" in why(data)


# --- The rule by itself, on a motion that stays where it is. ---

X, T = 0, 1
AT_TWO: Polynomial = {((X, 1),): Fraction(1), (): Fraction(-2)}
CLOCK: Polynomial = {((T, 1),): Fraction(1)}


def still(rule: str, **other: Any) -> Statement:
    """x stays at 2 while a clock runs. At a later moment it is at 2, which is true."""
    parts: dict[str, Any] = {
        "atoms": [Atom("unknown", "x"), Atom("unknown", "t")],
        "given": [],
        "always": [],
        "start": [("==", AT_TWO), ("==", CLOCK)],
        "throughout": [],
        "goal": [("==", AT_TWO), (">", CLOCK)],
        "rates": {X: {}, T: {(): Fraction(1)}},
        "fixed": set(),
    }
    return Statement(rule, **{**parts, **other})


def refusal(round_: Statement, back: Statement) -> str:
    with pytest.raises(Refused) as caught:
        certificates.rounds._check_comes_back(round_, {"back": 0}, [back])
    return str(caught.value)


def test_what_stays_where_it_is_goes_round() -> None:
    round_ = still("comes_back")
    certificates.rounds._check_comes_back(round_, {"back": 0}, [still("joined", sure=True)])
    assert certificates.in_words(round_)[-2:] == [
        "so, from that moment on: x is what it was one turn before, where a turn is as long as "
        "it took to that moment by the clock t",
        "and then nothing ends it: one motion from that start goes on for ever",
    ]


def test_it_may_end_first_if_it_takes_more_for_true_at_every_moment() -> None:
    """What it builds on gets there, but a claim at every moment that it adds may end it first."""
    round_ = still("comes_back", throughout=[(">=", {((X, 1),): Fraction(1)})])
    certificates.rounds._check_comes_back(round_, {"back": 0}, [still("joined", sure=True)])
    assert certificates.in_words(round_)[-1] == (
        "and if it gets there, nothing ends it: one motion from that start goes on for ever"
    )


def test_it_goes_round_only_if_it_gets_there_unless_that_was_shown() -> None:
    round_ = still("comes_back")
    certificates.rounds._check_comes_back(round_, {"back": 0}, [still("joined")])
    assert certificates.in_words(round_)[-3:] == [
        "so, at some later moment, unless the motion ends first: x - 2 == 0 and t > 0",
        "if it gets there, then from that moment on: x is what it was one turn before, where a "
        "turn is as long as it took to that moment by the clock t",
        "and if it gets there, nothing ends it: one motion from that start goes on for ever",
    ]


def test_a_claim_may_be_written_from_the_other_side() -> None:
    other_side = {monomial: -number for monomial, number in AT_TWO.items()}
    back = still("joined", goal=[("==", other_side), (">", CLOCK)])
    certificates.rounds._check_comes_back(still("comes_back"), {"back": 0}, [back])


def test_without_a_clock_the_later_moment_may_be_the_first() -> None:
    parts: dict[str, Any] = {
        "atoms": [Atom("unknown", "x")],
        "start": [("==", AT_TWO)],
        "goal": [("==", AT_TWO)],
        "rates": {X: {}},
    }
    assert refusal(still("comes_back", **parts), still("joined", **parts)) == (
        "no clock says that the moment is a later one"
    )


def test_a_clock_in_another_rate_is_no_clock() -> None:
    rates = {X: {((T, 1),): Fraction(1)}, T: {(): Fraction(1)}}
    assert refusal(still("comes_back", rates=rates), still("joined", rates=rates)) == (
        "t is not said to be back where it began"
    )


def test_a_clock_that_is_only_not_below_zero_is_no_clock() -> None:
    goal = [("==", AT_TWO), (">=", CLOCK)]
    assert refusal(still("comes_back", goal=goal), still("joined", goal=goal)) == (
        "t is not said to be back where it began"
    )


def test_a_start_at_what_moves_is_no_place_to_come_back_to() -> None:
    # x starts at t, which is 0. Later t is another number, so `x == t` is another place.
    at_clock: Polynomial = {((X, 1),): Fraction(1), ((T, 1),): Fraction(-1)}
    parts: dict[str, Any] = {
        "start": [("==", at_clock), ("==", CLOCK)],
        "goal": [("==", at_clock), (">", CLOCK)],
    }
    assert refusal(still("comes_back", **parts), still("joined", **parts)) == (
        "x is not said to be back where it began"
    )


def test_what_settles_or_jumps_is_not_built_on() -> None:
    settles = still("joined", limits={X: {}})
    assert refusal(still("comes_back"), settles) == "it builds on what settles, or jumps"
    jumps = still("joined", events=[({X: {}}, [])])
    assert refusal(still("comes_back"), jumps) == "it builds on what settles, or jumps"


def test_what_is_so_at_once_is_not_built_on() -> None:
    at_once = still("joined", at_once=True)
    assert refusal(still("comes_back"), at_once) == (
        "it builds on nothing that is so at a later moment"
    )


def test_a_root_or_one_over_something_is_refused_by_the_rule() -> None:
    atoms = [Atom("unknown", "x"), Atom("unknown", "t"), Atom("root", of={((X, 1),): Fraction(1)})]
    assert refusal(still("comes_back", atoms=atoms), still("joined", atoms=atoms)) == (
        "a motion goes round by this rule only if all that is said of it is of plain unknowns"
    )


def test_it_does_not_build_on_what_is_said_of_a_root() -> None:
    atoms = [Atom("unknown", "x"), Atom("unknown", "t"), Atom("root", of={((X, 1),): Fraction(1)})]
    given = [(">", {((2, 1),): Fraction(1)})]
    assert refusal(still("comes_back"), still("joined", atoms=atoms, given=given)) == (
        "it builds on what is not a plain unknown"
    )


def test_what_is_given_cannot_be_about_what_moves() -> None:
    given = [(">", {((X, 1),): Fraction(1)})]
    assert refusal(still("comes_back", given=given), still("joined", given=given)) == (
        "what is given is about something that moves"
    )


def test_what_is_so_at_every_moment_cannot_be_about_a_clock() -> None:
    # "The clock is below 10 at every moment" is not so of a motion that goes on for ever.
    soon: Polynomial = {(): Fraction(10), ((T, 1),): Fraction(-1)}
    throughout = [(">", soon)]
    refused = refusal(
        still("comes_back", throughout=throughout), still("joined", throughout=throughout)
    )
    assert refused == "what is so at every moment is about a clock"


def test_an_unknown_without_a_rate_has_to_be_fixed() -> None:
    atoms = [Atom("unknown", "x"), Atom("unknown", "t"), Atom("unknown", "a")]
    at_a: Polynomial = {((X, 1),): Fraction(1), ((2, 1),): Fraction(-1)}
    parts: dict[str, Any] = {
        "atoms": atoms,
        "start": [("==", at_a), ("==", CLOCK)],
        "goal": [("==", at_a), (">", CLOCK)],
    }
    # One that may be another number at each moment pushes the motion from outside.
    assert refusal(still("comes_back", **parts), still("joined", **parts)) == (
        "an unknown has no rate, and is not said to be fixed"
    )
    certificates.rounds._check_comes_back(
        still("comes_back", **parts, fixed={2}), {"back": 0}, [still("joined", **parts, fixed={2})]
    )


def test_a_bound_that_was_used_there_is_given_here() -> None:
    atoms = [Atom("unknown", "x"), Atom("unknown", "t"), Atom("unknown", "a", Fraction(0))]
    parts: dict[str, Any] = {"atoms": atoms, "fixed": {2}}
    round_ = still("comes_back", **parts)
    certificates.rounds._check_comes_back(
        round_, {"back": 0}, [still("joined", **parts, bounds={2})]
    )
    assert "given: a > 0" in certificates.in_words(round_)
